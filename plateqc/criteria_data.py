"""Criteria that confront the model with observations.

Three kinds of test are implemented.

* Paleolatitude: each paleomagnetic pole gives the paleolatitude of its
  sampling site; the model predicts that latitude by reconstructing the site
  in the paleomagnetic frame. A paleolatitude does not change under a local
  vertical-axis rotation, so the test also holds in deformed belts.
* Declination: the same poles give the direction of north at their sampling
  sites. For every plate and time step with enough sites that agree among
  themselves, the mean angle between the model's north and the poles' north is
  scored. A declination does change under a local vertical-axis rotation, which
  is why single sites are not judged and scattered ones are left out.
* Distance tests: arc magmatism and metamorphic rocks are reconstructed with
  the model and their distance to the plate boundary they should be close to
  (trench, any convergent boundary) is measured at the time they formed.
* Hot spots: volcanic chains and flood basalts are reconstructed in the frame
  of the model to the time they erupted and their distance to the hot spot
  they are attributed to is measured (`score_hotspots`). This tests the
  reference frame itself and is scored for mantle frames only.

The distance tests run inside the time loop (`distance_step`), one call per
reconstruction time, and are scored afterwards (`score_distance_criterion`) so
that each datum is judged at the time within its age range that fits best.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import pygplates
from scipy.spatial import cKDTree

from . import geo
from .geo import ramp

DISTANCE_CRITERIA = ("arc_magmatism", "arc_zircon", "metamorphism", "ophiolites", "detrital_zircon")
KM_MYR_PER_CM_YR = 10.0
_TARGET_COLUMN = {"subduction": "d_sz", "convergent": "d_conv", "any": "d_any"}
_TARGET_NAME = {"subduction": "trench", "convergent": "convergent boundary", "any": "plate boundary"}


def nearest_step(age, times):
    """Evaluated time nearest to each age."""
    times = np.asarray(times, dtype=float)
    idx = np.abs(np.asarray(age, dtype=float)[:, None] - times[None, :]).argmin(axis=1)
    return times[idx]


def prepare(data, cfg, times):
    """Add the per-run columns used by the time loop (nearest step, age tolerance)."""
    tol = {}
    for crit in DISTANCE_CRITERIA:
        c = cfg["criteria"].get(crit, {})
        if c.get("enabled", False):
            for ds in c.get("datasets", []):
                tol[ds] = max(tol.get(ds, 0.0), float(c.get("age_tolerance_myr", 0.0)))
    tmin, tmax = float(times.min()), float(times.max())
    half = 0.5 * float(cfg["time"]["step"])
    for name, df in data.items():
        df["t_near"] = nearest_step(df["age"].values, times)
        df["in_range"] = (df["age"] >= tmin - half) & (df["age"] <= tmax + half)
        df["tol"] = tol.get(name, 0.0)
    return data


# ------------------------------------------------------------------------ paleolatitude
def pole_table(model, df, p):
    """Predicted and observed paleolatitude of every usable pole of one dataset."""
    f = df[df["in_range"] & np.isfinite(df["pid"])].copy()
    if "q" in f and f["q"].notna().any():
        f = f[f["q"] >= p["q_min"]]
    f = f[~(f["a95"] > p["a95_max"])]
    span = f["age_max"] - f["age_min"]
    f = f[span <= np.maximum(p["max_age_span_myr"], p["max_age_span_fraction"] * f["age"])]
    for kw in p.get("exclude_rocktype_keywords", []):
        f = f[~f["rocktype"].str.contains(kw, case=False, na=False)]
    site = f[["x", "y", "z"]].values
    pole = geo.lonlat_to_xyz(f["pole_lon"].values, f["pole_lat"].values)
    lam_obs = 90.0 - np.degrees(np.arccos(np.clip((site * pole).sum(axis=1), -1, 1)))
    lam_pred = np.full(len(f), np.nan)
    plon = np.full(len(f), np.nan)
    plat = np.full(len(f), np.nan)
    rsite = np.full((len(f), 3), np.nan)      # site and pole rotated into the paleomagnetic frame
    rpole = np.full((len(f), 3), np.nan)
    ages = np.round(f["age"].values)
    for i, (a, pid) in enumerate(zip(ages, f["pid"].values)):
        R = model.pm_rotation(a, int(pid))
        if R is None:
            continue
        rsite[i], rpole[i] = R @ site[i], R @ pole[i]
        lam_pred[i] = np.degrees(np.arcsin(np.clip(rsite[i][2], -1, 1)))
        Rm = model.rotation(a, int(pid), model.anchor)
        if Rm is not None:
            lo, la = geo.xyz_to_lonlat(Rm @ site[i])
            plon[i], plat[i] = lo[0], la[0]
    f["lat_obs"], f["lat_pred"], f["plon"], f["plat"] = lam_obs, lam_pred, plon, plat
    for k, c in enumerate("xyz"):
        f["rs" + c], f["rp" + c] = rsite[:, k], rpole[:, k]
    f["plate"] = [model.plate_name(x) for x in f["pid"].values]
    f["ddec"], f["ddec_tol"] = declination_misfit(rsite, rpole, lam_pred, lam_obs, f["a95"].values)
    # either polarity is accepted: the hemisphere of a pole is ambiguous in deep time
    f["misfit"] = np.minimum(np.abs(lam_pred - lam_obs), np.abs(lam_pred + lam_obs))
    # positive where the model places the site at a higher latitude than the pole does
    f["dlat"] = np.abs(lam_pred) - np.abs(lam_obs)
    f["excess"] = np.maximum(0.0, f["misfit"] - f["a95"].fillna(0.0))
    f["p"] = ramp(f["excess"].values, p["excess_ok_deg"], p["excess_bad_deg"])
    f.loc[~np.isfinite(f["misfit"]), "p"] = np.nan
    return f


def declination_misfit(rsite, rpole, lam_pred, lam_obs, a95):
    """Declination of the model minus that of the pole at each site (degrees, clockwise positive), and its tolerance.

    `rsite` and `rpole` are the site and its pole rotated into the paleomagnetic frame, where the model's north is
    the spin axis: the misfit is the bearing of the spin axis seen from the site, counted from the direction of the
    pole. Positive: the model predicts a declination east of the observed one, which is a plate reconstructed
    anticlockwise of where its sites put it; negative: clockwise. The polarity of the pole is the one that fits
    the paleolatitude better. The tolerance is the uncertainty
    of a declination, asin(sin A95 / cos paleolatitude); it is not defined (NaN) for a site within A95 of its pole."""
    rsite, rpole = np.atleast_2d(np.asarray(rsite, float)), np.atleast_2d(np.asarray(rpole, float)).copy()
    lam_pred, lam_obs, a95 = (np.asarray(v, float) for v in (lam_pred, lam_obs, a95))
    flip = np.abs(lam_pred + lam_obs) < np.abs(lam_pred - lam_obs)
    rpole[flip] *= -1.0
    north = np.array([0.0, 0.0, 1.0])
    east = np.cross(north, rsite)
    norm = np.linalg.norm(east, axis=1, keepdims=True)
    east = np.divide(east, norm, out=np.full_like(east, np.nan), where=norm > 1e-9)
    up = np.cross(rsite, east)
    d = rpole - (rpole * rsite).sum(axis=1, keepdims=True) * rsite
    bearing = np.degrees(np.arctan2((d * east).sum(axis=1), (d * up).sum(axis=1)))
    with np.errstate(invalid="ignore", divide="ignore"):
        ratio = np.sin(np.radians(np.nan_to_num(a95, nan=0.0))) / np.cos(np.radians(lam_obs))
    tol = np.degrees(np.arcsin(np.clip(ratio, 0.0, 1.0)))
    tol[~(ratio < 1.0)] = np.nan
    return -bearing, tol


def score_declination(model, tab, p):
    """Series, issues and per-cluster table of the declination criterion, from the pole table of the
    paleolatitude criterion (`pole_table`: the same poles, filtered alike).

    Sites near the pole, in the model or by their own pole, are left out (`max_abs_lat_deg`): a declination is not
    defined there. Poles are declustered by time step, plate and site cell. A plate at a time step is judged if it
    has `min_sites` cells or more and their misfits agree (`min_resultant`, the length of their mean unit vector):
    what it is scored on is the mean misfit beyond the median tolerance of its sites. Scattered declinations
    are the mark of local rotations and say nothing about the plate."""
    empty = pd.DataFrame(columns=["time", "score", "n"])
    if not model.has_paleomag_frame or tab is None or not len(tab) or "ddec" not in tab:
        return (None if not model.has_paleomag_frame else empty), [], pd.DataFrame()
    lim = float(p.get("max_abs_lat_deg", 75.0))
    f = tab[np.isfinite(tab["ddec"]) & np.isfinite(tab["ddec_tol"]) & (tab["lat_pred"].abs() <= lim) & (tab["lat_obs"].abs() <= lim)].copy()
    if not len(f):
        return empty, [], pd.DataFrame()
    if "cell" not in f:
        f["cell"] = geo.cell_id(f["lon"].values, f["lat"].values, p.get("cell_deg", 2.0))
    f["c"], f["s"] = np.cos(np.radians(f["ddec"])), np.sin(np.radians(f["ddec"]))
    cells = f.groupby(["t_near", "pid", "cell"]).agg(c=("c", "mean"), s=("s", "mean"), tol=("ddec_tol", "median"), plon=("plon", "first"),
                                                     plat=("plat", "first"), region=("region", "first"), label=("label", "first")).reset_index()
    k = np.hypot(cells["c"], cells["s"]).replace(0.0, np.nan)
    cells["c"], cells["s"] = cells["c"] / k, cells["s"] / k
    cl = cells.groupby(["t_near", "pid"]).agg(c=("c", "mean"), s=("s", "mean"), tol=("tol", "median"), n=("c", "size"), plon=("plon", "first"),
                                              plat=("plat", "first"), region=("region", "first"), label=("label", "first")).reset_index()
    cl["resultant"] = np.hypot(cl["c"], cl["s"])
    cl["ddec"] = np.degrees(np.arctan2(cl["s"], cl["c"]))
    cl = cl[(cl["n"] >= int(p.get("min_sites", 3))) & (cl["resultant"] >= float(p.get("min_resultant", 0.8)))].copy()
    if not len(cl):
        return empty, [], cl
    cl["excess"] = np.maximum(0.0, cl["ddec"].abs() - cl["tol"])
    cl["p"] = ramp(cl["excess"].values, p["excess_ok_deg"], p["excess_bad_deg"])
    cl["plate"] = [model.plate_name(x) for x in cl["pid"].values]
    series = cl.groupby("t_near").agg(score=("p", "mean"), n=("p", "size"), misfit_median_deg=("ddec", lambda v: float(np.median(np.abs(v))))).reset_index()
    series = series.rename(columns={"t_near": "time"})
    nt = cl.groupby("t_near")["p"].transform("size")
    bad = cl[cl["p"] < 1]
    issues = []
    for r, n_t in zip(bad.itertuples(), nt[bad.index]):
        issues.append(dict(
            time=r.t_near, criterion="declination", loss=(1 - r.p) / n_t, lon=r.plon, lat=r.plat,
            plate_a_id=r.pid, plate_b_id=np.nan, plate_a=r.plate, plate_b="",
            feature=r.label, region=r.region, value=abs(r.ddec), unit="deg declination misfit",
            extent=r.n, extent_unit="sites",
            detail=f"the plate is turned {abs(r.ddec):.0f} deg {'anticlockwise' if r.ddec > 0 else 'clockwise'} of what "
                   f"{r.n} sites give (tolerance {r.tol:.0f} deg)"))
    return series, issues, cl.drop(columns=["c", "s"])


def score_paleolatitude(model, data, p, times):
    """Series, issues and per-pole table of the paleolatitude criterion.

    Poles are declustered by time step, plate and site cell. The score of a
    time step is the mean over its clusters, and every cluster below 1 becomes
    an issue whose loss is its share of 1 - score. Returns (None, [], empty
    table) for a model without a paleomagnetic frame."""
    if not model.has_paleomag_frame:
        return None, [], pd.DataFrame()
    tabs = [pole_table(model, data[ds], p) for ds in p["datasets"] if ds in data]
    tab = pd.concat(tabs, ignore_index=True) if tabs else pd.DataFrame()
    if not len(tab):
        return pd.DataFrame(columns=["time", "score", "n"]), [], tab
    n_undefined = int(tab["p"].isna().sum())
    tab = tab[tab["p"].notna()].copy()
    tab["cell"] = geo.cell_id(tab["lon"].values, tab["lat"].values, p["cell_deg"])
    cl = tab.groupby(["t_near", "pid", "cell"]).agg(
        p=("p", "mean"), misfit=("misfit", "median"), a95=("a95", "median"), n=("p", "size"),
        lat_obs=("lat_obs", "median"), lat_pred=("lat_pred", "median"),
        plon=("plon", "first"), plat=("plat", "first"), region=("region", "first"),
        label=("label", "first"), ds=("ds", "first")).reset_index()
    series = cl.groupby("t_near").agg(score=("p", "mean"), n=("p", "size"),
                                      misfit_median_deg=("misfit", "median")).reset_index()
    series = series.rename(columns={"t_near": "time"})
    series["n_undefined_total"] = n_undefined
    nt = cl.groupby("t_near")["p"].transform("size")
    bad = cl[cl["p"] < 1]
    issues = []
    for r, n_t in zip(bad.itertuples(), nt[bad.index]):
        issues.append(dict(
            time=r.t_near, criterion="paleolatitude", loss=(1 - r.p) / n_t, lon=r.plon, lat=r.plat,
            plate_a_id=r.pid, plate_b_id=np.nan, plate_a=model.plate_name(r.pid), plate_b="",
            feature=r.label, region=r.region, value=r.misfit, unit="deg paleolatitude misfit",
            extent=r.n, extent_unit="poles",
            detail=f"paleolatitude {abs(r.lat_obs):.0f} deg from the pole, {abs(r.lat_pred):.0f} deg "
                   f"{'N' if r.lat_pred >= 0 else 'S'} in the model (A95 {r.a95:.0f} deg; {r.ds})"))
    return series, issues, tab


# ------------------------------------------------------------- climate-sensitive lithologies
def _belt_score(alat, c):
    """Score of an absolute paleolatitude against the belt of a lithology class."""
    if "max_ok_deg" in c:
        return ramp(alat, c["max_ok_deg"], c["max_bad_deg"])
    return ramp(-alat, -c["min_ok_deg"], -c["min_bad_deg"])


def score_lithologies(model, data, p, times):
    """Climate-sensitive lithologies against the latitude belt of their class.

    Every datum carries the age interval of its map. It is reconstructed in the
    paleomagnetic frame at every evaluated time inside the interval, judged at
    the time that fits best, and counted at each of those times with the weight
    1 / (number of times), so that its evidence is spread over the interval.
    """
    empty = pd.DataFrame(columns=["time", "score", "n"])
    if not model.has_paleomag_frame:
        return None, [], pd.DataFrame()
    times = np.asarray(times, dtype=float)
    parts = [data[ds] for ds in p["datasets"] if ds in data]
    if not parts:
        return empty, [], pd.DataFrame()
    df = pd.concat(parts, ignore_index=True)
    df = df[np.isfinite(df["pid"]) & df["cls"].isin(list(p["classes"]))
            & (df["age_max"] >= times.min()) & (df["age_min"] <= times.max())].reset_index(drop=True)
    if not len(df):
        return empty, [], df
    half = 0.5 * (times[1] - times[0]) if len(times) > 1 else 0.5
    recs, expanded = [], []
    for (lo, hi), g in df.groupby(["age_min", "age_max"]):
        T = times[(times >= lo - 1e-9) & (times <= hi + 1e-9)]
        if not len(T):                                   # interval between two evaluated times
            near = times[np.abs(times - 0.5 * (lo + hi)).argmin()]
            if abs(near - 0.5 * (lo + hi)) > half + 0.5 * (hi - lo):
                continue
            T = np.array([near])
        site = g[["x", "y", "z"]].values
        lat = np.full((len(g), len(T)), np.nan)
        for pid in np.unique(g["pid"].values):
            m = g["pid"].values == pid
            for j, t in enumerate(T):
                R = model.pm_rotation(t, int(pid))
                if R is not None:
                    lat[m, j] = np.degrees(np.arcsin(np.clip(site[m] @ R[2], -1, 1)))
        alat = np.abs(lat)
        score = np.full(alat.shape, np.nan)
        for cls, c in p["classes"].items():
            m = g["cls"].values == cls
            score[m] = _belt_score(alat[m], c)
        score[~np.isfinite(alat)] = np.nan
        ok = np.isfinite(score).any(axis=1)
        if not ok.any():
            continue
        g, alat, score, lat = g[ok], alat[ok], score[ok], lat[ok]
        # best-fitting time; among equal scores the one nearest the middle of the interval
        tie = -np.abs(T - 0.5 * (lo + hi))[None, :] * 1e-6
        j = np.nanargmax(np.where(np.isfinite(score), score + tie, -np.inf), axis=1)
        rows = np.arange(len(g))
        rec = g[["ds", "id", "label", "cls", "lon", "lat", "age", "age_min", "age_max", "pid", "region"]].copy()
        rec["p"], rec["abs_lat"], rec["t_best"] = score[rows, j], alat[rows, j], T[j]
        rec["lat_pm"] = lat[rows, j]              # signed latitude in the paleomagnetic frame
        rec["n_times"] = len(T)
        recs.append(rec)
        expanded.append(pd.DataFrame({"i": np.repeat(rec.index.values, len(T)), "time": np.tile(T, len(rec)),
                                      "w": 1.0 / len(T)}))
    if not recs:
        return empty, [], pd.DataFrame()
    tab = pd.concat(recs)
    tab["cell"] = geo.cell_id(tab["lon"].values, tab["lat"].values, p["cell_deg"])
    # paleo-position at the best-fitting time, in the frame of the model (for maps and the overlay)
    plon, plat = np.full(len(tab), np.nan), np.full(len(tab), np.nan)
    xyz = geo.lonlat_to_xyz(tab["lon"].values, tab["lat"].values)
    for k, (t, pid) in enumerate(zip(tab["t_best"].values, tab["pid"].values)):
        R = model.rotation(t, int(pid), model.anchor)
        if R is not None:
            lo_, la_ = geo.xyz_to_lonlat(R @ xyz[k])
            plon[k], plat[k] = lo_[0], la_[0]
    tab["plon"], tab["plat"] = plon, plat
    ex = pd.concat(expanded, ignore_index=True).join(
        tab[["pid", "cell", "cls", "p", "abs_lat", "lat_pm", "plon", "plat", "region", "label", "ds"]], on="i")
    cl = ex.groupby(["time", "pid", "cell", "cls"]).agg(
        p=("p", "mean"), w=("w", "mean"), n=("p", "size"), abs_lat=("abs_lat", "median"),
        lat_pm=("lat_pm", "median"), plon=("plon", "first"), plat=("plat", "first"), region=("region", "first"),
        label=("label", "first"), ds=("ds", "first")).reset_index()
    cl["wp"] = cl["w"] * cl["p"]
    series = cl.groupby("time").agg(wp=("wp", "sum"), n=("w", "sum"),
                                    abs_lat_median_deg=("abs_lat", "median")).reset_index()
    series["raw_score"] = series["wp"] / series["n"]
    ref = float(p.get("reference_score") or 1.0)
    series["score"] = np.minimum(1.0, series["raw_score"] / ref)
    scale = np.divide(1 - series["score"].values, 1 - series["raw_score"].values,
                      out=np.zeros(len(series)), where=series["raw_score"].values < 1)
    scale = pd.Series(scale, index=series["time"].values)
    nsum = pd.Series(series["n"].values, index=series["time"].values)
    series = series.drop(columns="wp")
    bad = cl[cl["p"] < 1]
    names = {"arid": "evaporite or calcrete", "cold": "glacial deposit", "warm_humid": "bauxite or laterite",
             "warm_marine": "carbonate platform"}
    issues = []
    for r in bad.itertuples():
        s = scale[r.time]
        if s <= 0:
            continue
        c = p["classes"][r.cls]
        limit = (f"poleward of {c['max_ok_deg']:g} deg" if "max_ok_deg" in c
                 else f"equatorward of {c['min_ok_deg']:g} deg")
        issues.append(dict(
            time=r.time, criterion="climate_lithology", loss=(1 - r.p) * r.w / nsum[r.time] * s,
            lon=r.plon, lat=r.plat, plate_a_id=r.pid, plate_b_id=np.nan,
            plate_a=model.plate_name(r.pid), plate_b="", feature=r.label, region=r.region,
            value=r.abs_lat, unit="deg absolute paleolatitude", extent=r.n, extent_unit="occurrences",
            detail=f"{names.get(r.cls, r.cls)} at {r.abs_lat:.0f} deg {'N' if r.lat_pm >= 0 else 'S'} "
                   f"paleolatitude, {limit}"))
    return series, issues, tab


# ---------------------------------------------------------------------------- hot spots
def hotspot_table(path):
    """Read the table that attributes volcanic provinces to hot spots.

    Columns: hotspot, lon, lat, class (`trail` or `lip`), keyword, max_age
    (optional: polygons older than this are not used), basis. Lines starting
    with `#` are comments. A hot spot must have the same position in all of its
    rows."""
    tab = pd.read_csv(path, comment="#", skipinitialspace=True)
    tab.columns = [c.strip() for c in tab.columns]
    missing = {"hotspot", "lon", "lat", "class", "keyword"} - set(tab.columns)
    if missing:
        raise ValueError(f"{path}: column(s) missing: {', '.join(sorted(missing))}")
    for c in ("hotspot", "class", "keyword"):
        tab[c] = tab[c].astype(str).str.strip()
    tab["keyword"] = tab["keyword"].str.upper()
    tab["max_age"] = pd.to_numeric(tab["max_age"], errors="coerce") if "max_age" in tab else np.nan
    moved = tab.groupby("hotspot")[["lon", "lat"]].nunique().max(axis=1)
    if (moved > 1).any():
        raise ValueError(f"{path}: more than one position given for {', '.join(moved[moved > 1].index)}")
    return tab


def _match_hotspots(labels, assoc):
    """Row of the association table whose keyword each label contains (-1 for none; first row wins)."""
    hit = {}
    for lab in pd.unique(labels):
        up = str(lab).upper()
        hit[lab] = next((k for k, kw in enumerate(assoc["keyword"].values) if kw in up), -1)
    return np.array([hit[lab] for lab in labels], dtype=int)


def score_hotspots(model, data, p, times, assoc, shift_deg=0.0):
    """Volcanic provinces against the hot spots that built them.

    Every polygon attributed to a hot spot is reconstructed to its eruption age
    in the frame of the model, and the distance from the present position of
    the hot spot to the polygon is measured (zero if the hot spot lies inside).
    Plumes move, so the distance a hot spot may have drifted since the eruption
    (`drift_cm_yr` x age) is taken off before the rest is judged against the
    tolerance of the class of the province: a chain built by a plume tail
    should pass over the hot spot, a flood basalt province built by a plume
    head only within the radius of the head. All polygons of one hot spot,
    class and time step count as one observation.

    `assoc` is the table of `hotspot_table`. `shift_deg` moves every hot spot
    east by that angle about the spin axis before the comparison; it exists to
    measure how the test responds to a frame that is wrong by a known amount
    (docs/VALIDATION.md) and is 0 in a run.

    Returns (series, issues, table of all polygons used)."""
    empty = pd.DataFrame(columns=["time", "score", "n"])
    parts = [data[ds] for ds in p["datasets"] if ds in data]
    if not parts:
        return empty, [], pd.DataFrame()
    df = pd.concat(parts, ignore_index=True)
    df = df[df["in_range"] & np.isfinite(df["pid"]) & (df["age"] >= float(p.get("min_age_myr", 0.0)))]
    row = _match_hotspots(df["label"].values, assoc) if len(df) else np.array([], dtype=int)
    # the first matching row decides; a polygon older than its `max_age` is not used
    limit = assoc["max_age"].values.astype(float) if "max_age" in assoc else np.full(len(assoc), np.nan)
    keep = (row >= 0) & ~(df["age"].values > limit[np.maximum(row, 0)])
    df, row = df[keep].reset_index(drop=True), row[keep]
    if not len(df):
        return empty, [], pd.DataFrame()
    df["hotspot"] = assoc["hotspot"].values[row]
    df["cls"] = assoc["class"].values[row]
    spot = geo.lonlat_to_xyz(assoc["lon"].values[row] + shift_deg, assoc["lat"].values[row])
    site = df[["x", "y", "z"]].values
    dist = np.full(len(df), np.nan)
    plon, plat = np.full(len(df), np.nan), np.full(len(df), np.nan)
    for i, (age, pid, ring) in enumerate(zip(np.round(df["age"].values), df["pid"].values, df["ring"].values)):
        R = model.rotation(age, int(pid), model.anchor)
        if R is None:
            continue
        # the hot spot is carried back into the present-day position of the plate (R is orthogonal)
        back = pygplates.PointOnSphere(*(R.T @ spot[i]))
        dist[i] = geo.EARTH_RADIUS_KM * pygplates.GeometryOnSphere.distance(
            pygplates.PolygonOnSphere([pygplates.PointOnSphere(*v) for v in ring]), back,
            geometry1_is_solid=True)
        lo, la = geo.xyz_to_lonlat(R @ site[i])
        plon[i], plat[i] = lo[0], la[0]
    df["dist"], df["plon"], df["plat"] = dist, plon, plat
    df = df[np.isfinite(dist)]
    if not len(df):
        return empty, [], pd.DataFrame()
    # a plume moves; the distance it may have covered since the eruption is not held against the model
    df["drift_km"] = float(p.get("drift_cm_yr", 0.0)) * KM_MYR_PER_CM_YR * df["age"].values
    df["tol_km"] = np.nan
    score = np.full(len(df), np.nan)
    for cls, c in p["classes"].items():
        m = df["cls"].values == cls
        score[m] = ramp(df["dist"].values[m] - df["drift_km"].values[m], c["ok_km"], c["bad_km"])
        df.loc[m, "tol_km"] = c["ok_km"] + df["drift_km"].values[m]
    df["p"] = score
    tab = df[np.isfinite(score)].drop(columns="ring")
    # one observation per hot spot, class and time step; an issue is located at, and described by,
    # the polygon of the observation that lies farthest beyond its tolerance
    tab = tab.assign(_over=tab["dist"] - tab["tol_km"]).sort_values("_over", ascending=False).drop(columns="_over")
    cl = tab.groupby(["t_near", "hotspot", "cls"], sort=True).agg(
        p=("p", "mean"), dist=("dist", "median"), worst=("dist", "first"), tol=("tol_km", "first"),
        n=("p", "size"),
        pid=("pid", "first"), plon=("plon", "first"), plat=("plat", "first"),
        region=("region", "first"), label=("label", "first")).reset_index()
    series = cl.groupby("t_near").agg(score=("p", "mean"), n=("p", "size"),
                                      distance_median_km=("dist", "median")).reset_index()
    series = series.rename(columns={"t_near": "time"})
    nt = cl.groupby("t_near")["p"].transform("size")
    bad = cl[cl["p"] < 1]
    kind = {"trail": "chain", "lip": "province"}
    issues = []
    for r, n_t in zip(bad.itertuples(), nt[bad.index]):
        issues.append(dict(
            time=r.t_near, criterion="hotspot_tracks", loss=(1 - r.p) / n_t, lon=r.plon, lat=r.plat,
            plate_a_id=r.pid, plate_b_id=np.nan, plate_a=model.plate_name(r.pid), plate_b="",
            feature=r.label, region=r.region, value=r.worst, unit="km",
            extent=r.n, extent_unit="polygons",
            detail=f"volcanic {kind.get(r.cls, r.cls)} erupts up to {r.worst:.0f} km from the {r.hotspot} hot "
                   f"spot (tolerated at that age: {r.tol:.0f} km)"))
    return series, issues, tab.sort_values(["hotspot", "cls", "age"]).reset_index(drop=True)


# ---------------------------------------------------------------------- seafloor spreading
def score_isochrons(model, data, p, times):
    """Conjugate isochrons against each other at the time they formed.

    An isochron marks seafloor of one age on one plate. Its conjugate, on the
    plate across the ridge, formed at the same ridge at the same time, so the
    two reconstructed to that age must coincide whatever the reference frame.
    For every age and pair of plates that carry isochrons of each other, both
    sets of points are reconstructed to the age and the median distance from a
    point to the nearest point of the other set is taken (measured both ways).
    A pair is one observation; it is assigned to the evaluated time nearest to
    its age and scored by that distance.

    The test uses the plate IDs stored with the isochrons, so it applies to
    models that use the same IDs for the oceanic plates. Pairs whose plates
    have no rotation at the age are left out. Where the data say which
    isochrons lie on floor of their own age today (column `observed`), a pair
    is an observation only if one of its two isochrons does: a pair drawn
    wholly for floor since subducted records the rotations it was drawn with
    and nothing else (`require_observed_side`, on by default).

    Returns (series, issues, table of all pairs)."""
    empty = pd.DataFrame(columns=["time", "score", "n"])
    parts = [data[ds] for ds in p["datasets"] if ds in data]
    if not parts:
        return empty, [], pd.DataFrame()
    df = pd.concat(parts, ignore_index=True)
    df = df[df["in_range"] & (df["conj"] > 0) & np.isfinite(df["pid"])
            & (df["age"] <= float(p.get("max_age_myr", np.inf)))]
    if not len(df):
        return empty, [], pd.DataFrame()
    df = df.assign(lo=np.minimum(df["pid"], df["conj"]).astype(int), hi=np.maximum(df["pid"], df["conj"]).astype(int))
    rows = []
    for (age, lo, hi), g in df.groupby(["age", "lo", "hi"]):
        a, b = g[g["pid"] == lo], g[g["pid"] == hi]
        if len(a) < 2 or len(b) < 2:
            continue                                     # the conjugate is not preserved
        if "observed" in g and p.get("require_observed_side", True) and not g["observed"].fillna(True).any():
            continue                                     # neither side lies on floor of its age today
        Ra, Rb = model.rotation(age, lo, model.anchor), model.rotation(age, hi, model.anchor)
        if Ra is None or Rb is None:
            continue
        pa, pb = a[["x", "y", "z"]].values @ Ra.T, b[["x", "y", "z"]].values @ Rb.T
        d = np.r_[geo.chord_to_km(cKDTree(pb).query(pa)[0]), geo.chord_to_km(cKDTree(pa).query(pb)[0])]
        lon, lat = geo.xyz_to_lonlat(pa.mean(axis=0))
        rows.append(dict(age=age, t_near=a["t_near"].iloc[0], pid=lo, conj=hi, n_points=len(d),
                         dist=float(np.median(d)), dist_p90=float(np.percentile(d, 90)),
                         plon=lon[0], plat=lat[0], label=a["label"].iloc[0], region=a["region"].iloc[0]))
    if not rows:
        return empty, [], pd.DataFrame()
    tab = pd.DataFrame(rows)
    tab["p"] = ramp(tab["dist"].values, p["ok_km"], p["bad_km"])
    series = tab.groupby("t_near").agg(score=("p", "mean"), n=("p", "size"),
                                       distance_median_km=("dist", "median")).reset_index()
    series = series.rename(columns={"t_near": "time"})
    nt = tab.groupby("t_near")["p"].transform("size")
    bad = tab[tab["p"] < 1]
    issues = []
    for r, n_t in zip(bad.itertuples(), nt[bad.index]):
        issues.append(dict(
            time=r.t_near, criterion="seafloor_spreading", loss=(1 - r.p) / n_t, lon=r.plon, lat=r.plat,
            plate_a_id=r.pid, plate_b_id=r.conj, plate_a=model.plate_name(r.pid),
            plate_b=model.plate_name(r.conj), feature=r.label, region=r.region, value=r.dist, unit="km",
            extent=r.n_points, extent_unit="isochron points",
            detail=f"conjugate isochrons of {r.age:g} Ma lie {r.dist:.0f} km from each other at that time"))
    return series, issues, tab


# ------------------------------------------------------------------------ distance tests
def _boundary_trees(snap, conv_min):
    """KD-trees of the boundary points of a snapshot, one per kind of target.

    `sz` holds the subduction zones, `conv` the subduction zones and every other
    boundary converging faster than `conv_min` cm/yr, `any` all boundaries.
    Each entry is (tree or None, table of the points in the tree)."""
    b = snap.boundaries
    tr = snap.trenches
    conv = b[(b["ftype"] == "SubductionZone") | (b["conv_orth"] > conv_min)]
    out = {}
    for key, tab in (("sz", tr), ("conv", conv), ("any", b)):
        out[key] = (cKDTree(tab[["x", "y", "z"]].values) if len(tab) else None, tab)
    return out


def distance_step(snap, data, cfg):
    """Distances of all data whose age range includes this time to the plate boundaries."""
    t = snap.t
    conv_min = float(cfg["criteria"].get("metamorphism", {}).get("convergent_min_cm_yr", 0.5))
    trees = _boundary_trees(snap, conv_min)
    used = set()
    for crit in DISTANCE_CRITERIA:
        c = cfg["criteria"].get(crit, {})
        if c.get("enabled", False):
            used.update(c.get("datasets", []))
    out = []
    for name in sorted(used):
        df = data.get(name)
        if df is None:
            continue
        m = df["in_range"].values & np.isfinite(df["pid"].values) & (
            ((df["age_min"].values - df["tol"].values <= t) & (df["age_max"].values + df["tol"].values >= t))
            | (df["t_near"].values == t))
        if not m.any():
            continue
        sub = df[m]
        xyz, ok = snap.model.reconstruct_points(sub[["x", "y", "z"]].values, sub["pid"].values, t)
        rec = pd.DataFrame({"ds": name, "i": sub.index.values, "t": t, "ok": ok})
        lon, lat = geo.xyz_to_lonlat(np.nan_to_num(xyz))
        rec["plon"], rec["plat"] = np.where(ok, lon, np.nan), np.where(ok, lat, np.nan)
        q = np.nan_to_num(xyz)
        for key in ("sz", "conv", "any"):
            tree, tab = trees[key]
            if tree is None:
                rec[f"d_{key}"] = np.inf
                if key == "sz":
                    rec["side"], rec["sz_feature"] = 0, ""
                    rec["over_pid"], rec["sub_pid"] = np.nan, np.nan
                continue
            chord, j = tree.query(q)
            rec[f"d_{key}"] = np.where(ok, geo.chord_to_km(chord), np.nan)
            if key == "sz":
                near = tab.iloc[j]
                n = near[["nx", "ny", "nz"]].values
                p0 = near[["x", "y", "z"]].values
                left = np.sign(((q - p0) * n).sum(axis=1))
                rec["side"] = (left * near["over_sign"].values).astype(int)   # +1 overriding, -1 subducting
                rec["sz_feature"] = near["fname"].values
                rec["over_pid"] = near["over_pid"].values
                rec["sub_pid"] = near["sub_pid"].values
        out.append(rec)
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame()


def _record_scores(rec, df, crit, p):
    """Consistency score p (0-1) and the distance it is based on, per record."""
    if crit in ("arc_magmatism", "arc_zircon"):
        over = ramp(rec["d_sz"].values, p["overriding_ok_km"], p["overriding_bad_km"])
        sub = ramp(rec["d_sz"].values, p["subducting_ok_km"], p["subducting_bad_km"])
        return np.where(rec["side"].values >= 0, over, sub), rec["d_sz"].values
    if "target" in p:                          # one class, one target boundary
        dist = rec[_TARGET_COLUMN[p["target"]]].values
        return ramp(dist, p["ok_km"], p["bad_km"]), dist
    cls = df.loc[rec["i"].values, "cls"].values
    score = np.full(len(rec), np.nan)
    dist = np.full(len(rec), np.nan)
    for c in ("low", "mid", "high"):
        m = cls == c
        if not m.any():
            continue
        dist[m] = rec[_TARGET_COLUMN[p[c]["target"]]].values[m]
        score[m] = ramp(dist[m], p[c]["ok_km"], p[c]["bad_km"])
    return score, dist


def score_distance_criterion(model, crit, p, data, records, times):
    """Series, issues and per-datum table of one distance criterion."""
    parts = []
    for ds in p["datasets"]:
        if ds not in data or not len(records):
            continue
        rec = records[(records["ds"] == ds) & records["ok"]].copy()
        if not len(rec):
            continue
        df = data[ds]
        rec["p"], rec["dist"] = _record_scores(rec, df, crit, p)
        rec["dt"] = np.abs(rec["t"].values - df.loc[rec["i"].values, "age"].values)
        # the best-fitting time within the age range of each datum
        rec = rec.sort_values(["i", "p", "dt"], ascending=[True, False, True]).drop_duplicates("i")
        cols = ["t_near", "pid", "lon", "lat", "region", "label", "cls", "age"]
        rec = rec.join(df[cols], on="i")
        parts.append(rec)
    if not parts:
        return pd.DataFrame(columns=["time", "score", "n"]), [], pd.DataFrame()
    tab = pd.concat(parts, ignore_index=True)
    tab = tab[tab["p"].notna()]
    tab["cell"] = geo.cell_id(tab["lon"].values, tab["lat"].values, p["cell_deg"])
    cl = tab.groupby(["t_near", "pid", "cell", "cls"]).agg(
        p=("p", "mean"), dist=("dist", "median"), n=("p", "size"), side=("side", "median"),
        plon=("plon", "first"), plat=("plat", "first"), region=("region", "first"),
        label=("label", "first"), sz=("sz_feature", "first"), ds=("ds", "first")).reset_index()
    series = cl.groupby("t_near").agg(raw=("p", "mean"), n=("p", "size"),
                                      distance_median_km=("dist", "median")).reset_index()
    series = series.rename(columns={"t_near": "time"})
    # The rock record is never a pure sample of the targeted setting, so even a
    # correct reconstruction leaves some data far from the boundary. `reference_score`
    # is the mean raw score obtained for the well-constrained recent past; the score
    # is expressed relative to it and the losses of the individual data are rescaled
    # so that they still add up to 1 - score.
    ref = float(p.get("reference_score") or 1.0)
    series["score"] = np.minimum(1.0, series["raw"] / ref)
    series["scale"] = np.divide(1 - series["score"], 1 - series["raw"],
                                out=np.zeros(len(series)), where=series["raw"] < 1)
    series = series.rename(columns={"raw": "raw_score"})
    scale = cl["t_near"].map(series.set_index("time")["scale"])
    nt = cl.groupby("t_near")["p"].transform("size") / scale.where(scale > 0, np.nan)
    series = series.drop(columns="scale")
    bad = cl[(cl["p"] < 1) & nt.notna()]
    what = {"arc_magmatism": "arc-type magmatism", "arc_zircon": "igneous zircon",
            "metamorphism": "metamorphism", "ophiolites": "ophiolite",
            "detrital_zircon": "sediment rich in zircons of its own age"}.get(crit, crit.replace("_", " "))
    issues = []
    for r, n_t in zip(bad.itertuples(), nt[bad.index]):
        if "target" in p:
            detail = f"{what} {r.dist:.0f} km from the nearest {_TARGET_NAME[p['target']]}"
        elif crit == "metamorphism":
            detail = f"{r.cls} T/P {what} {r.dist:.0f} km from the nearest {_TARGET_NAME[p[r.cls]['target']]}"
        elif r.side < 0:
            detail = f"{what} on the subducting plate, {r.dist:.0f} km from the trench"
        else:
            detail = f"{what} {r.dist:.0f} km from the nearest trench"
        issues.append(dict(
            time=r.t_near, criterion=crit, loss=(1 - r.p) / n_t, lon=r.plon, lat=r.plat,
            plate_a_id=r.pid, plate_b_id=np.nan, plate_a=model.plate_name(r.pid), plate_b="",
            feature=r.label or r.sz, region=r.region, value=r.dist, unit="km",
            extent=r.n, extent_unit="samples", detail=detail))
    return series, issues, tab


# --------------------------------------------------------------------------- diagnostics
def _evidence_tree(snap, data, names, window):
    """KD-tree of the data that could document a boundary at the snapshot time.

    All data of the named datasets whose age lies within `window` Myr of the
    snapshot time are reconstructed to that time. Returns (tree or None,
    number of data)."""
    t = snap.t
    pts = []
    for name in names:
        df = data.get(name)
        if df is None:
            continue
        m = np.isfinite(df["pid"].values) & (df["age_min"].values - window <= t) & (
            df["age_max"].values + window >= t)
        if not m.any():
            continue
        xyz, ok = snap.model.reconstruct_points(df.loc[m, ["x", "y", "z"]].values,
                                                df.loc[m, "pid"].values, t)
        pts.append(xyz[ok])
    pts = np.vstack(pts) if pts else np.zeros((0, 3))
    return (cKDTree(pts) if len(pts) else None), len(pts)


def _events(snap, name, pts, supported, value):
    """Diagnostic events of a set of boundary points.

    One event per boundary feature and plate pair: its length, the part of it
    with evidence nearby (`supported`), and the peak of `value`."""
    out = []
    if not len(pts):
        return out
    pts = pts.assign(_sup=supported, _val=value,
                     _a=np.fmin(pts["left_pid"], pts["right_pid"]),
                     _b=np.fmax(pts["left_pid"], pts["right_pid"]))
    for (fid, pa, pb), g in pts.groupby(["fid", "_a", "_b"], dropna=False):
        c = (g[["x", "y", "z"]].values * g["length_km"].values[:, None]).sum(axis=0)
        lon, lat = geo.xyz_to_lonlat(c)
        first = g.iloc[0]
        L = g["length_km"].sum()
        out.append(dict(
            time=snap.t, diagnostic=name, lon=float(lon[0]), lat=float(lat[0]),
            plate_a_id=pa, plate_b_id=pb, plate_a=first["left_name"], plate_b=first["right_name"],
            feature=first["fname"] or first["ftype"], length_km=float(L),
            supported_km=float((g["_sup"] * g["length_km"]).sum()),
            value=float(np.nanmax(np.abs(g["_val"]))) if g["_val"].notna().any() else np.nan))
    return out


def subduction_support(snap, data, p):
    """Share of continental-margin trench length with arc magmatism of the right age nearby."""
    tr = snap.trenches
    tr = tr[tr["over_sign"] != 0]
    cont = snap.side_is_continental(tr, tr["over_sign"].values, p["continental_offset_km"])
    tr = tr[cont]
    tree, n_ev = _evidence_tree(snap, data, p["datasets"], p["age_window_myr"])
    if not len(tr):
        return dict(n=n_ev, margin_trench_km=0.0, supported_pct=np.nan), []
    if tree is None:
        sup = np.zeros(len(tr), dtype=bool)
    else:
        chord, _ = tree.query(tr[["x", "y", "z"]].values)
        sup = chord <= geo.km_to_chord(p["distance_km"])
    L = tr["length_km"].values
    row = dict(n=n_ev, margin_trench_km=float(L.sum()),
               supported_pct=float(100 * L[sup].sum() / L.sum()))
    events = [e for e in _events(snap, "unsupported_subduction", tr, sup, tr["conv_orth"].values)
              if e["supported_km"] < 0.25 * e["length_km"]]
    return row, events


def collisions(snap, data, p):
    """Continental crust entering a trench, and continent-continent convergence on other boundaries."""
    off = p["continental_offset_km"]
    tr = snap.trenches
    tr = tr[(tr["over_sign"] != 0) & (tr["conv_orth"] > p["convergent_min_cm_yr"])]
    sub_cont = snap.side_is_continental(tr, -tr["over_sign"].values, off)
    a = tr[sub_cont]
    b = snap.boundaries
    b = b[(b["ftype"] != "SubductionZone") & (b["conv_orth"] > p["convergent_min_cm_yr"])]
    both = snap.side_is_continental(b, 1, off) & snap.side_is_continental(b, -1, off)
    b = b[both]
    tree, n_ev = _evidence_tree(snap, data, p["datasets"], p["age_window_myr"])
    events, lengths, sup_len = [], 0.0, 0.0
    for name, tab in (("continental_subduction", a), ("continent_continent_convergence", b)):
        if not len(tab):
            continue
        if tree is None:
            sup = np.zeros(len(tab), dtype=bool)
        else:
            chord, _ = tree.query(tab[["x", "y", "z"]].values)
            sup = chord <= geo.km_to_chord(p["distance_km"])
        lengths += tab["length_km"].sum()
        sup_len += tab["length_km"].values[sup].sum()
        events += _events(snap, name, tab, sup, tab["conv_orth"].values)
    row = dict(n=n_ev, collision_km=float(lengths),
               supported_pct=float(100 * sup_len / lengths) if lengths > 0 else np.nan)
    return row, events
