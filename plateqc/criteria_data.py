"""Criteria that confront the model with observations.

Two kinds of test are implemented.

* Paleolatitude: each paleomagnetic pole gives the paleolatitude of its
  sampling site; the model predicts that latitude by reconstructing the site
  in the paleomagnetic frame. A paleolatitude does not change under a local
  vertical-axis rotation, so the test also holds in deformed belts.
* Distance tests: arc magmatism and metamorphic rocks are reconstructed with
  the model and their distance to the plate boundary they should be close to
  (trench, any convergent boundary) is measured at the time they formed.

The distance tests run inside the time loop (`distance_step`), one call per
reconstruction time, and are scored afterwards (`score_distance_criterion`) so
that each datum is judged at the time within its age range that fits best.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from . import geo
from .geo import ramp

DISTANCE_CRITERIA = ("arc_magmatism", "arc_zircon", "metamorphism")


def nearest_step(age, times):
    times = np.asarray(times, dtype=float)
    idx = np.abs(np.asarray(age, dtype=float)[:, None] - times[None, :]).argmin(axis=1)
    return times[idx]


def prepare(data, cfg, times):
    """Add the per-run columns used by the time loop (nearest step, age tolerance)."""
    tol = {}
    for crit in DISTANCE_CRITERIA:
        c = cfg["criteria"].get(crit, {})
        if c.get("enabled", True):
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
    anchor = model.paleomag_anchor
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
    ages = np.round(f["age"].values)
    for i, (a, pid) in enumerate(zip(ages, f["pid"].values)):
        R = model.rotation(a, int(pid), anchor)
        if R is None:
            continue
        lam_pred[i] = np.degrees(np.arcsin(np.clip((R @ site[i])[2], -1, 1)))
        Rm = R if anchor == model.anchor else model.rotation(a, int(pid), model.anchor)
        if Rm is not None:
            lo, la = geo.xyz_to_lonlat(Rm @ site[i])
            plon[i], plat[i] = lo[0], la[0]
    f["lat_obs"], f["lat_pred"], f["plon"], f["plat"] = lam_obs, lam_pred, plon, plat
    f["plate"] = [model.plate_name(x) for x in f["pid"].values]
    # either polarity is accepted: the hemisphere of a pole is ambiguous in deep time
    f["misfit"] = np.minimum(np.abs(lam_pred - lam_obs), np.abs(lam_pred + lam_obs))
    # positive where the model places the site at a higher latitude than the pole does
    f["dlat"] = np.abs(lam_pred) - np.abs(lam_obs)
    f["excess"] = np.maximum(0.0, f["misfit"] - f["a95"].fillna(0.0))
    f["p"] = ramp(f["excess"].values, p["excess_ok_deg"], p["excess_bad_deg"])
    f.loc[~np.isfinite(f["misfit"]), "p"] = np.nan
    return f


def score_paleolatitude(model, data, p, times):
    if model.paleomag_anchor is None:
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
            detail=f"observed {abs(r.lat_obs):.0f} deg, model {abs(r.lat_pred):.0f} deg (A95 {r.a95:.0f} deg; {r.ds})"))
    return series, issues, tab


# ------------------------------------------------------------------------ distance tests
def _boundary_trees(snap, conv_min):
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
        if c.get("enabled", True):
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
    cls = df.loc[rec["i"].values, "cls"].values
    score = np.full(len(rec), np.nan)
    dist = np.full(len(rec), np.nan)
    for c in ("low", "mid", "high"):
        m = cls == c
        if not m.any():
            continue
        col = {"subduction": "d_sz", "convergent": "d_conv", "any": "d_any"}[p[c]["target"]]
        dist[m] = rec[col].values[m]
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
            "metamorphism": "metamorphism"}[crit]
    issues = []
    for r, n_t in zip(bad.itertuples(), nt[bad.index]):
        if crit == "metamorphism":
            target = {"subduction": "trench", "convergent": "convergent boundary",
                      "any": "plate boundary"}[p[r.cls]["target"]]
            detail = f"{r.cls} T/P {what} {r.dist:.0f} km from the nearest {target}"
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
