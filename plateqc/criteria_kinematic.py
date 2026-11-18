"""Criteria that need only the plate model itself.

Every function takes a `Snap` and the criterion's parameters and returns
`(row, issues)`: `row` holds the score (0-1), the evidence count `n` and a few
diagnostics; `issues` is a list of records whose `loss` values sum to
`1 - score`, so that each issue is directly the share of quality it costs.
"""
from __future__ import annotations

import math

import numpy as np
import pandas as pd

from . import geo
from .geo import ramp


def _issue(snap, criterion, loss, lon, lat, **kw):
    """Issue record with every field the report expects; keyword arguments override the defaults.

    `loss` is the share of the criterion's lost score (1 - score) at this time
    that the issue accounts for."""
    rec = dict(time=snap.t, criterion=criterion, loss=float(loss), lon=float(lon), lat=float(lat),
               plate_a_id=np.nan, plate_b_id=np.nan, plate_a="", plate_b="", feature="",
               region="", value=np.nan, unit="", extent=np.nan, extent_unit="", detail="")
    rec.update(kw)
    return rec


def _centroid(df, w=None):
    """(lon, lat) of the weighted mean position of the rows of `df`, which hold unit vectors in x, y, z."""
    xyz = df[["x", "y", "z"]].values
    w = np.ones(len(df)) if w is None else np.asarray(w, dtype=float)
    c = (xyz * w[:, None]).sum(axis=0)
    lon, lat = geo.xyz_to_lonlat(c)
    return float(lon[0]), float(lat[0])


def _boundary_issues(snap, criterion, pts, deficit, total_weight, value, unit, detail):
    """Aggregate per-point deficits (length-weighted) into one issue per boundary feature and plate pair."""
    out = []
    pts = pts.assign(_def=deficit * pts["length_km"].values, _val=value)
    pts = pts[pts["_def"] > 0]
    if not len(pts) or total_weight <= 0:
        return out
    a = np.fmin(pts["left_pid"].values, pts["right_pid"].values)
    b = np.fmax(pts["left_pid"].values, pts["right_pid"].values)
    pts = pts.assign(_a=a, _b=b)
    for (fid, pa, pb), g in pts.groupby(["fid", "_a", "_b"], dropna=False):
        lon, lat = _centroid(g, g["_def"].values)
        first = g.iloc[0]
        left_is_a = first["left_pid"] == pa
        out.append(_issue(
            snap, criterion, g["_def"].sum() / total_weight, lon, lat,
            plate_a_id=pa, plate_b_id=pb,
            plate_a=first["left_name"] if left_is_a else first["right_name"],
            plate_b=first["right_name"] if left_is_a else first["left_name"],
            feature=first["fname"] or first["ftype"],
            value=float(g["_val"].iloc[np.argmax(np.abs(g["_val"].values))]), unit=unit,
            extent=float(g["length_km"].sum()), extent_unit="km", detail=detail))
    return out


# --------------------------------------------------------------------------- topology
def topology(snap, p):
    """Global coverage by exactly one plate, subduction polarity, and two-sided boundaries."""
    g, b = snap.grid, snap.boundaries
    gap = float((~g["located"]).mean())
    overlap = float((g["cover"] > 1).mean())
    s_cov = float(ramp(gap + overlap, p["gap_overlap_ok"], p["gap_overlap_bad"]))

    tr = snap.trenches
    sz_len = tr["length_km"].sum()
    nopol = tr[tr["over_sign"] == 0]
    f_pol = float(nopol["length_km"].sum() / sz_len) if sz_len > 0 else 0.0
    total_len = b["length_km"].sum()
    oneside = b[b["left_pid"].isna() | b["right_pid"].isna()]
    f_side = float(oneside["length_km"].sum() / total_len) if total_len > 0 else 0.0

    score = s_cov * (1 - f_pol) * (1 - f_side)
    deficits = {"cov": 1 - s_cov, "pol": f_pol, "side": f_side}
    dsum = sum(deficits.values())
    issues = []
    if dsum > 0 and score < 1:
        loss = {k: (1 - score) * v / dsum for k, v in deficits.items()}
        # coverage: gaps as one issue per connected plate-less region is overkill; use
        # one issue for all gaps and one per overlapping plate set.
        n_bad = int((~g["located"]).sum() + (g["cover"] > 1).sum())
        if loss["cov"] > 0 and n_bad:
            node_area = 4 * math.pi * geo.EARTH_RADIUS_KM ** 2 / len(g)
            gaps = g[~g["located"]]
            if len(gaps):
                lon, lat = _centroid(gaps)
                issues.append(_issue(snap, "topology", loss["cov"] * len(gaps) / n_bad, lon, lat,
                                     feature="gap in plate coverage", value=gap * 100, unit="% of surface",
                                     extent=len(gaps) * node_area, extent_unit="km2",
                                     detail="area covered by no plate polygon"))
            for key, idx in snap.overlap_pairs().items():
                tps = [snap.plates[k].get_feature() for k in key]
                sub = g.iloc[idx]
                lon, lat = _centroid(sub)
                issues.append(_issue(
                    snap, "topology", loss["cov"] * len(idx) / n_bad, lon, lat,
                    plate_a_id=tps[0].get_reconstruction_plate_id(),
                    plate_b_id=tps[1].get_reconstruction_plate_id(),
                    plate_a=tps[0].get_name() or "", plate_b=tps[1].get_name() or "",
                    feature="overlapping plate polygons", value=len(idx) / len(g) * 100,
                    unit="% of surface", extent=len(idx) * node_area, extent_unit="km2",
                    detail="area covered by more than one plate polygon"))
        if loss["pol"] > 0:
            issues += _boundary_issues(snap, "topology", nopol, np.ones(len(nopol)),
                                       nopol["length_km"].sum() / loss["pol"], np.nan, "",
                                       "subduction zone without Left/Right polarity")
        if loss["side"] > 0:
            issues += _boundary_issues(snap, "topology", oneside, np.ones(len(oneside)),
                                       oneside["length_km"].sum() / loss["side"], np.nan, "",
                                       "boundary with a plate on one side only")
    row = dict(score=score, n=len(snap.plates), gap_pct=gap * 100, overlap_pct=overlap * 100,
               sz_no_polarity_pct=f_pol * 100, one_sided_boundary_pct=f_side * 100,
               n_plates=len(snap.plates), n_networks=len(snap.networks))
    return row, issues


# ----------------------------------------------------------------- continental overlap
def continental_overlap(snap, p):
    """Rigid continental blocks of different plates must not occupy the same place.

    Present-day continental polygons include stretched margins, so conjugate
    margins overlap by design when a rift is closed. Such overlaps are shallow.
    Every grid node inside an overlap is therefore judged by its depth, the
    distance to the nearer edge of the overlap; the score is the share of the
    continental area that is free of deep overlap.
    """
    g = snap.grid
    n_cont = int((g["cont_cover"] > 0).sum())
    empty = dict(score=np.nan, n=0, overlap_pct=np.nan, deep_overlap_pct=np.nan, depth_p95_km=np.nan,
                 continental_area_pct=0.0)
    if not n_cont:
        return empty, []
    pairs, depth = snap.continental_overlaps()
    deficit = np.where(np.isfinite(depth), 1 - ramp(np.nan_to_num(depth), p["ok_km"], p["bad_km"]), 0.0)
    inside = np.isfinite(depth)
    node_area = 4 * math.pi * geo.EARTH_RADIUS_KM ** 2 / len(g)
    issues = []
    for key, idx in pairs.items():
        d = float(deficit[idx].sum())
        if d <= 0:
            continue
        lon, lat = _centroid(g.iloc[idx], deficit[idx])
        issues.append(_issue(
            snap, "continental_overlap", d / n_cont, lon, lat, plate_a_id=key[0], plate_b_id=key[1],
            plate_a=snap.model.plate_name(key[0]), plate_b=snap.model.plate_name(key[1]),
            feature="overlapping continental blocks", value=float(np.nanmax(depth[idx])),
            unit="km overlap depth", extent=len(idx) * node_area, extent_unit="km2",
            detail="continental blocks of different plates overlap more deeply than stretched margins do"))
    row = dict(score=1 - float(deficit.sum()) / n_cont, n=n_cont,
               overlap_pct=100 * float(inside.sum()) / n_cont,
               deep_overlap_pct=100 * float((depth > p["ok_km"]).sum()) / n_cont,
               depth_p95_km=float(np.nanpercentile(depth, 95)) if inside.any() else 0.0,
               continental_area_pct=100 * n_cont / len(g))
    return row, issues


# ------------------------------------------------------------------ crust on its plate
def crust_on_plate(snap, p):
    """Continental crust moves with the rigid plate whose polygon it lies in.

    A continental block that follows a rotation of its own while it lies
    inside another plate's polygon moves through that plate with no boundary
    between them. The speed of the block relative to the plate is read at
    every continental grid node (see `Snap.crust_against_plate`); nodes within
    `edge_km` of the plate's outline are left out, because a margin hanging
    over a boundary is a matter of the polygon file. The score is the share of
    the continental area that moves with its plate.
    """
    g = snap.grid
    n_cont = int((g["cont_cover"] > 0).sum())
    empty = dict(score=np.nan, n=0, moving_pct=np.nan, speed_p95=np.nan)
    if not n_cont:
        return empty, []
    m = snap.crust_against_plate(p["ok_cm_yr"])
    m = m[m["inner_km"] > p["edge_km"]]
    deficit = 1 - ramp(m["speed"].values, p["ok_cm_yr"], p["bad_cm_yr"]) if len(m) else np.zeros(0)
    node_area = 4 * math.pi * geo.EARTH_RADIUS_KM ** 2 / len(g)
    issues = []
    if len(m):
        m = m.assign(deficit=deficit)
        for (blk, P), q in m.groupby(["block", "plate"]):
            d = float(q["deficit"].sum())
            if d <= 0:
                continue
            lon, lat = _centroid(g.iloc[q["node"].values], q["deficit"].values)
            issues.append(_issue(
                snap, "crust_on_plate", d / n_cont, lon, lat, plate_a_id=int(blk), plate_b_id=int(P),
                plate_a=snap.model.plate_name(int(blk)), plate_b=snap.model.plate_name(int(P)),
                feature="continental block inside another plate", value=float(q["speed"].median()),
                unit="cm/yr relative to the plate", extent=len(q) * node_area, extent_unit="km2",
                detail="a continental block moves through the plate whose polygon it lies in, "
                       "with no boundary between them"))
    row = dict(score=1 - float(deficit.sum()) / n_cont, n=n_cont,
               moving_pct=100 * len(m) / n_cont,
               speed_p95=float(np.percentile(m["speed"], 95)) if len(m) else 0.0)
    return row, issues


# ---------------------------------------------------------------- boundary kinematics
def boundary_kinematics(snap, p):
    """Ridges must diverge, trenches converge, transforms slip along strike."""
    b = snap.boundaries
    b = b[np.isfinite(b["conv_orth"])]
    ok, bad = p["wrong_sign_ok_cm_yr"], p["wrong_sign_bad_cm_yr"]
    parts = []
    div = b[b["ftype"].isin(p["divergent_types"])]
    parts.append(("div", div, 1 - ramp(div["conv_orth"].values, ok, bad), div["conv_orth"].values,
                  "divergent boundary that converges"))
    con = b[b["ftype"].isin(p["convergent_types"])]
    parts.append(("con", con, 1 - ramp(-con["conv_orth"].values, ok, bad), con["conv_orth"].values,
                  "subduction zone that diverges"))
    trf = b[b["ftype"].isin(p["transform_types"])]
    excess = np.abs(trf["conv_orth"].values) - math.tan(math.radians(p["transform_max_obliquity_deg"])) * np.abs(
        trf["conv_par"].values)
    parts.append(("trf", trf, 1 - ramp(excess, ok, bad), trf["conv_orth"].values,
                  "transform with a large boundary-normal velocity"))
    total = sum(part[1]["length_km"].sum() for part in parts)
    issues, row = [], {}
    lost = 0.0
    for tag, pts, deficit, val, detail in parts:
        L = pts["length_km"].sum()
        d = float((deficit * pts["length_km"].values).sum())
        row[f"{tag}_ok_pct"] = 100 * (1 - d / L) if L > 0 else np.nan
        row[f"{tag}_length_km"] = L
        lost += d
        issues += _boundary_issues(snap, "boundary_kinematics", pts, deficit, total, val,
                                   "cm/yr convergence", detail)
    row.update(score=1 - lost / total if total > 0 else np.nan, n=len(b))
    return row, issues


# --------------------------------------------------------------------- boundary rates
def boundary_rates(snap, p):
    """Spreading and convergence rates within plausible bounds."""
    b = snap.boundaries
    b = b[np.isfinite(b["conv_orth"])]
    mor = b[b["ftype"].isin(p["spreading_types"]) & (b["conv_orth"] < 0)]
    rate_m = np.hypot(mor["conv_orth"].values, mor["conv_par"].values)
    sz = b[b["ftype"].isin(p["convergent_types"]) & (b["conv_orth"] > 0)]
    rate_s = sz["conv_orth"].values
    d_m = 1 - ramp(rate_m, p["spreading_ok_cm_yr"], p["spreading_bad_cm_yr"])
    d_s = 1 - ramp(rate_s, p["convergence_ok_cm_yr"], p["convergence_bad_cm_yr"])
    total = mor["length_km"].sum() + sz["length_km"].sum()
    lost = float((d_m * mor["length_km"].values).sum() + (d_s * sz["length_km"].values).sum())
    issues = _boundary_issues(snap, "boundary_rates", mor, d_m, total, rate_m, "cm/yr full spreading rate",
                              "spreading faster than the plausible maximum")
    issues += _boundary_issues(snap, "boundary_rates", sz, d_s, total, rate_s, "cm/yr convergence",
                               "convergence faster than the plausible maximum")

    def q(x, w, f):
        """Length-weighted quantile `f` of `x`."""
        if len(x) == 0:
            return np.nan
        o = np.argsort(x)
        c = np.cumsum(w[o]) / w.sum()
        return float(x[o][np.searchsorted(c, f)])

    row = dict(score=1 - lost / total if total > 0 else np.nan, n=len(mor) + len(sz),
               spreading_median=q(rate_m, mor["length_km"].values, 0.5),
               spreading_p95=q(rate_m, mor["length_km"].values, 0.95),
               convergence_median=q(rate_s, sz["length_km"].values, 0.5),
               convergence_p95=q(rate_s, sz["length_km"].values, 0.95),
               ridge_length_km=mor["length_km"].sum(), trench_length_km=snap.trenches["length_km"].sum())
    return row, issues


# ------------------------------------------------------------------------ plate speed
def plate_speed(snap, p):
    """RMS plate speeds against the tectonic speed limits of Zahirovic et al. (2015)."""
    g = snap.grid
    g = g[np.isfinite(g["speed"]) & ~g["network"]]
    issues, lost, total = [], 0.0, 0
    rms_all = math.sqrt(float((g["speed"] ** 2).mean())) if len(g) else np.nan
    cont = g[g["continental"]]
    rms_cont = math.sqrt(float((cont["speed"] ** 2).mean())) if len(cont) else np.nan
    worst = (0.0, "")
    for (pid, name), sub in g.groupby(["pid", "plate"]):
        if len(sub) < p["min_nodes"]:
            continue
        rms = math.sqrt(float((sub["speed"] ** 2).mean()))
        cf = float(sub["continental"].mean())
        continental = cf >= p["continental_fraction_split"]
        ok, bad = ((p["continental_ok_cm_yr"], p["continental_bad_cm_yr"]) if continental
                   else (p["oceanic_ok_cm_yr"], p["oceanic_bad_cm_yr"]))
        d = 1 - float(ramp(rms, ok, bad))
        total += len(sub)
        lost += d * len(sub)
        if rms > worst[0]:
            worst = (rms, name or str(int(pid)))
        if d > 0:
            lon, lat = _centroid(sub)
            issues.append(dict(_pid=pid, _name=name, _d=d * len(sub), lon=lon, lat=lat, rms=rms, cf=cf,
                               kind="continental" if continental else "oceanic", lim=ok,
                               area=len(sub) / len(snap.grid)))
    out = []
    for i in issues:
        out.append(_issue(
            snap, "plate_speed", i["_d"] / total, i["lon"], i["lat"], plate_a_id=i["_pid"],
            plate_a=i["_name"], feature="plate speed", value=i["rms"], unit="cm/yr RMS",
            extent=i["area"] * 100, extent_unit="% of surface",
            detail=f"{i['kind']} plate ({100 * i['cf']:.0f}% continental) above the {i['lim']:g} cm/yr limit"))
    row = dict(score=1 - lost / total if total else np.nan, n=total, rms_global=rms_all,
               rms_continental=rms_cont, fastest_plate_rms=worst[0], fastest_plate=worst[1])
    return row, out


# ----------------------------------------------------------------------- net rotation
def net_rotation(snap, p):
    """Net lithospheric rotation (deg/Myr) from the global velocity grid."""
    g = snap.grid
    g = g[np.isfinite(g["speed"])]
    if not len(g):
        return dict(score=np.nan, n=0, net_rotation_deg_myr=np.nan), []
    r = g[["x", "y", "z"]].values
    v = g[["vx", "vy", "vz"]].values * 10.0 / geo.EARTH_RADIUS_KM       # rad/Myr on the unit sphere
    omega = 1.5 * np.cross(r, v).mean(axis=0)
    nr = float(np.degrees(np.linalg.norm(omega)))
    score = float(ramp(nr, p["ok_deg_myr"], p["bad_deg_myr"]))
    issues = []
    if score < 1:
        lon, lat = geo.xyz_to_lonlat(omega)
        issues.append(_issue(snap, "net_rotation", 1 - score, lon[0], lat[0],
                             feature="net lithospheric rotation", value=nr, unit="deg/Myr",
                             detail=f"above {p['ok_deg_myr']:g} deg/Myr (location is the net-rotation pole)"))
    return dict(score=score, n=len(g), net_rotation_deg_myr=nr), issues


# ------------------------------------------------------------------- trench migration
def trench_migration(snap, p):
    """Trench-normal velocity of subduction zones (advance positive)."""
    tr = snap.trenches
    tr = tr[np.isfinite(tr["trench_advance"])]
    if not len(tr):
        return dict(score=np.nan, n=0), []
    v = tr["trench_advance"].values
    d = 1 - ramp(np.abs(v), p["ok_cm_yr"], p["bad_cm_yr"])
    w = tr["length_km"].values
    total = w.sum()
    issues = _boundary_issues(snap, "trench_migration", tr, d, total, v, "cm/yr trench advance",
                              "trench moving faster than the plausible range")
    o = np.argsort(v)
    c = np.cumsum(w[o]) / total
    # velocity of the subducting plate towards the trench: convergence plus the advance of the trench
    down = tr["conv_orth"].values + v
    ok = np.isfinite(down)
    row = dict(score=1 - float((d * w).sum() / total), n=len(tr),
               subducting_trenchward_pct=(100.0 * float(w[ok & (down > 0)].sum() / w[ok].sum())
                                          if ok.any() else np.nan),
               trench_median=float(v[o][np.searchsorted(c, 0.5)]),
               trench_p05=float(v[o][np.searchsorted(c, 0.05)]),
               trench_p95=float(v[o][np.searchsorted(c, 0.95)]),
               advancing_pct=float(100 * w[v > 0].sum() / total))
    return row, issues


# ------------------------------------------------------------------- driving forces
def _angle(S, M):
    """Angle in degrees between the slab-pull torques S and the torques the motion needs, -M (rows)."""
    cos = np.clip(-(S * M).sum(axis=1) / (np.linalg.norm(S, axis=1) * np.linalg.norm(M, axis=1)), -1, 1)
    return np.degrees(np.arccos(cos))


def plate_torques(snap):
    """Slab-pull and mantle-drag torque of every plate that subducts.

    Returns (rows, trenches). `rows` has one row per subducting plate, indexed
    by plate ID: the slab-pull torque (sx, sy, sz), the drag torque in the
    frame of the model (mx, my, mz), the length of trench at which the plate
    subducts (`trench_km`), the area of the plate in million km2
    (`area_mkm2`), the angle between the pull and the torque that the
    motion needs (`angle`, degrees), and the same angle after the net rotation
    of the lithosphere has been taken out of all plate velocities
    (`angle_nnr`). The second angle depends on the relative plate motions and
    the plate boundaries alone, not on the absolute frame of the model.
    `trenches` are the trench points with a polarity and a subducting plate.
    Both are None where there is nothing to evaluate."""
    tr = snap.trenches
    if len(tr):                                   # a time without trenches yields an empty, untyped table
        tr = tr.assign(sub_pid=pd.to_numeric(tr["sub_pid"], errors="coerce"))
        tr = tr[(tr["over_sign"] != 0) & tr["sub_pid"].notna()]
    g = snap.grid
    g = g[np.isfinite(g["pid"])]
    if not len(tr) or not len(g):
        return None, None
    r, v = g[["x", "y", "z"]].values, g[["vx", "vy", "vz"]].values
    drag = pd.DataFrame(-np.cross(r, v),
                        columns=["mx", "my", "mz"]).assign(pid=g["pid"].values).groupby("pid").sum()
    pos = tr[["x", "y", "z"]].values
    to_over = tr[["nx", "ny", "nz"]].values * tr["over_sign"].values[:, None]
    w = tr["length_km"].values
    pull = pd.DataFrame(np.cross(pos, to_over) * w[:, None], columns=["sx", "sy", "sz"]).assign(
        pid=tr["sub_pid"].values).groupby("pid").sum()
    rows = pull.join(drag, how="inner")
    rows["trench_km"] = tr.groupby("sub_pid")["length_km"].sum().reindex(rows.index)
    earth = 4 * math.pi * geo.EARTH_RADIUS_KM ** 2 / 1e6
    rows["area_mkm2"] = g.groupby("pid").size().reindex(rows.index) * earth / len(snap.grid)
    S, M = rows[["sx", "sy", "sz"]].values, rows[["mx", "my", "mz"]].values
    ns, nm = np.linalg.norm(S, axis=1), np.linalg.norm(M, axis=1)
    rows = rows[(ns > 0) & (nm > 0)]
    if not len(rows):
        return None, None
    S, M = rows[["sx", "sy", "sz"]].values, rows[["mx", "my", "mz"]].values
    rows = rows.assign(angle=_angle(S, M), angle_nnr=np.nan)
    # the same without the net rotation w of the lithosphere: v - w x r, and r x (w x r) = w - r (r.w)
    a = snap.grid
    a = a[np.isfinite(a[["vx", "vy", "vz"]].values).all(axis=1)]
    if len(a):
        net = 1.5 * np.cross(a[["x", "y", "z"]].values, a[["vx", "vy", "vz"]].values).mean(axis=0)
        still = pd.DataFrame(-np.cross(r, v) + net[None, :] - r * (r @ net)[:, None]).assign(
            pid=g["pid"].values).groupby("pid").sum().reindex(rows.index).values
        ok = np.linalg.norm(still, axis=1) > 0
        rows.loc[rows.index[ok], "angle_nnr"] = _angle(S[ok], still[ok])
    return rows, tr


def driving_forces(snap, p):
    """Plates move as the pull of their slabs requires (after Clennett et al., 2023).

    For every plate two torques are formed. The slab-pull torque sums
    r x n over the trenches at which the plate subducts, n being the
    horizontal normal of the trench that points to the overriding plate, with
    the same pull per unit length of trench everywhere. The mantle-drag torque
    is the sum of -r x v over the area of the plate: a resistance opposite to
    the motion relative to the mantle. In equilibrium the two cancel. Their
    residual, as a fraction of the slab-pull torque, depends on the strength
    of the pull relative to the drag; at the strength that suits the plate
    best it equals sin(theta), theta being the angle between the pull and the
    torque that the motion needs, and it is at least 1 once theta exceeds 90
    degrees, that is when the plate moves against its slabs. This smallest
    residual is the misfit of a plate. It needs none of the uncertain
    quantities (slab length, slab thickness, asthenospheric viscosity), only
    where the trenches are, which plate goes down, and how the plate moves.

    The misfit scores 1 up to `ok_misfit` and 0 from `bad_misfit`; plates are
    weighted by the length of trench at which they subduct. The result is
    expressed relative to `reference_score`, the level of the last 20 Myr,
    because slab pull is not the only force that drives a plate.
    """
    rows, tr = plate_torques(snap)
    if rows is None:
        return dict(score=np.nan, n=0), []
    angle = rows["angle"].values
    misfit = np.where(angle < 90, np.sin(np.radians(angle)), 1.0)
    deficit = 1 - ramp(misfit, p["ok_misfit"], p["bad_misfit"])
    L = rows["trench_km"].values
    total = float(L.sum())
    raw = 1 - float((deficit * L).sum()) / total
    ref = float(p.get("reference_score") or 1.0)
    score = min(1.0, raw / ref)
    scale = (1 - score) / (1 - raw) if raw < 1 else 0.0          # the issues account for 1 - score
    issues = []
    for pid, a, d, length in zip(rows.index, angle, deficit, L):
        if d <= 0 or scale <= 0:
            continue
        mine = tr[tr["sub_pid"] == pid]
        lon, lat = _centroid(mine, mine["length_km"].values)
        what = ("plate moves away from the trenches at which it subducts" if a > 90 else
                f"plate moves at {a:.0f} deg to the pull of its slabs")
        issues.append(_issue(
            snap, "driving_forces", d * length / total * scale, lon, lat, plate_a_id=pid,
            plate_a=snap.model.plate_name(pid), feature="slab pull", value=float(a),
            unit="deg between plate motion and slab pull", extent=float(length), extent_unit="km of trench",
            detail=f"{what} ({length:.0f} km of trench)"))
    order = np.argsort(angle)
    cum = np.cumsum(L[order]) / total
    row = dict(score=score, raw_score=raw, n=len(rows), trench_km=total,
               misfit_mean=float((misfit * L).sum() / total),
               angle_median_deg=float(angle[order][np.searchsorted(cum, 0.5)]),
               against_slabs_pct=float(100 * L[angle > 90].sum() / total),
               against_slabs_nnr_pct=float(100 * L[rows["angle_nnr"].values > 90].sum() / total))
    return row, issues


def slab_pull_plates(snap):
    """Every subducting plate of one reconstruction time against the pull of its slabs.

    One record per plate: the length of trench at which it subducts, its area, the angle
    between the pull of its slabs and the torque its motion needs in the frame
    of the model (`angle_deg`), the same angle after the net rotation of the
    lithosphere has been removed (`angle_nnr_deg`), the frame of the model at
    this time and the mean position of the trenches. A plate without a
    present-day polygon, an ocean basin that has since been subducted, takes
    the name of its plate polygon. `against_slab_pull` turns the records of a
    run into the list of contradictions."""
    rows, tr = plate_torques(snap)
    if rows is None:
        return []
    frame = snap.model.frame_at(snap.t) if hasattr(snap.model, "frame_at") else getattr(snap.model, "frame", "")
    out = []
    for pid, r in zip(rows.index, rows.itertuples()):
        mine = tr[tr["sub_pid"] == pid]
        lon, lat = _centroid(mine, mine["length_km"].values)
        name = snap.model.plate_name(pid)
        if name == str(int(pid)) and "sub_name" in mine:      # no present-day polygon: the name of the plate polygon
            own = mine["sub_name"].dropna().astype(str)
            own = own[own != ""]
            name = own.mode().iloc[0] if len(own) else name
        out.append(dict(time=snap.t, plate_id=pid, plate=name, trench_km=float(r.trench_km),
                        area_mkm2=float(r.area_mkm2), angle_deg=float(r.angle),
                        angle_nnr_deg=float(r.angle_nnr), frame=frame, lon=lon, lat=lat))
    return out


AGAINST_COLUMNS = ["plate_id", "plate", "t_old", "t_young", "duration_myr", "trench_km", "trench_km_max",
                   "area_mkm2", "angle_deg", "angle_nnr_deg", "lon", "lat"]


def against_slab_pull(plates, p, cfg):
    """Plates that move against the pull of their slabs: a list of contradictions, not a score.

    Slab pull is one force among several, so a plate is not expected to follow
    it closely, and a moderate angle between the two says little. A plate that
    moves away from the trenches at which it subducts is another matter: the
    largest force on it points the other way. `plates` holds the records of
    `slab_pull_plates` for all times of a run. A plate is against its slabs at
    a time when the angle exceeds `min_angle_deg` after the net rotation has
    been removed and, where the model is in a mantle frame, in the frame of
    the model as well: the first of the two angles does not depend on the
    absolute frame at all, so a contradiction that holds in both does not hang
    on the choice of frame. Times no further apart than the window of the
    quality factor (or two time steps) form one entry, as for the episodes of
    the criteria. An entry is listed when its times add up to at least
    `min_duration_myr` and the plate subducts along at least `min_trench_km`
    of trench (median over those times). The list is ordered by trench length
    x duration; trench length, plate area and angles are medians, the angle in
    the frame of the model over the times in a mantle frame."""
    if not len(plates):
        return pd.DataFrame(columns=AGAINST_COLUMNS)
    step = float(cfg["time"]["step"])
    gap = max(float(cfg["window_myr"]), 2 * step)
    limit = float(p["min_angle_deg"])
    mantle = (plates["frame"] == "mantle").values
    hit = plates[(plates["angle_nnr_deg"].values > limit) & (~mantle | (plates["angle_deg"].values > limit))]
    rows = []
    for pid, g in hit.groupby("plate_id"):
        g = g.sort_values("time")
        run = np.concatenate([[0], np.cumsum(np.diff(g["time"].values) > gap)])
        for _, e in g.groupby(run):
            duration = e["time"].nunique() * step
            km = float(e["trench_km"].median())
            if duration < float(p["min_duration_myr"]) or km < float(p["min_trench_km"]):
                continue
            peak = e.loc[e["trench_km"].idxmax()]
            own = e.loc[e["frame"] == "mantle", "angle_deg"]
            rows.append(dict(plate_id=pid, plate=e["plate"].mode().iloc[0], t_old=float(e["time"].max()),
                             t_young=float(e["time"].min()), duration_myr=float(duration), trench_km=km,
                             trench_km_max=float(e["trench_km"].max()),
                             area_mkm2=float(e["area_mkm2"].median()),
                             angle_deg=float(own.median()) if len(own) else np.nan,
                             angle_nnr_deg=float(e["angle_nnr_deg"].median()),
                             lon=float(peak["lon"]), lat=float(peak["lat"])))
    out = pd.DataFrame(rows, columns=AGAINST_COLUMNS)
    order = (out["trench_km"] * out["duration_myr"]).sort_values(ascending=False).index
    return out.loc[order].reset_index(drop=True)


# ------------------------------------------------------------- kinematic continuity
CM_YR_PER_RAD_MYR = geo.EARTH_RADIUS_KM * 0.1        # |omega x r| on the unit sphere -> cm/yr


def common_rotation(r, v):
    """Angular velocity that best explains the vectors `v` at the points `r` (least squares).

    For points covering the whole sphere this is the net rotation
    3/2 <r x v>; the general form also holds where only part of the sphere is
    sampled, as in a model of the continents alone.
    """
    M = len(r) * np.eye(3) - r.T @ r
    return np.linalg.solve(M, np.cross(r, v).sum(axis=0))


def kinematic_continuity(snap, p):
    """Change of plate velocity between successive stages.

    At a stage boundary t' the stage ending there, [t' + dt, t'], and the
    stage starting there, [t', t' - dt], give two velocities at every grid node
    of a rigid plate. The change common to all plates (a jump of the reference
    frame, expressed as the change of net rotation) is removed, so that the
    criterion is the same in every reference frame; it is reported as
    `frame_jump_deg_myr`. All stage boundaries within half a time step of the
    evaluated time are tested and their deficits averaged, which makes the
    score independent of the time step of the run.
    """
    t, dt = snap.t, snap.dt
    empty = dict(score=np.nan, n=0, jump_p50=np.nan, jump_p95=np.nan, jump_max=np.nan,
                 frame_jump_deg_myr=np.nan, area_above_ok_pct=np.nan)
    max_age = snap.cfg["model"].get("max_age")
    m = max(1, int(round(float(snap.cfg["time"]["step"]) / dt)))
    subs = [t + k * dt for k in range(-(m // 2), m - m // 2)]
    subs = [s for s in subs if s - dt >= 0 and (max_age is None or s + dt <= float(max_age))]
    g = snap.grid
    g = g[np.isfinite(g["pid"]) & ~g["network"]]
    if not len(g) or not subs:
        return empty, []
    r = g[["x", "y", "z"]].values
    pid_of = g["pid"].values
    pids = np.unique(pid_of)
    masks = {pid: pid_of == pid for pid in pids}
    jump = np.full((len(g), len(subs)), np.nan)
    speeds, frame = {}, []
    for j, s in enumerate(subs):
        dv = np.full((len(g), 3), np.nan)
        for pid in pids:
            w_old = snap.model.stage_omega(pid, s + dt, s)
            w_new = snap.model.stage_omega(pid, s, s - dt)
            if w_old is None or w_new is None:
                continue                   # no rotation on one side: the plate begins or ends here
            dv[masks[pid]] = np.cross(w_new - w_old, r[masks[pid]])
            speeds[(pid, j)] = (np.linalg.norm(np.cross(w_old, r[masks[pid]]), axis=1).mean(),
                                np.linalg.norm(np.cross(w_new, r[masks[pid]]), axis=1).mean())
        ok = np.isfinite(dv[:, 0])
        if not ok.any():
            continue
        d_net = common_rotation(r[ok], dv[ok])                     # change common to all plates (rad/Myr)
        frame.append(float(np.degrees(np.linalg.norm(d_net))))
        jump[ok, j] = np.linalg.norm(dv[ok] - np.cross(d_net, r[ok]), axis=1) * CM_YR_PER_RAD_MYR
    have = np.isfinite(jump)
    nodes = have.any(axis=1)
    if not nodes.any():
        return empty, []
    g, jump, have = g[nodes], jump[nodes], have[nodes]
    deficit = np.where(have, 1 - ramp(np.nan_to_num(jump), p["ok_cm_yr"], p["bad_cm_yr"]), 0.0)
    node_def = deficit.sum(axis=1) / have.sum(axis=1)            # mean over the stage boundaries
    node_max = np.nanmax(jump, axis=1)
    total = len(g)
    issues = []
    for (pid, name), idx in g.groupby(["pid", "plate"]).indices.items():
        d = float(node_def[idx].sum())
        if d <= 0:
            continue
        rms = np.sqrt(np.nanmean(jump[idx] ** 2, axis=0))        # plate RMS jump per stage boundary
        j = int(np.nanargmax(rms))
        v0, v1 = (x * CM_YR_PER_RAD_MYR for x in speeds[(pid, j)])
        lon, lat = _centroid(g.iloc[idx], node_def[idx])
        issues.append(_issue(
            snap, "kinematic_continuity", d / total, lon, lat, plate_a_id=pid, plate_a=name,
            feature="plate velocity jump", value=float(rms[j]), unit="cm/yr velocity change",
            extent=len(idx) / len(snap.grid) * 100, extent_unit="% of surface",
            detail=f"plate velocity changes at {subs[j]:g} Ma (mean speed {v0:.1f} to {v1:.1f} cm/yr)"))
    row = dict(score=1 - float(node_def.mean()), n=total,
               jump_p50=float(np.percentile(node_max, 50)), jump_p95=float(np.percentile(node_max, 95)),
               jump_max=float(node_max.max()), frame_jump_deg_myr=max(frame) if frame else np.nan,
               area_above_ok_pct=float(100 * (node_max > p["ok_cm_yr"]).mean()))
    return row, issues


# ---------------------------------------------------------------------- global budget
def global_budget(snap):
    """Numbers that describe the plate mosaic as a whole (diagnostic, never scored)."""
    g, b = snap.grid, snap.boundaries
    plates = g[np.isfinite(g["pid"])].groupby("pid").size().sort_values(ascending=False)
    share = plates / len(g)
    row = dict(n=len(plates), n_plates=len(snap.plates) if not snap.rigid_only else len(plates),
               plates_above_1pct=int((share > 0.01).sum()),
               largest_plate_pct=float(100 * share.iloc[0]) if len(share) else np.nan,
               continental_area_pct=float(100 * g["continental"].mean()))
    if not snap.rigid_only:
        L = b.groupby("ftype")["length_km"].sum()
        row.update(ridge_km=float(L.get("MidOceanRidge", 0.0)), trench_km=float(L.get("SubductionZone", 0.0)),
                   transform_km=float(L.get("Transform", 0.0)),
                   other_boundary_km=float(L.drop(["MidOceanRidge", "SubductionZone", "Transform"],
                                                  errors="ignore").sum()))
        conv = b[(b["ftype"] == "SubductionZone") & (b["conv_orth"] > 0)]
        div = b[(b["ftype"] == "MidOceanRidge") & (b["conv_orth"] < 0)]
        # crust consumed at trenches and produced at ridges (km2/yr)
        row.update(consumption_km2_yr=float((conv["conv_orth"] * conv["length_km"]).sum() * 1e-5),
                   production_km2_yr=float((-div["conv_orth"] * div["length_km"]).sum() * 1e-5))
    return row


KINEMATIC = {
    "topology": topology,
    "continental_overlap": continental_overlap,
    "crust_on_plate": crust_on_plate,
    "boundary_kinematics": boundary_kinematics,
    "kinematic_continuity": kinematic_continuity,
    "boundary_rates": boundary_rates,
    "plate_speed": plate_speed,
    "net_rotation": net_rotation,
    "trench_migration": trench_migration,
    "driving_forces": driving_forces,
}
