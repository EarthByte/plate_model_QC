"""Diagnostics built on the per-pole table of the paleolatitude criterion.

Two questions are answered that a pole-by-pole misfit cannot answer.

* Is a misfit shared by all plates or does it belong to one plate? The poles of
  a time window, rotated with their plates into the paleomagnetic frame of the
  model, should scatter about the spin axis. Their mean, the global mean pole,
  measures an offset common to all plates (reference frame, true polar wander,
  a non-dipole field); the mean pole of a single plate relative to it measures
  what is specific to that plate.
* Which hemisphere does the model choose for a plate? Paleomagnetic data of
  unknown polarity constrain only the absolute paleolatitude. The signed
  latitude of a reference point of each plate is tabulated through time, and
  every change of hemisphere between successive data windows is listed with
  the latitudinal travel it implies.

Neither enters the quality factor.
"""
from __future__ import annotations

import math

import numpy as np
import pandas as pd

from . import geo

KM_PER_DEG = math.pi * geo.EARTH_RADIUS_KM / 180.0


def axis_of(u):
    """Principal axis of polarity-free unit vectors `u` (n, 3), pointing north."""
    w, v = np.linalg.eigh(u.T @ u)
    a = v[:, -1]
    return a if a[2] >= 0 else -a


def fisher_mean(u):
    """Mean direction, resultant length and A95 (deg) of unit vectors `u` (n, 3)."""
    n = len(u)
    s = u.sum(axis=0)
    R = float(np.linalg.norm(s))
    mean = s / R if R > 0 else np.array([0.0, 0.0, 1.0])
    if n < 2 or R >= n:
        return mean, R, (0.0 if n >= 2 else np.nan)
    cos_a = 1.0 - (n - R) / R * (20.0 ** (1.0 / (n - 1)) - 1.0)
    return mean, R, float(np.degrees(np.arccos(np.clip(cos_a, -1.0, 1.0))))


def polar_mean(u, axis=None):
    """Mean pole of polarity-free poles: fold onto the hemisphere of their axis, then Fisher.

    Returns (mean, a95_deg). With `axis` given the poles are folded about it
    instead of about their own principal axis.
    """
    a = axis_of(u) if axis is None else axis
    f = u * np.where(u @ a >= 0, 1.0, -1.0)[:, None]
    mean, _, a95 = fisher_mean(f)
    if axis is None and mean[2] < 0:
        mean = -mean
    return mean, a95


def _angle(a, b):
    """Angle in degrees between unit vectors (row-wise)."""
    return np.degrees(np.arccos(np.clip(np.sum(a * b, axis=-1), -1.0, 1.0)))


def _clusters(tab):
    """One pole per plate, site cell and time step: the units the criterion counts."""
    cols = ["rpx", "rpy", "rpz", "rsx", "rsy", "rsz"]
    g = tab.groupby(["t_near", "pid", "cell"])
    cl = g[cols].mean()
    for a in ("rp", "rs"):
        v = cl[[a + "x", a + "y", a + "z"]].values
        n = np.linalg.norm(v, axis=1)
        cl[[a + "x", a + "y", a + "z"]] = v / np.where(n > 0, n, 1.0)[:, None]
    cl["age"] = g["age"].mean()
    cl["lat_obs"] = g["lat_obs"].median()
    cl["lat_pred"] = g["lat_pred"].median()
    cl["misfit"] = g["misfit"].median()
    cl["a95"] = g["a95"].median()
    return cl.reset_index()


def frame_and_plates(model, tab, p, times):
    """Global mean pole per window, and each plate's mean pole relative to it.

    Returns (frame, plates): one row per window, and one row per plate and
    window with at least `min_plate_poles` poles. The plate rows state the
    plate's own share of the misfit in paleolatitude, which a rotation of the
    block about a local vertical axis does not change; the offset of the plate
    mean pole from the global mean pole is given as well and does include such
    rotations.
    """
    need = {"rpx", "rsx", "cell", "t_near"}
    if tab is None or not len(tab) or not need.issubset(tab.columns):
        return pd.DataFrame(), pd.DataFrame()
    cl = _clusters(tab)
    W, step = float(p["window_myr"]), float(p["step_myr"])
    centres = np.arange(float(np.min(times)), float(np.max(times)) + 1e-9, step)
    north = np.array([0.0, 0.0, 1.0])
    frame, plates = [], []
    for c in centres:
        w = cl[np.abs(cl["age"] - c) <= W / 2]
        if len(w) < int(p["min_poles"]) or w["pid"].nunique() < int(p["min_plates"]):
            continue
        u = w[["rpx", "rpy", "rpz"]].values
        gmp, a95 = polar_mean(u)
        offset = float(_angle(gmp, north))
        site = w[["rsx", "rsy", "rsz"]].values
        lam = 90.0 - _angle(site, gmp[None, :])
        obs = w["lat_obs"].values
        after = np.minimum(np.abs(lam - obs), np.abs(lam + obs))
        lon, lat = geo.xyz_to_lonlat(gmp)
        frame.append(dict(
            time=c, n_poles=len(w), n_plates=int(w["pid"].nunique()),
            gmp_lon=float(lon[0]), gmp_lat=float(lat[0]), a95=a95, offset_deg=offset,
            significant=bool(offset > a95),
            misfit_median_deg=float(np.median(w["misfit"])),
            misfit_median_frame_corrected_deg=float(np.median(after))))
        w = w.assign(_lam=lam, _after=after)
        for pid, g in w.groupby("pid"):
            if len(g) < int(p["min_plate_poles"]):
                continue
            pm, pa = polar_mean(g[["rpx", "rpy", "rpz"]].values, axis=gmp)
            # the plate's own share, in paleolatitude: positive where the model has the
            # plate at a higher latitude than its poles do once the common offset is removed
            resid = float(np.median(np.abs(g["_lam"]) - np.abs(g["lat_obs"])))
            pole_a95 = float(np.nanmedian(g["a95"])) if g["a95"].notna().any() else 0.0
            plates.append(dict(
                time=c, pid=pid, plate=model.plate_name(pid), n_poles=len(g),
                dlat_deg=float(np.median(np.abs(g["lat_pred"]) - np.abs(g["lat_obs"]))),
                dlat_frame_corrected_deg=resid,
                misfit_median_deg=float(np.median(g["misfit"])),
                misfit_median_frame_corrected_deg=float(np.median(g["_after"])),
                pole_a95_median_deg=pole_a95,
                mean_pole_offset_from_gmp_deg=float(_angle(pm, gmp)), mean_pole_a95_deg=pa,
                significant=bool(len(g) >= 3 and abs(resid) > pole_a95 + a95)))
    return pd.DataFrame(frame), pd.DataFrame(plates)


def hemisphere_tracks(model, tab, p, times):
    """Signed model latitude of a reference point of each plate in every data window.

    The reference point is the mean of the plate's sampling sites. A pole gives
    the absolute paleolatitude of any point of its rigid plate, so the poles of
    a window give the observed |latitude| of the reference point. `switch`
    marks a window in which the model has the reference point in the other
    hemisphere than in the previous data window of the same plate, both clear
    of the equator; `extra_travel_deg` is the latitudinal travel that keeping
    the hemisphere would have saved, and `crossing_rate_cm_yr` the latitudinal
    speed that the crossing requires according to the data.
    """
    if tab is None or not len(tab) or not model.has_paleomag_frame:
        return pd.DataFrame()
    W, step = float(p["window_myr"]), float(p["step_myr"])
    centres = np.arange(float(np.min(times)), float(np.max(times)) + 1e-9, step)
    rows = []
    for pid, g in tab.groupby("pid"):
        ref = g[["x", "y", "z"]].values.mean(axis=0)
        n = np.linalg.norm(ref)
        if n < 1e-6:
            continue
        ref /= n
        pole = geo.lonlat_to_xyz(g["pole_lon"].values, g["pole_lat"].values)
        lat_obs_ref = np.abs(90.0 - _angle(pole, ref[None, :]))
        age = g["age"].values
        prev = None
        for c in centres:
            m = np.abs(age - c) <= W / 2
            if m.sum() < int(p["min_plate_poles"]):
                continue
            R = model.pm_rotation(c, int(pid))
            if R is None:
                continue
            lat_mod = float(np.degrees(np.arcsin(np.clip((R @ ref)[2], -1, 1))))
            row = dict(time=c, pid=pid, plate=model.plate_name(pid), n_poles=int(m.sum()),
                       model_lat_deg=lat_mod, observed_abs_lat_deg=float(np.median(lat_obs_ref[m])),
                       switch=False, since_ma=np.nan, extra_travel_deg=np.nan,
                       crossing_rate_cm_yr=np.nan)
            if prev is not None:
                lo = min(abs(lat_mod), abs(prev["model_lat_deg"]))
                if lat_mod * prev["model_lat_deg"] < 0 and lo >= float(p["min_abs_lat_deg"]):
                    a, b = row["observed_abs_lat_deg"], prev["observed_abs_lat_deg"]
                    dt = c - prev["time"]
                    row.update(switch=True, since_ma=prev["time"], extra_travel_deg=2.0 * min(a, b),
                               crossing_rate_cm_yr=(a + b) * KM_PER_DEG / dt * 0.1)
            rows.append(row)
            prev = row
    return pd.DataFrame(rows)
