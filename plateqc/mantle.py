"""Subduction zones of the model against seismic tomography.

Slabs sink nearly vertically through the lower mantle, so the fast seismic
anomalies at depth z mark where subduction took place about z / v ago, v
being the sinking rate. In a frame that is fixed to the mantle the trenches
of that time lie above those anomalies; in a frame that is displaced, they do
not. The test samples the tomography model beneath the trenches of the model
at the matching depths and compares the result with what the same trenches
find after the model has been turned about the spin axis by every multiple of
`shift_step_deg`. The turned copies have the same trench lengths, latitudes
and shapes as the model, so they show what a frame with the wrong longitude
would score, and the tomography model sets its own yardstick.

The result is a diagnostic, not a criterion: it is one number for the whole
model, the sinking rate is known only within bounds, and tomography reaches
back about 250 Myr.

`slab_step` runs inside the time loop, `summarise` after it.
"""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.interpolate import RegularGridInterpolator

from . import geo
from .config import resolve_path

KM_MYR_PER_CM_YR = 10.0
_SLICES = {}


def load_slices(cfg, d):
    """Depth slices of the tomography model, cached per process.

    Returns a list of (depth_km, interpolator), shallowest first. Every slice
    is divided by its area-weighted RMS, so that the interpolator returns the
    velocity anomaly in units of the typical anomaly at that depth and all
    depths carry the same weight. Slices shallower than `min_depth_km` are left
    out: the upper mantle holds lithosphere and slabs that are still attached.
    The depth is read from the `depth` coordinate of a file, or else from the
    number before `km` in its name."""
    import xarray as xr
    folder = Path(resolve_path(cfg, d["path"]))
    key = (str(folder), d.get("pattern"), d.get("variable"), float(d.get("min_depth_km", 0.0)))
    if key in _SLICES:
        return _SLICES[key]
    out = []
    for f in sorted(folder.glob(d.get("pattern", "*.nc"))):
        with xr.open_dataset(f) as ds:
            var = ds[d["variable"]] if d.get("variable") else ds[list(ds.data_vars)[0]]
            lat_name = next(c for c in var.dims if "lat" in c.lower())
            lon_name = next(c for c in var.dims if "lon" in c.lower())
            var = var.transpose(lat_name, lon_name).sortby(lat_name).sortby(lon_name)
            v = np.asarray(var.values, dtype=float)
            lat, lon = np.asarray(var[lat_name].values, float), np.asarray(var[lon_name].values, float)
            if "depth" in ds.coords and np.ndim(ds["depth"].values) == 0:
                depth = float(ds["depth"].values)
            else:
                m = re.search(r"(\d+(?:\.\d+)?)\s*km", f.name)
                if m is None:
                    raise ValueError(f"{f}: no depth coordinate and no depth in the file name")
                depth = float(m.group(1))
        if depth < float(d.get("min_depth_km", 0.0)):
            continue
        w = np.cos(np.radians(lat))[:, None] * np.isfinite(v)
        v = np.nan_to_num(v)
        v = v / np.sqrt((w * v ** 2).sum() / w.sum())
        if lon[-1] - lon[0] < 360.0 - 1e-6:                  # close the grid in longitude
            lon, v = np.r_[lon, lon[0] + 360.0], np.column_stack([v, v[:, 0]])
        out.append((depth, RegularGridInterpolator((lat, lon), v, bounds_error=False, fill_value=None),
                    float(lon[0])))
    if not out:
        raise FileNotFoundError(f"no tomography slices matching {d.get('pattern', '*.nc')} in {folder}")
    out.sort(key=lambda s: s[0])
    _SLICES[key] = out
    return out


def depth_window(depth_km, d):
    """Ages (old, young) in Ma at which slabs now at `depth_km` were at the surface, for the range of
    sinking rates of the diagnostic."""
    slow, fast = sorted(float(x) for x in d["sinking_cm_yr"])
    return depth_km / (KM_MYR_PER_CM_YR * slow), depth_km / (KM_MYR_PER_CM_YR * fast)


def shifts(d):
    """Longitude shifts in degrees, the first of them zero (the model as it is)."""
    return np.arange(0.0, 360.0 - 1e-9, float(d["shift_step_deg"]))


def slab_step(snap, d, cfg):
    """Tomography beneath the trenches of one reconstruction time.

    For every depth slice whose age window contains this time, returns
    (depth_km, trench length in km, sum over the trench points of length x
    anomaly for every longitude shift). The points are moved `offset_km` towards
    the overriding plate, where a dipping slab reaches the lower mantle; points
    without a polarity stay on the trench."""
    tr = snap.trenches
    if not len(tr):
        return []
    sh = shifts(d)
    p = tr[["x", "y", "z"]].values
    n = tr[["nx", "ny", "nz"]].values * tr["over_sign"].values[:, None]
    a = float(d.get("offset_km", 0.0)) / geo.EARTH_RADIUS_KM
    lon, lat = geo.xyz_to_lonlat(p * np.cos(a) + n * np.sin(a))
    length = tr["length_km"].values
    out = []
    for depth, sample, lon0 in load_slices(cfg, d):
        old, young = depth_window(depth, d)
        if not (young - 1e-9 <= snap.t <= old + 1e-9):
            continue
        lons = (lon[None, :] + sh[:, None] - lon0) % 360.0 + lon0
        val = sample(np.column_stack([np.tile(lat, len(sh)), lons.ravel()])).reshape(len(sh), -1)
        out.append((depth, float(length.sum()), (val * length[None, :]).sum(axis=1)))
    return out


def _stats(values, sh):
    """Value of the model, and how it stands among the shifted copies."""
    v0, rest = float(values[0]), values[1:]
    sd = float(rest.std())
    best = float(sh[int(values.argmax())])
    return dict(anomaly=v0, shifted_mean=float(rest.mean()), shifted_sd=sd,
                z=(v0 - float(rest.mean())) / sd if sd > 0 else np.nan,
                n_better=int((rest > v0).sum()), n_shifts=int(len(rest)),
                best_shift_deg=best - 360.0 if best > 180.0 else best)


def summarise(steps, d):
    """Combine the per-time results into the two tables of the diagnostic.

    `steps` is a list of (time, output of `slab_step`). Returns (summary,
    curves). `curves` has one row per slice and longitude shift with the mean
    anomaly beneath the trenches, weighted by trench length and averaged over
    the age window of the slice; the slice `all` is the mean over the depth
    slices, each with the same weight. `summary` has one row per slice: the
    anomaly of the model as it is, mean and standard deviation over the shifted
    copies, z = (anomaly - mean) / standard deviation, the number of shifts
    that fit better and the best-fitting shift (east positive)."""
    sh = shifts(d)
    acc = {}
    for t, rows in steps:
        for depth, length, sums in rows:
            a = acc.setdefault(depth, dict(length=0.0, sums=np.zeros(len(sh)), times=[]))
            a["length"] += length
            a["sums"] += sums
            a["times"].append(t)
    acc = {k: v for k, v in acc.items() if v["length"] > 0}
    if not acc:
        return pd.DataFrame(), pd.DataFrame()
    summary, curves, means = [], [], []
    for depth in sorted(acc):
        a = acc[depth]
        mean = a["sums"] / a["length"]
        means.append(mean)
        summary.append(dict(slice=f"{depth:g} km", depth_km=depth, age_old=max(a["times"]),
                            age_young=min(a["times"]), n_times=len(a["times"]),
                            trench_length_km=a["length"] / len(a["times"]), **_stats(mean, sh)))
        curves.append(pd.DataFrame({"slice": f"{depth:g} km", "depth_km": depth, "shift_deg": sh,
                                    "anomaly": mean}))
    mean = np.mean(means, axis=0)
    times = [t for a in acc.values() for t in a["times"]]
    summary.append(dict(slice="all", depth_km=np.nan, age_old=max(times), age_young=min(times),
                        n_times=len(set(times)),
                        trench_length_km=float(np.mean([s["trench_length_km"] for s in summary])),
                        **_stats(mean, sh)))
    curves.append(pd.DataFrame({"slice": "all", "depth_km": np.nan, "shift_deg": sh, "anomaly": mean}))
    curves = pd.concat(curves, ignore_index=True)
    curves["shift_deg"] = np.where(curves["shift_deg"] > 180.0, curves["shift_deg"] - 360.0, curves["shift_deg"])
    return pd.DataFrame(summary), curves.sort_values(["depth_km", "shift_deg"], na_position="last").reset_index(drop=True)
