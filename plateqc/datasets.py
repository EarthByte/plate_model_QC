"""Loaders for the observational datasets.

Every loader returns a pandas DataFrame with one row per datum and the columns

    ds, id, label, lon, lat, age, age_min, age_max, pid, cls, region, x, y, z

(present-day position, age in Ma, plate ID in the model being tested). Pole
datasets add pole_lon, pole_lat, a95 and q.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pygplates

from . import geo
from .config import resolve_path


def _finish(df, name, dcfg, model):
    df = df[np.isfinite(df["lon"]) & np.isfinite(df["lat"]) & np.isfinite(df["age"])].copy()
    df["age"] = df["age"].clip(lower=0.0)
    df["age_min"] = df["age_min"].clip(lower=0.0)
    df["age_max"] = df["age_max"].clip(lower=0.0)
    df["ds"] = name
    df["cls"] = dcfg.get("class", "")
    if dcfg.get("plate_ids", "partition") == "embedded" and "pid_embedded" in df:
        df["pid"] = df["pid_embedded"].astype(float)
    else:
        df["pid"], _ = model.partition(df["lon"].values, df["lat"].values)
    xyz = geo.lonlat_to_xyz(df["lon"].values, df["lat"].values)
    df["x"], df["y"], df["z"] = xyz[:, 0], xyz[:, 1], xyz[:, 2]
    df["region"] = geo.region_name(df["lon"].values, df["lat"].values)
    return df.reset_index(drop=True)


def _load_gpml_points(path, dcfg):
    rows = []
    label_attrs = dcfg.get("label_attributes", ["prov_name", "rock_type", "ref_id"])
    keep_attrs = dcfg.get("keep_attributes", [])
    for i, feat in enumerate(pygplates.FeatureCollection(str(path))):
        attrs = feat.get_shapefile_attributes() or {}
        begin, end = feat.get_valid_time()
        lo, hi = attrs.get("TOAGE"), attrs.get("FROMAGE")
        if lo is not None and hi is not None:
            lo, hi = float(min(lo, hi)), float(max(lo, hi))
        else:
            hi = float(begin)
            lo = float(end) if np.isfinite(end) else hi
        if not np.isfinite(hi):
            continue
        age = 0.5 * (lo + hi)
        if dcfg.get("age", "range") == "mid_of_range":
            lo = hi = age              # the stored range is a display window, not an uncertainty
        label = "; ".join(str(attrs[a]) for a in label_attrs if attrs.get(a) not in (None, ""))
        base = dict(id=str(attrs.get("sample_id", feat.get_name() or i)), label=label or (feat.get_name() or ""),
                    age=age, age_min=lo, age_max=hi,
                    pid_embedded=feat.get_reconstruction_plate_id())
        for a in keep_attrs:
            base[a] = attrs.get(a)
        for geom in feat.get_geometries():
            for pt in geom.get_points():
                lat, lon = pt.to_lat_lon()
                rows.append(dict(base, lon=lon, lat=lat))
    df = pd.DataFrame(rows)
    for flt in dcfg.get("filters", []):
        col = df[flt["attribute"]]
        m = pd.Series(True, index=df.index)
        if "min" in flt:
            m &= pd.to_numeric(col, errors="coerce") >= flt["min"]
        if "max" in flt:
            m &= pd.to_numeric(col, errors="coerce") <= flt["max"]
        if "in" in flt:
            m &= col.isin(flt["in"])
        df = df[m]
    return df


def _load_gpmdb(path, dcfg):
    raw = pd.read_csv(path, low_memory=False)
    raw.columns = [c.strip() for c in raw.columns]
    num = lambda c: pd.to_numeric(raw[c], errors="coerce")
    lo = num("LoMagAge").fillna(num("LowAge"))
    hi = num("HiMagAge").fillna(num("HighAge"))
    df = pd.DataFrame(dict(
        id=raw["ResultNo"].astype(str), label=raw["RockName"].astype(str),
        lon=num("SLon"), lat=num("SLat"), pole_lon=num("PLon"), pole_lat=num("PLat"),
        a95=num("A95"), q=num("QSUM"), rocktype=raw["RockType"].astype(str),
        age=0.5 * (lo + hi), age_min=np.minimum(lo, hi), age_max=np.maximum(lo, hi)))
    df["lon"] = (df["lon"] + 180.0) % 360.0 - 180.0
    return df.dropna(subset=["pole_lon", "pole_lat", "a95", "q"])


def _load_vgp(path, dcfg):
    rows = []
    P = pygplates.PropertyName
    for i, feat in enumerate(pygplates.FeatureCollection(str(path))):
        pole = feat.get_geometry(P.gpml_pole_position)
        if pole is None:
            continue
        plat, plon = pole.to_lat_lon()
        site = feat.get_geometry(P.gpml_average_sample_site_position)
        slat, slon = site.to_lat_lon() if site is not None else (np.nan, np.nan)
        has_site = site is not None and (abs(slat - plat) > 1e-6 or abs(slon - plon) > 1e-6)
        begin, end = feat.get_valid_time()
        age = feat.get_double(P.gpml_average_age)
        if age is None:
            age = 0.5 * (begin + (end if np.isfinite(end) else begin))
        a95 = feat.get_double(P.gpml_pole_a95)
        rows.append(dict(
            id=str(i), label=feat.get_name() or "", lon=slon if has_site else plon,
            lat=slat if has_site else plat, has_site=has_site, pole_lon=plon, pole_lat=plat,
            a95=np.nan if a95 is None else float(a95), q=np.nan, rocktype="",
            age=float(age), age_min=float(min(age, end)) if np.isfinite(end) else float(age),
            age_max=float(max(age, begin)) if np.isfinite(begin) else float(age),
            pid_embedded=feat.get_reconstruction_plate_id()))
    return pd.DataFrame(rows)


_LOADERS = {"gpml_points": _load_gpml_points, "gpmdb_csv": _load_gpmdb, "vgp_gpml": _load_vgp}


def dataset_path(cfg, name):
    return resolve_path(cfg, cfg["datasets"][name]["path"])


def load_dataset(cfg, name, model):
    dcfg = cfg["datasets"][name]
    path = dataset_path(cfg, name)
    if not Path(path).exists():
        raise FileNotFoundError(f"dataset '{name}': {path} does not exist")
    df = _LOADERS[dcfg["kind"]](path, dcfg)
    df = _finish(df, name, dcfg, model)
    df.attrs["kind"] = dcfg["kind"]
    return df


def needed_datasets(cfg):
    """Names of all datasets used by enabled criteria and diagnostics."""
    names = []
    for group in ("criteria", "diagnostics"):
        for c in cfg.get(group, {}).values():
            if c.get("enabled", True):
                names += c.get("datasets", [])
    return sorted(set(names))


def load_all(cfg, model, log=print):
    out = {}
    for name in needed_datasets(cfg):
        if name not in cfg["datasets"]:
            raise KeyError(f"dataset '{name}' is used by a criterion but not defined under 'datasets'")
        df = load_dataset(cfg, name, model)
        n_nopid = int(df["pid"].isna().sum())
        log(f"  dataset {name}: {len(df)} data, {n_nopid} outside the static polygons, "
            f"ages {df['age'].min():.0f}-{df['age'].max():.0f} Ma")
        out[name] = df
    return out
