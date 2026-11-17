"""Loaders for the observational datasets.

Every loader returns a pandas DataFrame with one row per datum and the columns

    ds, id, label, lon, lat, age, age_min, age_max, pid, cls, region, x, y, z

(present-day position, age in Ma, plate ID in the model being tested). Pole
datasets add pole_lon, pole_lat, a95 and q; polygon datasets add area_km2 and
ring, the outline of the polygon; line datasets add line (number of the
feature) and conj (conjugate plate ID).
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pygplates

from . import geo
from .config import resolve_path


def _finish(df, name, dcfg, model):
    """Last step of every loader.

    Drops rows without position or age and adds the dataset name, the class,
    the plate ID in the model under test, the unit vector and the present-day
    region."""
    df = df[np.isfinite(df["lon"]) & np.isfinite(df["lat"]) & np.isfinite(df["age"])].copy()
    df["age"] = df["age"].clip(lower=0.0)
    df["age_min"] = df["age_min"].clip(lower=0.0)
    df["age_max"] = df["age_max"].clip(lower=0.0)
    df["ds"] = name
    if "cls" not in df:
        df["cls"] = dcfg.get("class", "")
    if dcfg.get("plate_ids", "partition") == "embedded" and "pid_embedded" in df:
        df["pid"] = df["pid_embedded"].astype(float)
    else:
        df["pid"], _ = model.partition(df["lon"].values, df["lat"].values, df["age"].values)
    xyz = geo.lonlat_to_xyz(df["lon"].values, df["lat"].values)
    df["x"], df["y"], df["z"] = xyz[:, 0], xyz[:, 1], xyz[:, 2]
    df["region"] = geo.region_name(df["lon"].values, df["lat"].values)
    return df.reset_index(drop=True)


def _load_gpml_points(path, dcfg):
    """Point features of a GPML or GPMLZ file.

    The age range comes from the FROMAGE and TOAGE attributes if present,
    otherwise from the valid time of the feature; `age: mid_of_range` collapses
    it to its middle. `keep_attributes` are copied and `filters` applied."""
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
    return _apply_filters(pd.DataFrame(rows), dcfg)


def _load_gpml_polygons(path, dcfg):
    """Polygon features of a GPML or GPMLZ file, one row per polygon.

    The position is a point inside the polygon, the age the FROMAGE attribute
    or else the begin of the valid time, and the label the first of
    `label_attributes` that is not empty. With `age: interval` the polygon
    carries the whole time span over which it is valid (begin to end) and its
    age is the middle of that span. `ring` keeps the outline as unit
    vectors (n, 3) so that distances to the polygon itself can be measured;
    `area_km2` is its area. `filters` can refer to `age` and `area_km2`."""
    rows = []
    label_attrs = dcfg.get("label_attributes", ["NAME", "DESCR"])
    r2 = geo.EARTH_RADIUS_KM ** 2
    for i, feat in enumerate(pygplates.FeatureCollection(str(path))):
        attrs = feat.get_shapefile_attributes() or {}
        begin, _ = feat.get_valid_time()
        age = attrs.get("FROMAGE", begin)
        if age is None or not np.isfinite(float(age)):
            continue
        label = next((str(attrs[a]).strip() for a in label_attrs if str(attrs.get(a) or "").strip()),
                     feat.get_name() or "")
        old = young = float(age)
        if dcfg.get("age") == "interval":
            end = feat.get_valid_time()[1]
            young = max(float(end), 0.0) if np.isfinite(end) else 0.0
        base = dict(label=label, age=0.5 * (old + young), age_min=young, age_max=old,
                    pid_embedded=feat.get_reconstruction_plate_id())
        for a in dcfg.get("keep_attributes", []):
            base[a] = attrs.get(a)
        for k, geom in enumerate(feat.get_geometries()):
            if not isinstance(geom, pygplates.PolygonOnSphere):
                continue
            lat, lon = geom.get_interior_centroid().to_lat_lon()
            rows.append(dict(base, id=f"{i}_{k}", lon=lon, lat=lat, area_km2=geom.get_area() * r2,
                             ring=np.array([p.to_xyz() for p in geom.get_exterior_ring_points()])))
    return _apply_filters(pd.DataFrame(rows), dcfg)


def _load_gpml_lines(path, dcfg):
    """Line features of a GPML or GPMLZ file as points every `spacing_deg` along each line.

    Written for isochrons: the age is the begin of the valid time, `pid_embedded`
    the plate the line lies on and `conj` the conjugate plate, on which the
    line of the same age formed at the same ridge. `feature_types` restricts
    the features that are read and `exclude_name_keywords` leaves out features
    whose name contains one of the keywords (isochrons constructed for
    subducted seafloor are named as synthetic); `line` numbers the features.
    `filters` can refer to `age` and `conj`.

    With `observed_floor` (`grid`: a present-day grid of seafloor age, already
    resolved to a path; `tolerance_myr`, `min_share`) every line gets the column
    `observed`: true where at least `min_share` of its points lie on ocean floor
    in the grid and the median difference between the age of that floor and the
    age of the line is within the tolerance. A line that fails lies where no
    floor of its age exists today: it was constructed for a plate or a basin
    that has been subducted, whatever it is named."""
    rows = []
    types = set(dcfg.get("feature_types", []))
    skip = [k.lower() for k in dcfg.get("exclude_name_keywords", [])]
    spacing = np.radians(float(dcfg.get("spacing_deg", 0.5)))
    floor = _floor_age_grid(dcfg["observed_floor"]["grid"]) if dcfg.get("observed_floor") else None
    for i, feat in enumerate(pygplates.FeatureCollection(str(path))):
        if types and feat.get_feature_type().get_name() not in types:
            continue
        begin, _ = feat.get_valid_time()
        name = (feat.get_name() or "").lower()
        if not np.isfinite(begin) or any(k in name for k in skip):
            continue
        base = dict(id=str(i), line=i, label=feat.get_name() or "", age=float(begin), age_min=float(begin),
                    age_max=float(begin), pid_embedded=feat.get_reconstruction_plate_id(),
                    conj=feat.get_conjugate_plate_id())
        for geom in feat.get_geometries():
            if not isinstance(geom, pygplates.PolylineOnSphere):
                continue
            for pt in geom.to_tessellated(spacing).get_points():
                lat, lon = pt.to_lat_lon()
                rows.append(dict(base, lon=lon, lat=lat))
    df = pd.DataFrame(rows)
    if floor is not None and len(df):
        spec = dcfg["observed_floor"]
        there = _sample_grid(floor, df["lon"].values, df["lat"].values)
        df["_floor"], df["_off"] = np.isfinite(there), np.abs(there - df["age"].values)
        per = df.groupby("line").agg(share=("_floor", "mean"), off=("_off", "median"))
        ok = (per["share"] >= float(spec.get("min_share", 0.5))) & (per["off"] <= float(spec.get("tolerance_myr", 10.0)))
        df["observed"] = df["line"].map(ok).astype(bool)
        df = df.drop(columns=["_floor", "_off"])
    return _apply_filters(df, dcfg)


def _floor_age_grid(path):
    """A present-day grid of seafloor age as (longitudes, latitudes, ages); no floor is NaN."""
    import xarray as xr
    with xr.open_dataset(str(path)) as ds:
        z = ds[[v for v in ds.data_vars][0]]
        lon_name = [d for d in z.dims if d.lower() in ("lon", "x", "longitude")][0]
        lat_name = [d for d in z.dims if d.lower() in ("lat", "y", "latitude")][0]
        z = z.transpose(lat_name, lon_name)
        return np.asarray(z[lon_name], float), np.asarray(z[lat_name], float), np.asarray(z.values, float)


def _sample_grid(grid, lon, lat):
    """The value of a regular global grid at the node nearest to each place."""
    glon, glat, z = grid
    i = np.clip(np.rint((np.asarray(lat) - glat[0]) / (glat[1] - glat[0])).astype(int), 0, len(glat) - 1)
    j = np.clip(np.rint(((np.asarray(lon) - glon[0]) % 360.0) / (glon[1] - glon[0])).astype(int), 0, len(glon) - 1)
    return z[i, j]


def _apply_filters(df, dcfg):
    """Keep the rows that pass every entry of `filters` (an attribute with `min`, `max` and/or `in`)."""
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


def _load_csv_points(path, dcfg):
    """Point data from a CSV file with a header row; `columns` maps our names to the file's.

    Required: lon, lat, age (Ma). Optional: age_min, age_max, id, label. Lines
    starting with `#` are comments.
    """
    raw = pd.read_csv(path, comment="#", skipinitialspace=True)
    raw.columns = [c.strip() for c in raw.columns]
    col = dict(dcfg.get("columns", {}))
    num = lambda k: pd.to_numeric(raw[col[k]], errors="coerce")
    age = num("age")
    df = pd.DataFrame(dict(
        id=raw[col["id"]].astype(str) if "id" in col else raw.index.astype(str),
        label=raw[col["label"]].astype(str) if "label" in col else "",
        lon=(num("lon") + 180.0) % 360.0 - 180.0, lat=num("lat"), age=age,
        age_min=num("age_min") if "age_min" in col else age,
        age_max=num("age_max") if "age_max" in col else age))
    for a in dcfg.get("keep_attributes", []):
        df[a] = raw[a]
    return _apply_filters(df, dcfg)


def _signed(value, hemi, positive, negative):
    """Coordinate given as a magnitude with a hemisphere letter (or already signed)."""
    v = pd.to_numeric(value, errors="coerce")
    h = hemi.astype(str).str.strip().str.upper()
    return np.where(h == positive, np.abs(v), np.where(h == negative, -np.abs(v), v))


def _load_boucot(path, dcfg):
    """Climate-sensitive lithologies of Boucot, Chen & Scotese (2013): one CSV table per map.

    `map_ages` gives the age interval of each map number; `classes` assigns
    lithology codes to climate classes. Codes without a class are left out.
    """
    cls_of = {str(code): name for name, codes in dcfg["classes"].items() for code in codes}
    ages = {int(k): (float(min(v)), float(max(v))) for k, v in dcfg["map_ages"].items()}
    parts = []
    for f in sorted(Path(path).glob("Map*.csv")):
        digits = "".join(ch for ch in f.name[3:6] if ch.isdigit())
        if not digits or int(digits) not in ages:
            continue
        lo, hi = ages[int(digits)]
        raw = pd.read_csv(f, encoding="latin-1", on_bad_lines="skip", dtype=str)
        raw.columns = [c.strip() for c in raw.columns]
        code = raw["LithologyCode"].astype(str).str.strip()
        text = lambda c: raw[c].fillna("").astype(str).str.strip() if c in raw else ""
        label = (text("Lithology") + " " + text("Formation") + " " + text("Country")).str.split().str.join(" ")
        df = pd.DataFrame(dict(
            id=f"map{int(digits):02d}_" + raw.index.astype(str), code=code,
            label=np.where(label != "", code + ": " + label, code),
            lon=_signed(raw["LONG"], raw["EW"], "E", "W"), lat=_signed(raw["LAT"], raw["NS"], "N", "S"),
            age=0.5 * (lo + hi), age_min=lo, age_max=hi, cls=code.map(cls_of)))
        parts.append(df[df["cls"].notna() & (df["lat"].abs() <= 90) & (df["lon"].abs() <= 360)])
    df = pd.concat(parts, ignore_index=True)
    df["lon"] = (df["lon"] + 180.0) % 360.0 - 180.0
    return df


def _load_gpmdb(path, dcfg):
    """Export of the Global Paleomagnetic Database.

    Site, pole, A95, quality sum (QSUM) and age range of every result that has
    a pole, an A95 and a quality. Magnetic ages are preferred over rock ages."""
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
    """Virtual geomagnetic poles stored as GPML features (pole, average sample site, A95, average age)."""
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


_LOADERS = {"gpml_points": _load_gpml_points, "gpml_polygons": _load_gpml_polygons,
            "gpml_lines": _load_gpml_lines,
            "gpmdb_csv": _load_gpmdb, "vgp_gpml": _load_vgp, "csv_points": _load_csv_points,
            "boucot_csv": _load_boucot}


def dataset_path(cfg, name):
    """Absolute path of a dataset named in the configuration."""
    return resolve_path(cfg, cfg["datasets"][name]["path"])


def load_dataset(cfg, name, model):
    """Load one dataset and assign its plate IDs with the model under test."""
    dcfg = cfg["datasets"][name]
    path = dataset_path(cfg, name)
    if not Path(path).exists():
        raise FileNotFoundError(f"dataset '{name}': {path} does not exist")
    if dcfg.get("observed_floor"):                           # the grid is named like a dataset path
        dcfg = dict(dcfg, observed_floor=dict(dcfg["observed_floor"], grid=resolve_path(cfg, dcfg["observed_floor"]["grid"])))
        if not Path(dcfg["observed_floor"]["grid"]).exists():
            raise FileNotFoundError(f"dataset '{name}': {dcfg['observed_floor']['grid']} does not exist")
    df = _LOADERS[dcfg["kind"]](path, dcfg)
    df = _finish(df, name, dcfg, model)
    df.attrs["kind"] = dcfg["kind"]
    return df


def needed_datasets(cfg, model=None):
    """Names of all datasets used by the enabled criteria and diagnostics that apply to the model."""
    from .scoring import applicable
    names = []
    for group in ("criteria", "diagnostics"):
        for c in cfg.get(group, {}).values():
            if c.get("enabled", True) and (model is None or applicable(c, model)):
                names += c.get("datasets", [])
    return sorted(set(names))


def auxiliary_inputs(cfg, model=None):
    """Inputs other than the datasets that the enabled criteria and diagnostics need.

    Returns a list of (what, path): the table that attributes volcanic provinces
    to hot spots and the folder of the tomography slices."""
    from .scoring import applicable
    out = []
    c = cfg.get("criteria", {}).get("hotspot_tracks", {})
    if c.get("enabled", False) and (model is None or applicable(c, model)):
        out.append(("hot-spot table", resolve_path(cfg, c["associations"])))
    d = cfg.get("diagnostics", {}).get("slab_tomography", {})
    if d.get("enabled", False) and (model is None or applicable(d, model)):
        out.append(("tomography", resolve_path(cfg, d["path"])))
    return out


def load_all(cfg, model, log=print):
    """Load every dataset needed by the criteria and diagnostics that apply to the model; returns
    {name: table}."""
    out = {}
    for name in needed_datasets(cfg, model):
        if name not in cfg["datasets"]:
            raise KeyError(f"dataset '{name}' is used by a criterion but not defined under 'datasets'")
        df = load_dataset(cfg, name, model)
        n_nopid = int(df["pid"].isna().sum())
        log(f"  dataset {name}: {len(df)} data, {n_nopid} outside the static polygons, "
            f"ages {df['age'].min():.0f}-{df['age'].max():.0f} Ma")
        out[name] = df
    return out
