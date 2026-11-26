"""How far the models disagree on the paleolatitude of the continents, in degrees, and how much of that is the choice of
reference frame.

    python notes/paper/paleolatitude_spread.py [<model> ...]      (from the plate_model_QC folder)

A set of points spread evenly over the present-day continents (those of Cao et al., 2024) is assigned to plates by the
static polygons of each model and reconstructed every 10 Myr from 0 to 540 Ma (or to the oldest age of the model), in
two frames where a model has two: the paleomagnetic frame (the frame plateqc scores paleolatitude in) and the frame the
model is distributed in (anchor plate of the rotation file; a mantle frame for Muller2025, Zahirovic2022, Corcho2026,
Tomopac2 and TorsvikCocks2017, and for 0-95 Ma in the two PALEOMAP models). Every reconstruction is compared point by
point with the paleomagnetic frame of Cao et al. (2024). Writes results/reports/paleolatitude_spread/
paleolatitude_spread.csv (one row per model, frame and age: number of points, median, 90th percentile and largest
absolute difference of paleolatitude) and summary.csv (the same by interval); with model names given, only those
models are computed and their rows replace earlier ones.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from plateqc import config, geo
from plateqc.model import PlateModel

REF = "Cao2024"
MODELS = ["Cao2024", "Muller2025", "Zahirovic2022", "Corcho2026", "Tomopac2", "Li2023",
          "ScoteseWright2018", "Scotese2016", "TorsvikCocks2017", "Wu2024"]
AGES = np.arange(0, 541, 10)
INTERVALS = [("Cenozoic", 0, 66), ("Mesozoic", 66, 252), ("Late Paleozoic", 252, 410), ("Early Paleozoic", 410, 541)]
out = Path("results/reports/paleolatitude_spread")


def fibonacci(n):
    """n points spread evenly over the sphere: lon, lat in degrees."""
    k = np.arange(n) + 0.5
    lat = np.degrees(np.arcsin(1 - 2 * k / n))
    lon = (np.degrees(np.pi * (1 + 5 ** 0.5) * k) + 180) % 360 - 180
    return lon, lat


def load(name):
    return PlateModel(config.load_config(f"config/models/{name}.yaml"))


def latitudes(m, xyz, frame):
    """Paleolatitude (degrees) of present-day unit vectors at every age of AGES; NaN where not reconstructable."""
    pid, _ = m.partition(*_lonlat(xyz))
    res = np.full((len(AGES), len(xyz)), np.nan)
    for i, t in enumerate(AGES):
        for p in np.unique(pid[np.isfinite(pid)]):
            R = m.pm_rotation(float(t), int(p)) if frame == "paleomag" else m.rotation(float(t), int(p))
            if R is None:
                continue
            sel = pid == p
            v = xyz[sel] @ R.T
            res[i, sel] = np.degrees(np.arcsin(np.clip(v[:, 2], -1, 1)))
    return res


def _lonlat(xyz):
    return np.degrees(np.arctan2(xyz[:, 1], xyz[:, 0])), np.degrees(np.arcsin(np.clip(xyz[:, 2], -1, 1)))


# --ref=<model>:<frame> compares with another reference (e.g. --ref=Zahirovic2022:mantle); its results go to a file
# named after it, and the points stay those of the present-day continents of Cao et al. (2024)
opt = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
args = [a for a in sys.argv[1:] if not a.startswith("--")]
ref_name, ref_frame = opt.get("ref", f"{REF}:paleomag").split(":")
ref_frame = "as distributed" if ref_frame == "mantle" else ref_frame
base = load(REF)
lon, lat = fibonacci(20000)
xyz = geo.lonlat_to_xyz(lon, lat)
xyz = xyz[base.in_continent(xyz, 0.0)]                      # the present-day continents of Cao et al. (2024)
print(f"{len(xyz)} points on the present-day continents")
ref = base if ref_name == REF else load(ref_name)
ref_lat = latitudes(ref, xyz, ref_frame)
suffix = "" if "ref" not in opt else f"_vs_{ref_name}_{ref_frame.replace(' ', '_')}"

todo = args or MODELS
rows = []
for name in todo:
    m = base if name == REF else (ref if name == ref_name else load(name))
    oldest = float(config.load_config(f"config/models/{name}.yaml")["model"].get("max_age", 540))
    frames = ["paleomag"]
    if m.frame == "mantle" or m.frame_intervals:
        frames.append("as distributed")
    for frame in frames:
        L = latitudes(m, xyz, frame)
        for i, t in enumerate(AGES):
            if t > oldest:
                continue
            d = np.abs(L[i] - ref_lat[i])
            d = d[np.isfinite(d)]
            if len(d) < 50:
                continue
            rows.append(dict(model=name, frame=frame, age=int(t), points=len(d), median=np.median(d),
                             p90=np.percentile(d, 90), max=d.max()))
        print(name, frame, "done", flush=True)

out.mkdir(parents=True, exist_ok=True)
f = out / f"paleolatitude_spread{suffix}.csv"
new = pd.DataFrame(rows)
if f.exists() and args:
    old = pd.read_csv(f)
    new = pd.concat([old[~old.model.isin(todo)], new], ignore_index=True)
new = new.sort_values(["model", "frame", "age"])
new.round(3).to_csv(f, index=False)
summ = []
for (mname, frame), g in new.groupby(["model", "frame"]):
    for iv, a, b in INTERVALS:
        x = g[(g.age >= a) & (g.age < b)]
        if len(x):
            summ.append(dict(model=mname, frame=frame, interval=iv, ages=len(x), median=x["median"].median(),
                             p90=x["p90"].median(), max=x["max"].max()))
pd.DataFrame(summ).round(1).to_csv(out / f"summary{suffix}.csv", index=False)
print(pd.DataFrame(summ).round(1).to_string(index=False))
