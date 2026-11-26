"""Speed of the large continental blocks through time in the models that are evaluated in a mantle reference frame.

Usage, from the plate_model_QC folder:
    python notes/paper/block_speeds.py [<run tag>] [<output folder>]
defaults: full_v0.9.8, results/reports/paper_maps_<tag>. Writes block_speeds_through_time.png (taken by
notes/paper/build_paper.py as figure key `speeds`) and block_speeds_through_time.csv (one row per block and stage).

A block is the largest continental polygon of a plate ID, of 1 million km2 or more. Its speed is the distance its
interior point travels in a stage of 5 Myr, in the frame the model is evaluated in. A block is read only at stages
within the ages of its own rotation rows and of the rows of the plate it is written against, so that no stage spans
the age at which its motion begins. Panel a: median over the blocks in bins of 20 Myr; panel b: share of
block-stages faster than 10 cm/yr.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import pygplates  # noqa: E402

from plateqc import figures  # noqa: E402
from plateqc.config import load_config  # noqa: E402
from plateqc.model import PlateModel  # noqa: E402

tag = sys.argv[1] if len(sys.argv) > 1 else "full_v0.9.8"
out = Path(sys.argv[2] if len(sys.argv) > 2 else f"results/reports/paper_maps_{tag}")
out.mkdir(parents=True, exist_ok=True)
MODELS = [("Muller2025", "Müller et al. (2025)", "#D55E00"), ("Zahirovic2022", "Zahirovic et al. (2022)", "#E69F00"),
          ("Corcho2026", "Rodriguez Corcho & Zahirovic (2026)", "#AA4499"), ("Tomopac2", "Tomopac2", "#44AA99"),
          ("Domeier2014", "Domeier & Torsvik (2014)", "#0072B2")]          # names and colours as in build_paper.py
MIN_AGE = {"Domeier2014": 250.0}
STEP, BIN, LEAST, FAST = 5.0, 20.0, 1.0, 10.0


def speeds(name):
    cfg = load_config(f"config/models/{name}.yaml")
    model = PlateModel(cfg)
    if model.frame != "mantle":
        sys.exit(f"{name} is not evaluated in a mantle frame")
    rot, anchor = model.rotation_model, model.anchor
    rows = {}
    for f in model.files["rotation_files"]:
        for ln in open(f, errors="replace"):
            w = ln.split()
            if len(w) >= 6 and w[0].isdigit():
                try:
                    rows.setdefault(int(w[0]), []).append((float(w[1]), int(w[5])))
                except ValueError:
                    pass
    blocks = {}
    for path in (model.files["continental_polygons"] or model.files["static_polygons"]):
        for f in pygplates.FeatureCollection(path):
            g = f.get_geometry()
            if g is None or not hasattr(g, "get_area"):
                continue
            a, pid = g.get_area() * 6371.0 ** 2 / 1e6, f.get_reconstruction_plate_id()
            if a >= LEAST and (pid not in blocks or a > blocks[pid][1]):
                blocks[pid] = (g.get_interior_centroid(), a)
    recs = []
    t_min, t_max = MIN_AGE.get(name, 0.0), float(cfg["model"]["max_age"])
    for pid, (x0, area) in sorted(blocks.items()):
        r = sorted(rows.get(pid, []))
        if not r:
            continue
        oldest = r[-1][0]
        for t0 in np.arange(t_min, t_max, STEP):
            t1 = t0 + STEP
            if t1 > min(oldest, t_max):
                break
            parents = {p for (a0, p), (a1, p1) in zip(r[:-1], r[1:]) if p == p1 and a0 <= (t0 + t1) / 2 <= a1}
            if any(p != 0 and rows.get(p) and t1 > max(q[0] for q in rows[p]) for p in parents):
                continue
            a, b = (rot.get_rotation(float(s), pid, anchor_plate_id=anchor) * x0 for s in (t0, t1))
            v = pygplates.GeometryOnSphere.distance(a, b) * 6371.0 / STEP / 10.0
            recs.append(dict(model=name, plate_id=pid, area_Mkm2=round(area, 2), t_young=t0, t_old=t1, speed_cm_yr=round(v, 2)))
    return pd.DataFrame(recs)


d = pd.concat([speeds(m) for m, _, _ in MODELS], ignore_index=True)
d.to_csv(out / "block_speeds_through_time.csv", index=False)
cfg_fig = {"figures": {"format": ["png"], "dpi": 300, "width_mm": 180, "min_font_pt": 8, "font_pt": 8}}
figures.style(cfg_fig)
plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8})
fig, ax = plt.subplots(2, 1, figsize=(180 / 25.4, 115 / 25.4), sharex=True)
d = d[d.speed_cm_yr <= 50.0]                         # single jumps of a block between two rows are not speeds
d["bin"] = np.floor(d.t_young / BIN) * BIN + BIN / 2
for name, label, col in MODELS:
    g = d[d.model == name].groupby("bin")
    ok = g.size() >= 20
    med = g.speed_cm_yr.median()[ok]
    share = (100 * g.speed_cm_yr.apply(lambda x: (x > FAST).mean()))[ok]
    ax[0].plot(med.index, med.values, color=col, lw=1.1, label=label)
    ax[1].plot(share.index, share.values, color=col, lw=1.1)
ax[0].set_ylabel("Median speed (cm/yr)")
ax[1].set_ylabel(f"Faster than {FAST:g} cm/yr (%)")
ax[1].set_xlabel("Age (Ma)")
ax[1].set_xlim(1800, 0)
ax[0].set_ylim(0, 16)
ax[1].set_ylim(0, 60)
for a, letter in zip(ax, "ab"):
    a.text(0.008, 0.94, f"({letter})", transform=a.transAxes, va="top")
ax[0].legend(loc="upper center", ncol=2, frameon=False)
fig.tight_layout(h_pad=0.6)
p, problems = figures._save(fig, out, "block_speeds_through_time", cfg_fig, print)
figures.write_checks(out)
for x in problems:
    print("CHECK:", x)
print("written", p, "and the csv;", d.model.nunique(), "models,", len(d), "block-stages")
