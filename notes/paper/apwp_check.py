"""The reference frame of each model against the global apparent polar wander path of Vaes et al. (2023).

    python notes/paper/apwp_check.py                (from the plate_model_QC folder)

Vaes et al. (2023) computed a global apparent polar wander path for 320-0 Ma from site-level paleomagnetic data, in the
coordinates of South Africa (plate 701). A model predicts the pole of South Africa at age t as the spin axis carried
back to the present day with the rotation of plate 701 (South Africa) in that model; a model without plate 701 would use
the plate under 25 E, 28 S in its static polygons. (Plate IDs of static polygons cannot be trusted for this: in Wu et
al. (2024) a sliver of the Kalahari polygon carries 7160, which the rotation file gives to a plate of Anatolia.) The angle between that pole and the pole of Vaes et al. is the error of the frame of
the model at t, and the largest error of paleolatitude it can cause. Each model is taken in the frame plateqc scores
paleolatitude in, and models distributed in a mantle frame in that frame as well. Writes
results/reports/paleolatitude_spread/apwp_check.csv (model, frame, age, angle, A95 of the Vaes pole) and prints the
median angle and the share of poles within their A95 for 95-0 Ma and 320-95 Ma.
"""
from pathlib import Path

import numpy as np
import pandas as pd

from plateqc import config, geo
from plateqc.model import PlateModel

VAES = Path("../GPlately-pyGMT-tutorials/data/paleomag/vaes2023_global_apwp.csv")
MODELS = ["Cao2024", "Muller2025", "Zahirovic2022", "Corcho2026", "TorsvikCocks2017", "Wu2024",
          "ScoteseWright2018", "Scotese2016"]
SITE = (25.0, -28.0)                                         # South Africa

apwp = pd.read_csv(VAES, comment="#")
rows = []
for name in MODELS:
    cfg = config.load_config(f"config/models/{name}.yaml")
    m = PlateModel(cfg)
    oldest = float(cfg["model"].get("max_age", 540))
    frames = ["paleomag"] + (["as distributed"] if m.frame == "mantle" else [])
    for frame in frames:
        for r in apwp.itertuples():
            t = float(round(r.age))
            if t > oldest:
                continue
            pid = 701                                         # South Africa, the plate of the path, in every model
            R = m.pm_rotation(t, pid) if frame == "paleomag" else m.rotation(t, pid)
            if R is None:                                     # a model without plate 701: the plate under South Africa
                p, _ = m.partition(np.array([SITE[0]]), np.array([SITE[1]]), age=np.array([t]))
                if not np.isfinite(p[0]):
                    continue
                pid = int(p[0])
                R = m.pm_rotation(t, pid) if frame == "paleomag" else m.rotation(t, pid)
            if R is None:
                continue
            pole = R.T @ np.array([0.0, 0.0, 1.0])            # the spin axis in present-day coordinates of the plate
            ref = geo.lonlat_to_xyz(np.array([r.pole_lon]), np.array([r.pole_lat]))[0]
            ang = np.degrees(np.arccos(np.clip(pole @ ref, -1, 1)))
            rows.append(dict(model=name, frame=frame, plate=pid, age=r.age, angle=round(ang, 2), a95=r.A95))
    print(name, "done", flush=True)
d = pd.DataFrame(rows)
out = Path("results/reports/paleolatitude_spread")
out.mkdir(parents=True, exist_ok=True)
d.to_csv(out / "apwp_check.csv", index=False)
for (mname, frame), g in d.groupby(["model", "frame"], sort=False):
    y, o = g[g.age < 95], g[g.age >= 95]
    print(f"{mname:18s} {frame:15s} 95-0 Ma: median {y.angle.median():4.1f} deg, within A95 {100 * (y.angle <= y.a95).mean():3.0f}%"
          f" | 320-95 Ma: median {o.angle.median():4.1f} deg, within A95 {100 * (o.angle <= o.a95).mean():3.0f}%")
