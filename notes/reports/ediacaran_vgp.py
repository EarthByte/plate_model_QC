"""The Ediacaran poles in the frame of a model: where does each virtual geomagnetic pole fall once its plate is put back?

Usage, from the plate_model_QC folder:   python notes/reports/ediacaran_vgp.py [<run tag>] [<model> ...]
Every pole is put into the model's frame: from the site as the model has it, 90 degrees minus the observed latitude
away along the observed north (the model's north turned by the declination misfit). A pole that the model meets falls
on the model's spin axis. Printed for the poles of each period:
  - the share within 20, 20-45, 45-70 and beyond 70 degrees of the axis (angle to the axis, polarity free), and the
    orientation tensor of the poles more than 20 degrees off (one large eigenvalue = a cluster, two = a girdle, three
    alike = scatter);
  - per 10 Myr window, the mean pole of all plates, its distance from the axis, and the median misfit before and after
    that common rotation is taken out (paleomag_frame.csv of the run);
  - the angle between two poles of nearly one age, for pairs of one plate and pairs of two plates (polarity free; two
    poles drawn at random lie 60 degrees apart in the median and 13.4 % of them within 30 degrees);
  - for the first model, the same angle for pairs of one plate by rock type and by the quality index of the poles.
The four explanations of Domeier et al. (2023) predict: fast plates, paths that differ from plate to plate; corrupted
data, scatter; true polar wander, poles of all plates moving together along one girdle through the axis; a field of
another but stable shape, poles of all plates moving together to a second place. Functions are imported by
notes/paper/build_paper.py."""
import os
import sys

import numpy as np
import pandas as pd

PERIODS = [("Cambrian", 485, 538), ("Ediacaran", 539, 635), ("Cryogenian", 636, 720), ("Tonian", 721, 1000)]
IGNEOUS = "extrus|intrus|volcan|dike|dyke|basalt|granit|gabbro"
r = np.radians


def vgp(d):
    """Unit vectors of the poles in the model's frame."""
    lm, lo, D, L = r(d["plat"].values), r(d["lat_obs"].values), r(d["ddec"].values), r(d["plon"].values)
    p = np.pi / 2 - lo
    lat = np.arcsin(np.clip(np.sin(lm) * np.cos(p) + np.cos(lm) * np.sin(p) * np.cos(D), -1, 1))
    lon = L + np.arctan2(np.sin(D) * np.sin(p) * np.cos(lm), np.cos(p) - np.sin(lm) * np.sin(lat))
    return np.c_[np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)]


def poles(folder):
    """The paleomagnetic results of a run with their poles in the model's frame (column `v`), their angle to the
    model's spin axis (`off`), rock class (`kind`: igneous, sedimentary or other) and quality index (`q`)."""
    p = pd.read_csv(f"{folder}/data_paleolatitude.csv.gz", low_memory=False).drop_duplicates("id")
    p = p.dropna(subset=["plat", "plon", "lat_obs", "ddec"]).reset_index(drop=True)
    V = vgp(p)
    p["v"] = list(V)
    p["off"] = np.degrees(np.arccos(np.clip(np.abs(V[:, 2]), 0, 1)))
    rt = p["rocktype"].astype(str)
    ign = rt.str.contains(IGNEOUS, case=False)
    p["kind"] = np.where(ign, "igneous", np.where(rt.str.contains("sediment", case=False), "sedimentary", "other"))
    p["q"] = pd.to_numeric(p["q"], errors="coerce")
    return p


def pair_angles(p, a, b, dt):
    """All pairs of poles of the period [a, b] Ma whose ages differ by at most `dt` Myr: a table with the angle
    between the two poles (degrees, polarity free), whether they lie on one plate, and the classes and quality
    indices of the two."""
    k = np.nonzero(p["age"].between(a, b).values)[0]
    if len(k) < 2:
        return pd.DataFrame(columns=["angle", "same", "kind_i", "kind_j", "q_i", "q_j"])
    i, j = np.triu_indices(len(k), 1)
    i, j = k[i], k[j]
    age = p["age"].values
    keep = np.abs(age[i] - age[j]) <= dt
    i, j = i[keep], j[keep]
    V = np.stack(p["v"].values)
    ang = np.degrees(np.arccos(np.clip(np.abs(np.sum(V[i] * V[j], axis=1)), 0, 1)))
    pid, kind, q = p["pid"].values, p["kind"].values, p["q"].values
    return pd.DataFrame({"angle": ang, "same": pid[i] == pid[j], "kind_i": kind[i], "kind_j": kind[j], "q_i": q[i], "q_j": q[j]})


def summary(p, name, a, b):
    """One row of figures for the poles of one period in one model."""
    x = p[p["age"].between(a, b)]
    one2, one5 = pair_angles(p, a, b, 2.0), pair_angles(p, a, b, 5.0)
    s2, d2 = one2[one2.same], one2[~one2.same]
    s5 = one5[one5.same]
    ii = s5[(s5.kind_i == "igneous") & (s5.kind_j == "igneous")]
    ss = s5[(s5.kind_i == "sedimentary") & (s5.kind_j == "sedimentary")]
    med = lambda s: float(np.median(s)) if len(s) else np.nan
    ig, se = x[x.kind == "igneous"], x[x.kind == "sedimentary"]
    return {"period": name, "poles": len(x), "misfit_median": med(x["dlat"].abs()), "below_half": 100 * (x["p"] < 0.5).mean() if len(x) else np.nan,
            "off_axis_median": med(x["off"]),
            "one_plate_2myr": med(s2.angle), "one_plate_2myr_n": len(s2), "two_plates_2myr": med(d2.angle), "two_plates_2myr_n": len(d2),
            "two_plates_within30": 100 * (d2.angle < 30).mean() if len(d2) else np.nan,
            "igneous_pairs_5myr": med(ii.angle), "igneous_pairs_n": len(ii), "sedimentary_pairs_5myr": med(ss.angle), "sedimentary_pairs_n": len(ss),
            "igneous_misfit": med(ig["dlat"].abs()), "igneous_n": len(ig), "sedimentary_misfit": med(se["dlat"].abs()), "sedimentary_n": len(se)}


def main():
    tag = sys.argv[1] if len(sys.argv) > 1 else "full_v0.9.8"
    models = sys.argv[2:] or ["Cao2024", "Li2023", "Scotese2016"]
    for m in models:
        d = f"results/{m}/{tag}"
        if not os.path.exists(d + "/data_paleolatitude.csv.gz"):
            print(f"{m}: no run {tag}")
            continue
        p = poles(d)
        print(m)
        for name, a, b in PERIODS:
            x = p[p["age"].between(a, b)]
            if len(x) < 8:
                continue
            o = x["off"].values
            far = np.stack(x["v"].values)[o > 20]
            s = (f"  {name:10s} {len(x):4d} poles; off the axis by <20: {100 * (o < 20).mean():.0f} %, 20-45: {100 * ((o >= 20) & (o < 45)).mean():.0f} %, "
                 f"45-70: {100 * ((o >= 45) & (o < 70)).mean():.0f} %, >70: {100 * (o >= 70).mean():.0f} %; median {np.median(o):.0f}")
            if len(far) >= 8:
                w, _ = np.linalg.eigh(far.T @ far / len(far))
                s += f" | the {len(far)} beyond 20: eigenvalues {w[2]:.2f} {w[1]:.2f} {w[0]:.2f}"
            print(s)
            r_ = summary(p, name, a, b)
            print(f"     pairs within 2 Myr: one plate {r_['one_plate_2myr']:.0f} deg ({r_['one_plate_2myr_n']}), two plates {r_['two_plates_2myr']:.0f} deg "
                  f"({r_['two_plates_2myr_n']}, {r_['two_plates_within30']:.0f} % within 30); one plate within 5 Myr: igneous {r_['igneous_pairs_5myr']:.0f} deg "
                  f"({r_['igneous_pairs_n']}), sedimentary {r_['sedimentary_pairs_5myr']:.0f} deg ({r_['sedimentary_pairs_n']}); misfit igneous "
                  f"{r_['igneous_misfit']:.0f} ({r_['igneous_n']}), sedimentary {r_['sedimentary_misfit']:.0f} ({r_['sedimentary_n']})")
        f = pd.read_csv(d + "/paleomag_frame.csv")
        f = f[f.time.between(530, 650)]
        print("   10 Myr windows, mean pole of all plates: " + "; ".join(
            f"{int(t.time)}: {t.offset_deg:.0f} deg off{'*' if t.significant else ''}, misfit {t.misfit_median_deg:.0f} -> {t.misfit_median_frame_corrected_deg:.0f}"
            for t in f.itertuples()))


if __name__ == "__main__":
    main()
