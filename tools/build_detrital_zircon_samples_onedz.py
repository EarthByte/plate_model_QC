"""Condense the OneDZ detrital zircon database (Li et al., 2026) into one table of samples for plateqc.

OneDZ (Earth System Science Data 18, 3671-3696; Zenodo 10.5281/zenodo.19690702) is distributed as a zip of CSV
files with one row per zircon analysis. This script reads the U-Pb part of the whole database (Total_UPb_split_parts,
2.55 million analyses) straight from the zip, in one pass, and writes a single CSV file with one row per sample, in
the columns of data/detrital_zircon/puetz2024_samples.csv, so that the detrital zircon criterion reads either.

    python tools/build_detrital_zircon_samples_onedz.py data/OneDZ/Li_OneDZ_ESSD2026_onedz_datasets_csv.zip data/detrital_zircon/detrital_zircon_samples.csv add=data/detrital_zircon/puetz2024_samples.csv

add=<table> appends the samples of another table of the same columns (the samples of Puetz et al., 2024, made by
tools/build_detrital_zircon_samples.py) that OneDZ does not hold: a sample of that table is taken to be in OneDZ when
an OneDZ sample lies within 5 km and its depositional age within 10 Myr.

A SAMPLE is a publication (first author and year) with a published sample ID at one place (coordinates to 0.01
degree): some sample IDs recur at different places in different papers.
A GRAIN counts when it is a detrital core of a sedimentary or metasedimentary rock (rims, and rocks described as
igneous, volcanic or pyroclastic, are left out) with an age between 0 and 4,500 Ma. Its age is the best age the
compilation gives; where it gives none, the 206Pb/238U age below 1,000 Ma and the 207Pb/206Pb age above (the 206Pb/238U
age where that is the only one). A grain more than 20% discordant, or more than 10% reversely discordant, is left out:
the discordance is the compilation's, or, where it gives none and both ages exist for a grain older than 1,000 Ma,
100 (1 - t68 / t76).
The DEPOSITIONAL AGE of a sample is the compilation's estimated age, or the middle of its maximum and minimum ages;
where it gives only names, the interval of the International Chronostratigraphic Chart (v2023/09) named by its stage,
else its epoch, else its period (ranges such as 'Carboniferous-Permian' and the qualifiers early, middle, late,
lower, upper, earliest, latest are read; a name not in the table leaves the sample without an age, and it is not used).
The CATEGORY of a sample follows Cawood et al. (2012) as applied by Jian et al. (2022), with the lag of a grain its
age minus the depositional age: C (extensional) if the youngest 5% of the grains have a lag above 150 Myr, otherwise
A (convergent) if more than 30% have a lag below 100 Myr, otherwise B (collisional). The criterion uses category A
with at least 60 grains whose depositional interval is no longer than 100 Myr (config/default.yaml).
"""
import csv
import re
import sys
import zipfile

import numpy as np
import pandas as pd

COLUMNS = ["key", "sample_id", "lat", "lon", "strat_max_ma", "strat_est_ma", "strat_min_ma", "rock_class2",
           "rock_class3", "n_grains", "youngest_ma", "lag_p05_myr", "lag_p30_myr", "frac_lag_below_100",
           "category", "source", "age_basis", "strat_range_myr", "reference"]
USE = ["Lead_Author", "Year", "Web_Link", "Published_Sample_ID", "Latitude", "Longitude", "Depos_Age_Period",
       "Depos_Age_Epoch", "Depos_Age_Stage", "Max_Depos_Age_Ma", "Est_Depos_Age_Ma", "Min_Depos_Age_Ma",
       "Rock_Type_one", "Rock_Type_two", "Rock_Type_three", "Spot_Location", "Pb206U238_age", "Pb207Pb206_age",
       "Best_age", "Discord"]

# International Chronostratigraphic Chart v2023/09: (older, younger) bound of each unit, Ma
ICS = {
    "hadean": (4567, 4031), "archean": (4031, 2500), "archaean": (4031, 2500), "eoarchean": (4031, 3600),
    "paleoarchean": (3600, 3200), "mesoarchean": (3200, 2800), "neoarchean": (2800, 2500),
    "precambrian": (4567, 538.8), "proterozoic": (2500, 538.8), "paleoproterozoic": (2500, 1600),
    "mesoproterozoic": (1600, 1000), "neoproterozoic": (1000, 538.8), "siderian": (2500, 2300),
    "rhyacian": (2300, 2050), "orosirian": (2050, 1800), "statherian": (1800, 1600), "calymmian": (1600, 1400),
    "ectasian": (1400, 1200), "stenian": (1200, 1000), "tonian": (1000, 720), "cryogenian": (720, 635),
    "ediacaran": (635, 538.8), "sinian": (635, 538.8), "nanhua": (720, 635),
    "phanerozoic": (538.8, 0), "paleozoic": (538.8, 251.902), "mesozoic": (251.902, 66), "cenozoic": (66, 0),
    "cambrian": (538.8, 486.85), "ordovician": (486.85, 443.1), "silurian": (443.1, 419.62),
    "devonian": (419.62, 358.86), "carboniferous": (358.86, 298.9), "mississippian": (358.86, 323.4),
    "pennsylvanian": (323.4, 298.9), "permian": (298.9, 251.902), "triassic": (251.902, 201.4),
    "jurassic": (201.4, 143.1), "jurrassic": (201.4, 143.1), "silurain": (443.1, 419.62),
    "cambro ordovician": (538.8, 443.1), "cretaceous": (143.1, 66), "paleogene": (66, 23.03), "palaeogene": (66, 23.03),
    "neogene": (23.03, 2.58), "quaternary": (2.58, 0), "tertiary": (66, 2.58),
    # series / epochs
    "terreneuvian": (538.8, 521), "miaolingian": (506.5, 497), "furongian": (497, 486.85),
    "llandovery": (443.1, 432.9), "wenlock": (432.9, 426.7), "ludlow": (426.7, 422.7), "pridoli": (422.7, 419.62),
    "cisuralian": (298.9, 274.4), "guadalupian": (274.4, 259.51), "lopingian": (259.51, 251.902),
    "paleocene": (66, 56), "palaeocene": (66, 56), "eocene": (56, 33.9), "oligocene": (33.9, 23.03),
    "miocene": (23.03, 5.333), "pliocene": (5.333, 2.58), "pleistocene": (2.58, 0.0117), "holocene": (0.0117, 0),
    # stages
    "fortunian": (538.8, 529), "tremadocian": (486.85, 477.08), "floian": (477.08, 471.26),
    "dapingian": (471.26, 469.42), "darriwilian": (469.42, 458.18), "sandbian": (458.18, 452.75),
    "katian": (452.75, 445.21), "hirnantian": (445.21, 443.07), "rhuddanian": (443.07, 440.49),
    "aeronian": (440.49, 438.59), "telychian": (438.59, 432.93), "sheinwoodian": (432.93, 430.62),
    "homerian": (430.62, 426.74), "gorstian": (426.74, 425.01), "ludfordian": (425.01, 422.73),
    "lochkovian": (419.62, 412.4), "pragian": (412.4, 410.5), "emsian": (410.5, 393.47), "eifelian": (393.47, 387.95),
    "givetian": (387.95, 382.31), "frasnian": (382.31, 372.15), "famennian": (372.15, 358.86),
    "tournaisian": (358.86, 346.73), "visean": (346.73, 330.34), "serpukhovian": (330.34, 323.4),
    "bashkirian": (323.4, 315.15), "moscovian": (315.15, 307.02), "kasimovian": (307.02, 303.68),
    "gzhelian": (303.68, 298.9), "asselian": (298.9, 293.52), "sakmarian": (293.52, 290.51),
    "artinskian": (290.51, 283.3), "kungurian": (283.3, 274.37), "roadian": (274.37, 269.21),
    "wordian": (269.21, 264.34), "capitanian": (264.34, 259.51), "wuchiapingian": (259.51, 254.14),
    "changhsingian": (254.14, 251.902), "induan": (251.902, 249.9), "olenekian": (249.9, 246.7),
    "anisian": (246.7, 241.464), "ladinian": (241.464, 237), "carnian": (237, 227), "norian": (227, 208.5),
    "rhaetian": (208.5, 201.4), "hettangian": (201.4, 199.5), "sinemurian": (199.5, 192.9),
    "pliensbachian": (192.9, 184.2), "toarcian": (184.2, 174.7), "aalenian": (174.7, 170.9),
    "bajocian": (170.9, 168.2), "bathonian": (168.2, 165.3), "callovian": (165.3, 161.5),
    "oxfordian": (161.5, 154.8), "kimmeridgian": (154.8, 149.2), "tithonian": (149.2, 143.1),
    "berriasian": (143.1, 137.7), "valanginian": (137.7, 132.6), "hauterivian": (132.6, 125.77),
    "barremian": (125.77, 121.4), "aptian": (121.4, 113.2), "albian": (113.2, 100.5),
    "cenomanian": (100.5, 93.9), "turonian": (93.9, 89.8), "coniacian": (89.8, 86.3), "santonian": (86.3, 83.6),
    "campanian": (83.6, 72.1), "maastrichtian": (72.1, 66), "danian": (66, 61.6), "selandian": (61.6, 59.2),
    "thanetian": (59.2, 56), "ypresian": (56, 47.8), "lutetian": (47.8, 41.2), "bartonian": (41.2, 37.71),
    "priabonian": (37.71, 33.9), "rupelian": (33.9, 27.82), "chattian": (27.82, 23.03),
    "aquitanian": (23.03, 20.44), "burdigalian": (20.44, 15.98), "langhian": (15.98, 13.82),
    "serravallian": (13.82, 11.63), "tortonian": (11.63, 7.246), "messinian": (7.246, 5.333),
    "zanclean": (5.333, 3.6), "piacenzian": (3.6, 2.58), "gelasian": (2.58, 1.8), "calabrian": (1.8, 0.774),
}
# early / middle / late of units whose parts are named in the chart; other units are cut in thirds
PARTS = {
    "cambrian": {"early": (538.8, 506.5), "middle": (506.5, 497), "late": (497, 486.85)},
    "ordovician": {"early": (486.85, 471.26), "middle": (471.26, 458.18), "late": (458.18, 443.1)},
    "silurian": {"early": (443.1, 426.74), "middle": (432.93, 426.74), "late": (426.74, 419.62)},
    "devonian": {"early": (419.62, 393.47), "middle": (393.47, 382.31), "late": (382.31, 358.86)},
    "carboniferous": {"early": (358.86, 323.4), "middle": (330.34, 315.15), "late": (323.4, 298.9)},
    "permian": {"early": (298.9, 274.37), "middle": (274.37, 259.51), "late": (259.51, 251.902)},
    "triassic": {"early": (251.902, 246.7), "middle": (246.7, 237), "late": (237, 201.4)},
    "jurassic": {"early": (201.4, 174.7), "middle": (174.7, 161.5), "late": (161.5, 143.1)},
    "cretaceous": {"early": (143.1, 100.5), "middle": (121.4, 89.8), "late": (100.5, 66)},
    "paleocene": {"early": (66, 61.6), "middle": (61.6, 59.2), "late": (59.2, 56)},
    "eocene": {"early": (56, 47.8), "middle": (47.8, 37.71), "late": (37.71, 33.9)},
    "oligocene": {"early": (33.9, 27.82), "late": (27.82, 23.03)},
    "miocene": {"early": (23.03, 15.98), "middle": (15.98, 11.63), "late": (11.63, 5.333)},
    "pliocene": {"early": (5.333, 3.6), "late": (3.6, 2.58)},
    "pleistocene": {"early": (2.58, 0.774), "middle": (0.774, 0.129), "late": (0.129, 0.0117)},
    "paleozoic": {"early": (538.8, 419.62), "middle": (419.62, 358.86), "late": (358.86, 251.902)},
}
QUAL = {"early": "early", "lower": "early", "middle": "middle", "mid": "middle", "late": "late", "upper": "late",
        "earliest": "earliest", "latest": "latest", "lowermost": "earliest", "uppermost": "latest"}


def one_name(text):
    """(older, younger) of one unit name with an optional qualifier, or None."""
    w = re.sub(r"[^a-z ]", " ", text.lower().replace("palaeo", "paleo")).split()
    w = [x for x in w if x not in ("the", "of", "period", "epoch", "stage", "series", "system", "era", "age")]
    if not w:
        return None
    q = QUAL.get(w[0])
    unit = " ".join(w[1:] if q else w)
    if unit not in ICS:
        return None
    a, b = ICS[unit]
    if q in ("early", "middle", "late"):
        if unit in PARTS and q in PARTS[unit]:
            return PARTS[unit][q]
        k = {"early": 0, "middle": 1, "late": 2}[q]
        return (a - (a - b) * k / 3, a - (a - b) * (k + 1) / 3)
    if q == "earliest":
        return (a, a - (a - b) / 4)
    if q == "latest":
        return (b + (a - b) / 4, b)
    return (a, b)


def interval(text):
    """(older, younger) of a name or a range of names ('Carboniferous-Permian', 'Upper Jurassic - Lower Cretaceous')."""
    if not isinstance(text, str) or not text.strip():
        return None
    parts = [p for p in re.split(r"\s*(?:-|–|—|‐|/|\bto\b)\s*", text.strip()) if p]
    if len(parts) == 2 and parts[0].lower() in QUAL:           # 'Early-Middle Jurassic'
        unit = parts[1].split()[-1]
        parts = [parts[0] + " " + unit, parts[1]]
    got = [one_name(p) for p in parts]
    if not got or any(g is None for g in got):
        return None
    return (max(g[0] for g in got), min(g[1] for g in got))


def ref(s):
    """First author, year and link of a sample; '#' (a comment mark for plateqc's CSV reader) written as %23."""
    yr = pd.to_numeric(s.Year, errors="coerce")
    yr = str(int(round(yr))) if np.isfinite(yr) else str(s.Year)
    link = s.Web_Link if isinstance(s.Web_Link, str) else ""
    return f"{s.Lead_Author} ({yr}) {link}".strip().replace("#", "%23")


def category(lag):
    if np.percentile(lag, 5) > 150.0:
        return "C"
    return "A" if (lag < 100.0).mean() > 0.30 else "B"


def merge(out, path):
    """out (OneDZ samples) with the samples of the table at `path` that OneDZ does not hold."""
    from scipy.spatial import cKDTree
    other = pd.read_csv(path)
    if "strat_range_myr" not in other:
        other["strat_range_myr"] = (other.strat_max_ma - other.strat_min_ma).round(3)
    other["age_basis"] = other.get("age_basis", "numeric")
    other["reference"] = other.get("reference", "")
    xyz = lambda df: np.c_[np.cos(np.radians(df.lat)) * np.cos(np.radians(df.lon)),
                           np.cos(np.radians(df.lat)) * np.sin(np.radians(df.lon)), np.sin(np.radians(df.lat))]
    near = cKDTree(xyz(out)).query_ball_point(xyz(other), r=5.0 / 6371.0)
    est = out.strat_est_ma.values
    held = np.array([any(abs(est[j] - e) <= 10.0 for j in ii) for ii, e in zip(near, other.strat_est_ma.values)])
    print(f"{path}: {len(other)} samples, {int(held.sum())} held by OneDZ, {int((~held).sum())} added")
    return pd.concat([out, other.loc[~held, COLUMNS]], ignore_index=True)


def main(zip_path, target, add=None):
    z = zipfile.ZipFile(zip_path)
    names = sorted(n for n in z.namelist() if n.startswith("Total_UPb_split_parts/") and n.endswith(".csv"))
    d = pd.concat([pd.read_csv(z.open(n), encoding="utf-8-sig", usecols=USE, dtype=str) for n in names], ignore_index=True)
    n_rows = len(d)
    num = lambda c: pd.to_numeric(d[c], errors="coerce")
    lat, lon = num("Latitude"), num("Longitude")
    t68, t76, best, disc = num("Pb206U238_age"), num("Pb207Pb206_age"), num("Best_age"), num("Discord")
    age = best.where((best > 0) & (best < 4500))
    alt = np.where(t68 < 1000, t68, np.where(t76.notna(), t76, t68))
    age = age.fillna(pd.Series(alt, index=d.index))
    calc = 100.0 * (1.0 - t68 / t76)
    disc = disc.fillna(calc.where((t76 > 1000) & t68.notna()))
    rock = (d.Rock_Type_one.fillna("") + " " + d.Rock_Type_two.fillna("") + " " + d.Rock_Type_three.fillna("")).str.lower()
    igneous = rock.str.contains(r"igneous|volcan|pyroclast|tuff|granit|rhyolit|basalt|andesit|dacit|ignimbrit|intrusi|plutoni")
    rim = d.Spot_Location.fillna("").str.strip().str.lower().isin(["r", "rim", "rims", "overgrowth"])
    ok = (age > 0) & (age < 4500) & ~igneous & ~rim & lat.between(-90, 90) & lon.between(-180, 360) & \
         ~(disc > 20) & ~(disc < -10)
    year = pd.to_numeric(d.Year, errors="coerce").round().astype("Int64").astype(str)
    d["key"] = (d.Lead_Author.fillna("").str.strip() + "|" + year + "|" + d.Published_Sample_ID.fillna("").astype(str).str.strip()
                + "|" + lat.round(2).astype(str) + "|" + lon.round(2).astype(str))
    d["age"], d["lat"], d["lon"] = age, lat, lon
    d["dmax"], d["dest"], d["dmin"] = num("Max_Depos_Age_Ma"), num("Est_Depos_Age_Ma"), num("Min_Depos_Age_Ma")
    d["rock"] = rock
    g = d[ok].groupby("key", sort=False)
    first = g.first()
    ages = g["age"].apply(np.asarray)
    stats = {"names": 0, "numeric": 0, "none": 0}
    rows = []
    for key, a in ages.items():
        s = first.loc[key]
        est, mx, mn = s.dest, s.dmax, s.dmin
        basis = "numeric"
        if not np.isfinite(est) and np.isfinite(mx) and np.isfinite(mn):
            est = (mx + mn) / 2.0
        if not np.isfinite(est):
            iv = None
            for col in ("Depos_Age_Stage", "Depos_Age_Epoch", "Depos_Age_Period"):
                iv = interval(s[col])
                if iv:
                    break
            if iv is None:
                stats["none"] += 1
                continue
            mx, mn, est, basis = iv[0], iv[1], (iv[0] + iv[1]) / 2.0, "names"
        stats[basis] += 1
        mx = mx if np.isfinite(mx) else est
        mn = mn if np.isfinite(mn) else est
        lag = a - est
        rock3 = s.rock.split()[-1] if s.rock.split() else ""
        rows.append([key, s.Published_Sample_ID, round(float(s.lat), 5), round(float(s.lon), 5), round(float(mx), 3),
                     round(float(est), 3), round(float(mn), 3),
                     "meta_sedimentary" if "meta" in s.rock else "sedimentary", rock3, len(a),
                     round(float(a.min()), 2), round(float(np.percentile(lag, 5)), 2),
                     round(float(np.percentile(lag, 30)), 2), round(float((lag < 100.0).mean()), 4), category(lag),
                     "OneDZ", basis, round(float(mx - mn), 3), ref(s)])
    out = pd.DataFrame(rows, columns=COLUMNS)
    for c in ("key", "sample_id"):
        out[c] = out[c].astype(str).str.replace("#", "%23", regex=False)
    print(f"OneDZ: {len(out)} samples")
    if add:
        out = merge(out, add)
    assert not out.astype(str).apply(lambda c: c.str.contains("#")).any().any(), "a '#' would cut a row in plateqc's reader"
    out.to_csv(target, index=False, quoting=csv.QUOTE_MINIMAL)
    use = out[(out.category == "A") & (out.n_grains >= 60) & (out.strat_est_ma >= 1) & (out.strat_range_myr <= 100)]
    print(f"{n_rows} analyses, {int(ok.sum())} kept; {len(ages)} samples; depositional age from numbers {stats['numeric']}, "
          f"from names {stats['names']}, none {stats['none']}; written {len(out)} samples to {target}")
    print(f"by source {out.source.value_counts().to_dict()}")
    print(f"categories {out.category.value_counts().to_dict()}; used by the criterion (A, >= 60 grains, older than 1 Ma, depositional interval <= 100 Myr): {len(use)}")


if __name__ == "__main__":
    extra = next((a[4:] for a in sys.argv[3:] if a.startswith("add=")), None)
    main(sys.argv[1], sys.argv[2], extra)
