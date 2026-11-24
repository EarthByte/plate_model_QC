"""The Ediacaran paleomagnetic enigma (Domeier et al. 2023) as the benchmark runs see it.

Usage, from the plate_model_QC folder:   python notes/reports/ediacaran.py [<run tag>] [<model> ...]
For every model and for the Cambrian, Ediacaran, Cryogenian and Tonian: the mean scores of paleolatitude, declination,
plate speed and continuity, and for the poles of the period their number, the median misfit of paleolatitude, the share
missed by more than a95 and the share that scores below 0.5. Then, from the first model's assignment of poles to plates:
the pairs of poles of one plate no more than 5 Myr apart whose misfits differ by more than their two a95 together (a
rigid plate cannot meet both), and the range of observed paleolatitude per plate in the Ediacaran."""
import itertools, os, sys
import pandas as pd
tag = sys.argv[1] if len(sys.argv) > 1 else "full_v0.9.8"
models = sys.argv[2:] or ["Cao2024", "Muller2025", "Cao2024_continents", "Li2023", "Li2023_continents", "Scotese2016"]
P = [("Cambrian", 485, 538), ("Ediacaran", 539, 635), ("Cryogenian", 636, 720), ("Tonian", 721, 1000)]
first = None
for m in models:
    d = f"results/{m}/{tag}"
    if not os.path.exists(d + "/quality.csv"):
        print(f"{m}: no run {tag}"); continue
    q = pd.read_csv(d + "/quality.csv"); p = pd.read_csv(d + "/data_paleolatitude.csv.gz", low_memory=False).drop_duplicates("id")
    first = first if first is not None else p
    print(m)
    for name, a, b in P:
        x, y = q[q.time.between(a, b)], p[p.age.between(a, b)]
        if len(x) == 0: continue
        s = lambda c: f"{x['s_' + c].mean():.3f}" if "s_" + c in x and x["s_" + c].notna().any() else "not scored"
        print(f"  {name:10s} Q {x.Q.mean():.3f}  paleolatitude {s('paleolatitude')}  declination {s('declination')}  plate speed {s('plate_speed')}  continuity {s('kinematic_continuity')}"
              + (f"  |  {len(y)} poles: median misfit {y.dlat.abs().median():.0f} deg, {100 * (y.dlat.abs() > y.a95).mean():.0f} % beyond a95, {100 * (y.p < 0.5).mean():.0f} % score below 0.5" if len(y) else ""))
if first is not None:
    print("pairs of poles of one plate, no more than 5 Myr apart, whose misfits differ by more than their two a95 together:")
    for name, a, b in P:
        x = first[first.age.between(a, b)]; n = bad = 0
        for _, g in x.groupby("pid"):
            r = g[["age", "dlat", "a95"]].values
            for i, j in itertools.combinations(range(len(r)), 2):
                if abs(r[i][0] - r[j][0]) <= 5:
                    n += 1; bad += abs(r[i][1] - r[j][1]) > r[i][2] + r[j][2]
        print(f"  {name:10s} {len(x):4d} poles, {n:5d} pairs, {bad:4d} contradict ({100 * bad / max(n, 1):.0f} %)")
    x = first[first.age.between(539, 635)]
    print("observed paleolatitude per plate in the Ediacaran (plates with five poles or more):")
    print(x.groupby("plate").agg(poles=("p", "size"), mean_p=("p", "mean"), lowest=("lat_obs", lambda s: s.abs().min()), highest=("lat_obs", lambda s: s.abs().max())).query("poles >= 5").sort_values("poles", ascending=False).round(2).to_string())
