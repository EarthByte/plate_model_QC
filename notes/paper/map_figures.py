"""Map figures of the paper draft: how the criteria read a reconstruction, the arc record of one age in four
models, and the weakest time of each era in Cao et al. (2024) and Li et al. (2023). Drawn from the finished runs and the models themselves.

Usage, from the plate_model_QC folder:
    python notes/paper/map_figures.py [<run tag>] [<output folder>] [anatomy|arc|worst ...]
defaults: full_v0.9.8, results/reports/paper_maps_<tag>; all three figures. notes/paper/build_paper.py takes the
figures from that folder (keys anatomy, arcmap, maps)."""
import string
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

from plateqc import figures, geo  # noqa: E402
from plateqc import criteria_kinematic as ck  # noqa: E402
from plateqc.config import load_config  # noqa: E402
from plateqc.model import PlateModel  # noqa: E402
from plateqc.snapshot import Snap  # noqa: E402

tag = sys.argv[1] if len(sys.argv) > 1 else "full_v0.9.8"
out = Path(sys.argv[2] if len(sys.argv) > 2 else f"results/reports/paper_maps_{tag}")
which = sys.argv[3:] or ["anatomy", "arc", "worst"]
out.mkdir(parents=True, exist_ok=True)
root = Path("results")
cfg_fig = {"figures": {"format": ["png"], "dpi": 300, "width_mm": 180, "min_font_pt": 8, "font_pt": 8, "worst_time_maps": 6}}
figures.style(cfg_fig)
plt.rcParams.update({"font.size": 8, "legend.fontsize": 8})
W = 180 / 25.4
CMAP = plt.get_cmap("RdYlBu")          # score 0 (red) to 1 (blue)
SZ_COL, OTHER_COL, CONT_COL = "#1A1A1A", "0.62", "0.85"
NAME = {"Cao2024": "Cao et al. (2024)", "Zahirovic2022": "Zahirovic et al. (2022)",
        "Corcho2026": "Rodriguez Corcho & Zahirovic (2026)", "Domeier2014": "Domeier & Torsvik (2014)"}
checks = []


def save(fig, name):
    p, problems = figures._save(fig, out, name, cfg_fig, print)
    checks.extend(f"{name}: {x}" for x in problems)


def model_of(m):
    cfg = load_config(f"config/models/{m}.yaml")
    return cfg, PlateModel(cfg)


def rad(lon, lat):
    lon = (np.asarray(lon, dtype=float) + 180) % 360 - 180
    return np.radians(lon), np.radians(np.asarray(lat, dtype=float))


def base(ax, snap, sz_only=False):
    """Continental crust as grey nodes, subduction zones dark, other boundaries light."""
    g = snap.grid
    c = g[g["continental"]]
    ax.scatter(*rad(c["lon"], c["lat"]), s=1.4, color=CONT_COL, lw=0, rasterized=True, zorder=1)
    b = snap.boundaries
    if len(b):
        sz = b["ftype"] == "SubductionZone"
        ax.scatter(*rad(b.loc[~sz, "lon"], b.loc[~sz, "lat"]), s=0.35, color=OTHER_COL, lw=0, rasterized=True, zorder=2)
        ax.scatter(*rad(b.loc[sz, "lon"], b.loc[sz, "lat"]), s=0.7 if sz_only else 0.45, color=SZ_COL, lw=0,
                   rasterized=True, zorder=2)
    ax.set_xticklabels([])
    ax.set_yticklabels([])
    ax.grid(True, lw=0.2, color="0.85")


def tag_panel(ax, k, right=""):
    """Panel letter and identifier above the map, clear of its outline."""
    ax.text(0.0, 1.01, string.ascii_lowercase[k], transform=ax.transAxes, fontweight="bold", va="bottom", ha="left")
    if right:
        ax.text(1.0, 1.01, right, transform=ax.transAxes, va="bottom", ha="right")


def at_time(model, d, t, lon="lon", lat="lat", pid="pid"):
    """Present-day positions of observations reconstructed to time t with their plate IDs in the model."""
    d = d[np.isfinite(d[pid])]
    xyz = geo.lonlat_to_xyz(d[lon].values, d[lat].values)
    x, ok = model.reconstruct_points(xyz, d[pid].values, t)
    lo, la = geo.xyz_to_lonlat(x[ok])
    return d[ok].assign(rlon=lo, rlat=la)


def score_bar(fig, rect, label="Score"):
    cax = fig.add_axes(rect)
    sm = plt.cm.ScalarMappable(cmap=CMAP, norm=plt.Normalize(0, 1))
    cb = fig.colorbar(sm, cax=cax, orientation="horizontal")
    cb.set_ticks([0, 0.5, 1])
    cax.set_title(label, fontsize=8, pad=2)


# ---------------------------------------------------------------- (1) how the criteria read one reconstruction
if "anatomy" in which:
    M, T, H = "Cao2024", 250.0, 5.0
    cfg, model = model_of(M)
    run = root / M / tag
    snap = Snap(model, T, cfg)
    fig = plt.figure(figsize=(W, 0.63 * W))
    gs = fig.add_gridspec(2, 2, left=0.01, right=0.99, top=0.957, bottom=0.235, wspace=0.03, hspace=0.13)
    axs = [fig.add_subplot(gs[i // 2, i % 2], projection="mollweide") for i in range(4)]
    # (a) the model alone: relative motion across each boundary against its type, and plate velocities
    ax = axs[0]
    base(ax, snap)
    p = cfg["criteria"]["boundary_kinematics"]
    b = snap.boundaries
    b = b[np.isfinite(b["conv_orth"])]
    sc = np.full(len(b), np.nan)
    ok, bad = p["wrong_sign_ok_cm_yr"], p["wrong_sign_bad_cm_yr"]
    div = b["ftype"].isin(p["divergent_types"]).values
    con = b["ftype"].isin(p["convergent_types"]).values
    trf = b["ftype"].isin(p["transform_types"]).values
    sc[div] = ck.ramp(b["conv_orth"].values[div], ok, bad)
    sc[con] = ck.ramp(-b["conv_orth"].values[con], ok, bad)
    ex = np.abs(b["conv_orth"].values) - np.tan(np.radians(p["transform_max_obliquity_deg"])) * np.abs(b["conv_par"].values)
    sc[trf] = ck.ramp(ex[trf], ok, bad)
    m = np.isfinite(sc)
    order = np.argsort(-sc[m])                               # failures on top
    ax.scatter(*rad(b["lon"].values[m][order], b["lat"].values[m][order]), c=sc[m][order], cmap=CMAP, vmin=0, vmax=1,
               s=1.6, lw=0, rasterized=True, zorder=3)
    g = snap.grid
    gx = g[["x", "y", "z"]].values
    lat_l, lon_l = np.meshgrid(np.arange(-70, 71, 14), np.arange(-170, 171, 17))
    pick = np.unique([int(np.argmax(gx @ v)) for v in geo.lonlat_to_xyz(lon_l.ravel(), lat_l.ravel())])
    gg = g.iloc[pick]
    gg = gg[np.isfinite(gg["speed"])]
    e, n = [], []
    for r in gg.itertuples():
        lonr, latr = np.radians(r.lon), np.radians(r.lat)
        east = np.array([-np.sin(lonr), np.cos(lonr), 0.0])
        north = np.array([-np.sin(latr) * np.cos(lonr), -np.sin(latr) * np.sin(lonr), np.cos(latr)])
        v = np.array([r.vx, r.vy, r.vz])
        e.append(v @ east); n.append(v @ north)
    ax.quiver(*rad(gg["lon"], gg["lat"]), e, n, color="0.3", scale=35, scale_units="inches",
              width=0.0025, headwidth=3.5, headlength=3.5, headaxislength=3.2, zorder=4)
    ax.quiverkey(ax.collections[-1], 0.13, 0.05, 5, "5 cm/yr", labelpos="E", coordinates="axes", labelsep=0.04)
    tag_panel(ax, 0, f"{T:g} Ma")
    # (b) paleomagnetic sites: model latitude, bar to the observed paleolatitude
    ax = axs[1]
    base(ax, snap)
    pm = pd.read_csv(run / "data_paleolatitude.csv.gz", low_memory=False)
    pm = pm[(pm["t_near"] - T).abs() <= H]
    pm = at_time(model, pm, T)
    for r in pm.itertuples():
        obs = np.sign(r.lat_pred) * abs(r.lat_obs)          # the criterion leaves the hemisphere open
        x, y = rad([r.rlon, r.rlon], [r.rlat, r.rlat + (obs - r.lat_pred)])
        ax.plot(x, y, color="k", lw=0.5, zorder=4)
    pm = pm.sort_values("p", ascending=False)
    ax.scatter(*rad(pm["rlon"], pm["rlat"]), c=pm["p"], cmap=CMAP, vmin=0, vmax=1, s=9, edgecolor="k", lw=0.25, zorder=5)
    tag_panel(ax, 1, f"{T - H:g}-{T + H:g} Ma")
    # (c) arc-type rocks and igneous zircons against the trenches
    ax = axs[2]
    base(ax, snap, sz_only=True)
    for f, mk in (("data_arc_zircon", "^"), ("data_arc_magmatism", "o")):
        d = pd.read_csv(run / f"{f}.csv.gz", low_memory=False)
        d = d[(d["t"] - T).abs() <= H]
        d = at_time(model, d, T).sort_values("p", ascending=False)
        ax.scatter(*rad(d["rlon"], d["rlat"]), c=d["p"], cmap=CMAP, vmin=0, vmax=1, s=8, marker=mk, edgecolor="k",
                   lw=0.2, zorder=5)
    tag_panel(ax, 2, f"{T - H:g}-{T + H:g} Ma")
    # (d) the issues of this time, coloured by criterion and scaled by the quality they cost
    ax = axs[3]
    base(ax, snap)
    iss = pd.read_csv(run / "issues.csv.gz", low_memory=False)
    it = iss[(iss["time"] == T) & (iss["qloss"] > 0)].sort_values("qloss")
    size = 5 + 230 * np.sqrt(it["qloss"].values / it["qloss"].max())
    used = []
    for c in it.groupby("criterion")["qloss"].sum().sort_values(ascending=False).index:
        k = (it["criterion"] == c).values
        ax.scatter(*rad(it["lon"].values[k], it["lat"].values[k]), s=size[k], facecolor=figures.COLOURS.get(c, "k"),
                   edgecolor="k", lw=0.25, alpha=0.85, zorder=5)
        used.append(c)
    q = pd.read_csv(run / "quality.csv")
    tag_panel(ax, 3, f"Q = {float(q.loc[q.time == T, 'Q'].iloc[0]):.3f}")
    score_bar(fig, [0.04, 0.1, 0.2, 0.022])
    hs = [Line2D([], [], marker="o", ls="", ms=4, mfc="w", mec="k", mew=0.4, label="Arc-type rock"),
          Line2D([], [], marker="^", ls="", ms=4, mfc="w", mec="k", mew=0.4, label="Igneous zircon"),
          Line2D([], [], color=SZ_COL, lw=1.2, label="Subduction zone"), Line2D([], [], color=OTHER_COL, lw=1.2, label="Other boundary")]
    fig.legend(handles=hs, loc="lower left", bbox_to_anchor=(0.27, 0.0), ncol=1, frameon=False, handlelength=1.4,
               labelspacing=0.3)
    hs = [Line2D([], [], marker="o", ls="", ms=4.5, mfc=figures.COLOURS.get(c, "k"), mec="k", mew=0.3,
                 label=figures.LABELS.get(c, c)) for c in used]
    fig.legend(handles=hs, loc="lower left", bbox_to_anchor=(0.47, 0.0), ncol=2, frameon=False,
               handlelength=1.0, columnspacing=0.8, labelspacing=0.3)
    save(fig, "anatomy_of_a_reconstruction")
    print("anatomy: criteria in (d)", used)

# ---------------------------------------------------------------- (2) the arc record of one age in four models
if "arc" in which:
    T, H = 380.0, 5.0
    MODELS = ["Cao2024", "Zahirovic2022", "Corcho2026", "Domeier2014"]
    fig = plt.figure(figsize=(W, 0.56 * W))
    gs = fig.add_gridspec(2, 2, left=0.01, right=0.99, top=0.955, bottom=0.16, wspace=0.03, hspace=0.13)
    for k, m in enumerate(MODELS):
        cfg, model = model_of(m)
        snap = Snap(model, T, cfg)
        ax = fig.add_subplot(gs[k // 2, k % 2], projection="mollweide")
        base(ax, snap, sz_only=True)
        n, s = 0, []
        for f, mk in (("data_arc_zircon", "^"), ("data_arc_magmatism", "o")):
            d = pd.read_csv(root / m / tag / f"{f}.csv.gz", low_memory=False)
            d = d[(d["t"] - T).abs() <= H]
            d = at_time(model, d, T).sort_values("p", ascending=False)
            ax.scatter(*rad(d["rlon"], d["rlat"]), c=d["p"], cmap=CMAP, vmin=0, vmax=1, s=9, marker=mk,
                       edgecolor="k", lw=0.2, zorder=5)
            n += len(d)
            s.append(d["p"].values)
        s = np.concatenate(s)
        tag_panel(ax, k, f"{NAME[m]}, mean {s.mean():.2f}")
        print(m, "samples", n, "mean p", round(float(s.mean()), 3), "share >= 0.5", round(float((s >= 0.5).mean()), 3))
    score_bar(fig, [0.04, 0.07, 0.2, 0.022])
    hs = [Line2D([], [], marker="o", ls="", ms=4, mfc="w", mec="k", mew=0.4, label="Arc-type rock"),
          Line2D([], [], marker="^", ls="", ms=4, mfc="w", mec="k", mew=0.4, label="Igneous zircon"),
          Line2D([], [], color=SZ_COL, lw=1.2, label="Subduction zone"), Line2D([], [], color=OTHER_COL, lw=1.2, label="Other boundary")]
    fig.legend(handles=hs, loc="lower left", bbox_to_anchor=(0.3, 0.0), ncol=2, frameon=False, handlelength=1.4,
               columnspacing=1.5, labelspacing=0.3)
    save(fig, "arc_record_380Ma")

# ---------------------------------------------------------------- (3) the weakest time of each era: (a) Cao et al. (2024), (b) Li et al. (2023)
if "worst" in which:
    ERAS = [("Paleoproterozoic", 1600, 2500), ("Mesoproterozoic", 1000, 1600), ("Neoproterozoic", 541, 1000),
            ("Early Paleozoic", 410, 541), ("Late Paleozoic", 252, 410), ("Mesozoic–Cenozoic", 0, 252)]
    BLOCKS = [("Cao2024", "Cao et al. (2024)"), ("Li2023", "Li et al. (2023)")]
    btypes = [("SubductionZone", "#0072B2", "Subduction zone"), ("MidOceanRidge", "#D55E00", "Ridge"),
              (None, "0.45", "Other boundary")]
    picks = {}      # model -> [(era, time, Q)] for every era the model covers (Li et al. (2023): 2000-541 Ma)
    data = {}
    for M, _ in BLOCKS:
        run = root / M / tag
        q = pd.read_csv(run / "quality.csv").dropna(subset=["Q"])
        iss = pd.read_csv(run / "issues.csv.gz", low_memory=False)
        data[M] = (q, iss)
        picks[M] = []
        for era, lo, hi in ERAS:
            x = q[(q.time >= lo) & (q.time < hi)]
            if len(x):
                picks[M].append((era, float(x.loc[x["Q"].idxmin(), "time"]), float(x["Q"].min())))
    qmax = max(float(data[M][1].loc[data[M][1]["time"].isin([t for _, t, _ in picks[M]]), "qloss"].max())
               for M, _ in BLOCKS)      # one scale for all maps of both models
    # Three maps a row; the Proterozoic eras of both models in the same columns.
    rows = [("Cao2024", 0), ("Cao2024", 1), ("Li2023", 0)]
    fig_h = 0.76 * W
    fig = plt.figure(figsize=(W, fig_h))
    mw, gap = 0.318, 0.015                       # map width and gap, figure fractions
    mh = mw * W / fig_h / 2.0                    # Mollweide: half as high as wide
    lab = 0.13 / fig_h                           # one line of 8 pt above a map
    tops = [0.955, 0.955 - mh - 1.9 * lab, 0.955 - 2 * mh - 5.0 * lab]
    used = []
    for r, (M, row) in enumerate(rows):
        cfg, model = model_of(M)
        q, iss = data[M]
        for c in range(3):
            k = 3 * row + c
            if k >= len(picks[M]):
                continue
            era, t, qmin = picks[M][k]
            snap = Snap(model, t, cfg)
            left = 0.01 + c * (mw + gap)
            ax = fig.add_axes([left, tops[r] - lab - mh, mw, mh], projection="mollweide")
            g = snap.grid
            cc = g[g["continental"]]
            ax.scatter(*rad(cc["lon"], cc["lat"]), s=0.6, color=CONT_COL, lw=0, rasterized=True, zorder=1)
            b = snap.boundaries
            for ftype, colour, _ in btypes:
                sub = b[b["ftype"] == ftype] if ftype else b[~b["ftype"].isin(["SubductionZone", "MidOceanRidge"])]
                ax.scatter(*rad(sub["lon"], sub["lat"]), s=0.25, color=colour, lw=0, rasterized=True, zorder=2)
            it = iss[(iss["time"] == t) & (iss["qloss"] > 0)].sort_values("qloss")
            size = 3 + 110 * np.sqrt(it["qloss"].values / qmax)
            for crit in it["criterion"].unique():
                mk = (it["criterion"] == crit).values
                ax.scatter(*rad(it["lon"].values[mk], it["lat"].values[mk]), s=size[mk],
                           facecolor=figures.COLOURS.get(crit, "k"), edgecolor="k", lw=0.2, alpha=0.85, zorder=5)
                if crit not in used:
                    used.append(crit)
            ax.set_xticklabels([])
            ax.set_yticklabels([])
            ax.grid(True, lw=0.2, color="0.85")
            ax.text(0.0, 1.02, era, transform=ax.transAxes, va="bottom", ha="left")
            ax.text(1.0, 1.02, f"{t:g} Ma, Q = {qmin:.2f}", transform=ax.transAxes, va="bottom", ha="right")
            print(M, era, t, round(qmin, 3))
        if row == 0:                             # part letter and model above the block
            letter = "a" if M == BLOCKS[0][0] else "b"
            name = dict(BLOCKS)[M]
            y = tops[r] + 0.3 * lab
            fig.text(0.01, y, letter, fontweight="bold", va="bottom", ha="left")
            fig.text(0.03, y, name, va="bottom", ha="left")
    order = [c for c in figures.COLOURS if c in used]
    hs = [Line2D([], [], marker="o", ls="", ms=4.5, mfc=figures.COLOURS.get(c, "k"), mec="k", mew=0.3,
                 label=figures.LABELS.get(c, c)) for c in order]
    hs += [Line2D([], [], color=colour, lw=1.2, label=label) for _, colour, label in btypes]
    fig.legend(handles=hs, loc="lower center", bbox_to_anchor=(0.5, 0.0), ncol=4, frameon=False, handlelength=1.3,
               columnspacing=1.0, labelspacing=0.3)
    save(fig, "weakest_time_by_era")

figures.write_checks(out)
print("lettering:", "; ".join(checks) if checks else "no problems")
