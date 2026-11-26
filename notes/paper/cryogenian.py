"""The two full-plate models of the Neoproterozoic across the Sturtian glaciation: Li et al. (2023) against Cao et al.
(2024), which embeds the Neoproterozoic of Merdith et al. (2021).

Usage, from the plate_model_QC folder:
    python notes/paper/cryogenian.py [<run tag>] [<output folder>]
defaults: full_v0.9.8, results/reports/paper_maps_<tag>. Writes cryogenian_two_models.png (taken by
notes/paper/build_paper.py as figure key `cryo`) and cryogenian_two_models.csv (the plotted values, one row per model
and age). Every value comes from the finished runs (metrics.csv and quality.csv), 800 to 600 Ma, smoothed by a centred
running mean over 5 Myr: (a) ocean-floor production, (b) share of the length of divergent boundaries across which the
plates diverge, (c) root-mean-square speed of the continental lithosphere, (d) quality factor.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

from plateqc import figures  # noqa: E402

tag = sys.argv[1] if len(sys.argv) > 1 else "full_v0.9.8"
out = Path(sys.argv[2] if len(sys.argv) > 2 else f"results/reports/paper_maps_{tag}")
out.mkdir(parents=True, exist_ok=True)
MODELS = [("Cao2024", "Cao et al. (2024)", "#000000", "-"), ("Li2023", "Li et al. (2023)", "#777777", "-")]  # as in build_paper.py
OLD, YOUNG, SMOOTH = 800, 600, 5
STURTIAN = (717, 661)
cfg = {"figures": {"format": ["png"], "dpi": 300, "width_mm": 180, "min_font_pt": 8, "font_pt": 8}}
figures.style(cfg)
plt.rcParams.update({"font.size": 8, "legend.fontsize": 8})
W = 180 / 25.4

rows = []
for m, name, _, _ in MODELS:
    run = Path("results") / m / tag
    d = pd.read_csv(run / "metrics.csv", low_memory=False)
    d["value"] = pd.to_numeric(d["value"], errors="coerce")
    p = d[d.metric.isin(["production_km2_yr", "div_ok_pct", "rms_continental"])].pivot_table(index="time", columns="metric", values="value")
    q = pd.read_csv(run / "quality.csv").set_index("time")["Q"]
    p = p.join(q, how="outer").loc[YOUNG:OLD].sort_index()
    p = p.rolling(SMOOTH, center=True, min_periods=3).mean()
    p["model"] = m
    rows.append(p.reset_index())
data = pd.concat(rows)
data.to_csv(out / "cryogenian_two_models.csv", index=False, float_format="%.4f")

PANELS = [("production_km2_yr", "Ocean-floor production (km²/yr)"),
          ("div_ok_pct", "Ridges that diverge (%)"),
          ("rms_continental", "RMS speed of continents (cm/yr)"),
          ("Q", "Quality factor")]
fig, axs = plt.subplots(2, 2, figsize=(W, 0.62 * W), sharex=True)
fig.subplots_adjust(left=0.08, right=0.985, top=0.94, bottom=0.17, hspace=0.16, wspace=0.22)
for k, (ax, (col, label)) in enumerate(zip(axs.flat, PANELS)):
    ax.axvspan(*STURTIAN, color="#cfe3f2", lw=0, zorder=0)
    for m, name, colour, ls in MODELS:
        x = data[data.model == m]
        ax.plot(x["time"], x[col], color=colour, ls=ls, lw=1.3, label=name)
    ax.set_ylabel(label)
    ax.set_xlim(OLD, YOUNG)
    ax.text(0.0, 1.015, "abcd"[k], transform=ax.transAxes, fontweight="bold", va="bottom", ha="left")
    if k >= 2:
        ax.set_xlabel("Age (Ma)")
axs[0, 0].text(sum(STURTIAN) / 2, 0.97, "Sturtian", transform=axs[0, 0].get_xaxis_transform(), ha="center", va="top")
hs, ls_ = axs[0, 0].get_legend_handles_labels()
fig.legend(hs, ls_, loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(0.5, 0.0))
p, problems = figures._save(fig, out, "cryogenian_two_models", cfg, print)
figures.write_checks(out)
print("written", p, "| lettering:", "; ".join(problems) or "no problems")
