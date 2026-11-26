"""Build the illustrated report on the plate models from finished runs and comparisons.

Usage, from the plate_model_QC folder:
    python notes/reports/build_assessment_report.py <results root> <run tag> <comparison suffix> <output folder>
<run tag> is the name of the run folder inside every model folder (a glob pattern is allowed),
<comparison suffix> the ending of the folders under <results root>/compare (notes/reports/compare_groups.sh, groups 1-10).
e.g. python notes/reports/build_assessment_report.py results full full_v0.7.2 results/reports/plate_model_assessment_full_v0.7.2
     python notes/reports/build_assessment_report.py results "pilot_*_v0.7.0" pilot_v0.7.0 results/reports/plate_model_assessment_pilot_v0.7.0
"""
import glob, json, shutil, sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from plateqc import figures, report, __version__

root, runtag, suffix, out = Path(sys.argv[1]), sys.argv[2], sys.argv[3], Path(sys.argv[4])
FULL = ["Cao2024", "Muller2025", "Zahirovic2022", "Corcho2026", "Tomopac2", "Li2023", "Domeier2014"]
ROT = ["ScoteseWright2018", "Scotese2016", "TorsvikCocks2017", "Wu2024"]
COL = dict(zip(FULL + ROT, ["#000000", "#D55E00", "#E69F00", "#AA4499", "#44AA99", "#999999", "#0072B2", "#009E73", "#CC79A7", "#882255", "#999933"]))
def run(name):
    return sorted(glob.glob(str(root / name / runtag)))[-1]
def load(name):
    d = Path(run(name)); return dict(q=pd.read_csv(d / "quality.csv"), c=pd.read_csv(d / "criteria.csv"), m=json.loads((d / "run_manifest.json").read_text()), d=d,
                                     r=pd.read_csv(d / "recommendations.csv") if (d / "recommendations.csv").exists() else pd.DataFrame())
R = {n: load(n) for n in FULL + ROT}
import yaml
for n in FULL + ROT:                        # the colour set in the model file wins
    COL[n] = (yaml.safe_load((R[n]["d"] / "run_config.yaml").read_text()).get("model") or {}).get("colour") or COL[n]
RC = {n: load(n + "_continents") for n in FULL if glob.glob(str(root / (n + "_continents") / runtag))}   # the full-plate models also run without their plate boundaries
cfg = {"figures": {"format": ["png"], "dpi": 300, "width_mm": 180, "min_font_pt": 8, "font_pt": 8}}
figures.style(cfg)
stage = out.parent / (".staging_" + out.name)
if stage.exists(): report._retire(stage, out.parent)
(stage / "figures").mkdir(parents=True)
checks = []
def save(fig, name):
    p, problems = figures._save(fig, stage / "figures", name, cfg, print); checks.extend(f"{name}: {x}" for x in problems); return p
w = 180 / 25.4
# Figure 1: quality factor through time
fig, axes = plt.subplots(2, 1, figsize=(w, 0.72 * w), gridspec_kw=dict(hspace=0.3, left=0.085, right=0.985, top=0.985, bottom=0.085))
for ax, group, src, k in ((axes[0], FULL, R, 0), (axes[1], list(RC) + ROT, {**RC, **{n: R[n] for n in ROT}}, 1)):
    for n in group:
        q = src[n]["q"]; ax.plot(q["time"], q["Q"], color=COL[n], lw=1.0, label=n)
    ax.set_xlim(2000, 0); ax.set_ylim(0.55 if k == 0 else 0.8, 1.09 if k == 0 else 1.06); ax.set_ylabel("Quality factor Q"); ax.set_xlabel("Age (Ma)")
    ax.legend(loc="upper center", ncol=5, frameon=False, handlelength=1.3, columnspacing=1.0); figures._letter(ax, k)
f1 = save(fig, "quality_through_time")
# Figure 2: mean score of every criterion in every run
names = FULL + ROT
crits = [c for c in R["Muller2025"]["c"]["criterion"]]
M = np.full((len(crits), len(names)), np.nan)
for j, n in enumerate(names):
    q, c = R[n]["q"], R[n]["c"].set_index("criterion")
    for i, cr in enumerate(crits):
        if f"s_{cr}" in q and cr in c.index and c.loc[cr, "weight"] > 0: M[i, j] = np.nanmean(q[f"s_{cr}"])
fig, ax = plt.subplots(figsize=(w, 0.76 * w), gridspec_kw=dict(left=0.24, right=0.9, top=0.765, bottom=0.03))
im = ax.imshow(M, cmap="RdYlBu", vmin=0.4, vmax=1.0, aspect="auto")
ax.set_xticks(range(len(names))); ax.set_xticklabels(names, rotation=90, ha="center"); ax.xaxis.tick_top()
ax.set_yticks(range(len(crits))); ax.set_yticklabels([f"{figures.LABELS.get(c, c)} ({r:g})" for c, r in zip(crits, R["Muller2025"]["c"]["rank"])])
for i in range(len(crits)):
    for j in range(len(names)):
        if np.isfinite(M[i, j]): ax.text(j, i, f"{M[i, j]:.2f}", ha="center", va="center", fontsize=8, color="w" if (M[i, j] > 0.93 or M[i, j] < 0.5) else "k")
cax = fig.add_axes([0.915, 0.03, 0.014, 0.735]); fig.colorbar(im, cax=cax).set_label("Mean score")
f2 = save(fig, "criterion_scores_by_model")
figs = {}
copied = []                  # check rows of the figures copied in from the runs and comparisons
for key, folder in (("phan", "1_continents_0-540Ma"), ("neo", "4_continents_541-1800Ma"), ("full", "5_fullplate_0-410Ma"), ("lp", "6_fullplate_250-410Ma"),
                    ("prot", "9_fullplate_541-1800Ma"), ("meso", "10_fullplate_0-250Ma"), ("line", "Muller2025_vs_Cao2024")):
    src = root / "compare" / f"{folder}_{suffix}" / "figures" / "comparison.png"; figs[key] = stage / "figures" / f"comparison_{key}.png"; shutil.copy(src, figs[key])
    copied.append(dict(figures.read_check(src) or {"problems": "no check row in the source folder"}, figure=figs[key].stem))
for key, model, name in (("lat", "Li2023", "criterion_paleolatitude"), ("arc", "Domeier2014", "criterion_arc_magmatism"), ("maps", "Cao2024", "worst_times_maps")):
    figs[key] = stage / "figures" / f"{model}_{name}.png"; shutil.copy(R[model]["d"] / "figures" / f"{name}.png", figs[key])
    copied.append(dict(figures.read_check(R[model]["d"] / "figures" / f"{name}.png") or {"problems": "no check row in the source folder"}, figure=figs[key].stem))
def ctab(folder):
    t = pd.read_csv(root / "compare" / f"{folder}_{suffix}" / "compare_criteria.csv"); q = pd.read_csv(root / "compare" / f"{folder}_{suffix}" / "compare_quality.csv")
    t["criterion"] = [figures.LABELS.get(c, c) for c in t["criterion"]]; t = t.drop(columns=["rank"]).rename(columns={"criterion": "Criterion", "weight": "Weight"})
    last = {"Criterion": "Quality factor Q", "Weight": ""}; last.update({c: q[c].mean() for c in q.columns[1:]})
    t = pd.concat([t, pd.DataFrame([last])], ignore_index=True)
    for c in t.columns[1:]: t[c] = [f"{v:.3f}" if isinstance(v, (float, np.floating)) else v for v in t[c]]
    return t.rename(columns=lambda c: c.replace("_continents", ""))
models = pd.DataFrame([{"Model": n, "Kind": "full-plate" if n in FULL else "continents only", "Frame": R[n]["m"]["info"].get("frame", "") if False else "", "Range (Ma)": f"{R[n]['q']['time'].max():g}-{R[n]['q']['time'].min():g}",
                        "Criteria scored": int((R[n]["c"]["weight"] > 0).sum()), "Mean Q": f"{R[n]['m']['mean_Q']:.3f}", "Lowest window": f"{R[n]['m']['min_Q']:.2f} at {R[n]['m']['min_Q_time']:g} Ma"} for n in names]).drop(columns="Frame")
rec = []
for n in names:
    for r in R[n]["r"].head(3).itertuples():
        rec.append({"Model": n, "Share of loss (%)": "" if not np.isfinite(r.share_pct) else f"{r.share_pct:.1f}", "What to do": r.action})
# ---- the analysis beyond the comparison groups: quality by era, internal against observational, where it is lost ----
ERAS = [(0, 66, "66-0"), (66, 252, "252-66"), (252, 410, "410-252"), (410, 540, "540-410"), (540, 1000, "1000-540"), (1000, 2001, "2000-1000")]
OBS = ["paleolatitude", "declination", "climate_lithology", "arc_magmatism", "arc_zircon", "detrital_zircon", "metamorphism", "ophiolites",
       "seafloor_spreading", "hotspot_tracks"]
def era_mean(q, col, lo, hi):
    s = q[(q["time"] >= lo) & (q["time"] < hi)]
    return np.nan if len(s) < 0.5 * (min(hi, 1800) - lo) else float(s[col].mean())   # Cao2024 and Muller2025 end at 1800 Ma
def era_table(col):
    rows = []
    for n in names:
        row = {"Model": n}
        row.update({lab + " Ma": (lambda v: "" if not np.isfinite(v) else f"{v:.3f}")(era_mean(R[n]["q"], col, lo, hi)) for lo, hi, lab in ERAS})
        rows.append(row)
    return pd.DataFrame(rows)
intdata = pd.DataFrame([{"Model": n, "Q": f"{R[n]['q']['Q'].mean():.3f}", "Internal criteria": f"{R[n]['q']['Q_internal'].mean():.3f}",
                         "Observational criteria": f"{R[n]['q']['Q_data'].mean():.3f}", "Weight active": f"{R[n]['q']['coverage'].mean():.2f}",
                         "Std. dev. of Q": f"{R[n]['q']['Q'].std():.3f}", "Times with Q below 0.9 (%)": f"{100 * (R[n]['q']['Q'] < 0.9).mean():.0f}"} for n in names])
share = {}
for n in names:
    L = R[n]["q"][[c for c in R[n]["q"].columns if c.startswith("loss_")]].mean()
    share[n] = 100 * L / L.sum()
share = pd.DataFrame(share).fillna(0.0).rename(index=lambda c: c[5:])
share = share[share.max(axis=1) >= 1.0]
share = share.loc[share.mean(axis=1).sort_values(ascending=False).index]
losstab = share.round(1).astype(str).reset_index().rename(columns={"index": "Criterion"})
losstab["Criterion"] = [figures.LABELS.get(c, c) for c in losstab["Criterion"]]
GROUPS = [("1_continents_0-540Ma", "Continents, 540-0 Ma"), ("8_continents_0-410Ma", "Continents, 410-0 Ma"), ("2_continents_250-410Ma", "Continents, 410-250 Ma"),
          ("4_continents_541-1800Ma", "Continents, 1800-541 Ma"), ("5_fullplate_0-410Ma", "Full-plate, 410-0 Ma"), ("10_fullplate_0-250Ma", "Full-plate, 250-0 Ma"),
          ("6_fullplate_250-410Ma", "Full-plate, 410-250 Ma"), ("9_fullplate_541-1800Ma", "Full-plate, 1800-541 Ma")]
pairs = []
for folder, label in GROUPS:
    q = pd.read_csv(root / "compare" / f"{folder}_{suffix}" / "compare_quality.csv")
    order = q[q.columns[1:]].mean().sort_values(ascending=False)
    for o in order.index[1:]:
        d = q[order.index[0]] - q[o]
        pairs.append({"Group": label, "Leading model": order.index[0].replace("_continents", ""), "Compared with": o.replace("_continents", ""),
                      "Mean difference in Q": f"{d.mean():+.4f}", "Std. dev.": f"{d.std():.4f}", "Times ahead (%)": f"{100 * (d > 0).mean():.0f}", "Times behind (%)": f"{100 * (d < 0).mean():.0f}"})
pairs = pd.DataFrame(pairs)
def weightings(folder):
    c = pd.read_csv(root / "compare" / f"{folder}_{suffix}" / "compare_criteria.csv").set_index("criterion")
    q = pd.read_csv(root / "compare" / f"{folder}_{suffix}" / "compare_quality.csv")
    m = list(q.columns[1:]); s, wgt = c[m], c["weight"]
    wi = wgt.where(~wgt.index.isin(OBS), 0.0); wd = wgt - wi
    t = pd.DataFrame({"As scored (rank weights, per window)": q[m].mean(), "Equal weights": s.mean(), "Internal criteria only": s.mul(wi, axis=0).sum() / wi.sum(),
                      "Observational criteria only": s.mul(wd, axis=0).sum() / wd.sum()})
    t = t.sort_values(t.columns[0], ascending=False)
    t.insert(0, "Model", [x.replace("_continents", "") for x in t.index])
    for col in t.columns[1:]: t[col] = [f"{v:.3f}" for v in t[col]]
    return t.reset_index(drop=True)
EXTRA = {"eras": era_table("Q"), "intdata": intdata, "loss": losstab, "pairs": pairs, "w1": weightings("1_continents_0-540Ma"), "w6": weightings("6_fullplate_250-410Ma")}
# Figure: internal and observational quality by era
fig, axes = plt.subplots(1, 2, figsize=(w, 0.5 * w), gridspec_kw=dict(wspace=0.24, left=0.075, right=0.985, top=0.83, bottom=0.27))
for k, (ax, col, lab) in enumerate(zip(axes, ("Q_internal", "Q_data"), ("Internal criteria", "Observational criteria"))):
    for n in names:
        y = [era_mean(R[n]["q"], col, lo, hi) for lo, hi, _ in ERAS]
        ax.plot(range(len(ERAS)), y, "-o", color=COL[n], lw=1.0, ms=3, label=n)
    ax.set_xticks(range(len(ERAS))); ax.set_xticklabels([e[2] for e in ERAS], rotation=45, ha="right", rotation_mode="anchor"); ax.set_xlabel("Interval (Ma)"); ax.set_ylabel(f"Mean quality, {lab.lower()}")
    figures._letter(ax, k)
fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(0.53, 0.995), ncol=5, frameon=False, handlelength=1.3, columnspacing=1.0)
figs["era"] = save(fig, "quality_by_era")
# Figure: where each model loses its quality
fig, ax = plt.subplots(figsize=(w, 0.5 * w), gridspec_kw=dict(left=0.19, right=0.72, top=0.985, bottom=0.11))
left = np.zeros(len(names)); full = pd.DataFrame({n: 100 * (lambda L: L / L.sum())(R[n]["q"][[c for c in R[n]["q"].columns if c.startswith("loss_")]].mean()) for n in names}).fillna(0.0).rename(index=lambda c: c[5:])
for c in list(share.index) + ["other"]:
    v = full.loc[c].values if c != "other" else 100.0 - full.loc[share.index].sum().values
    ax.barh(range(len(names)), v, left=left, color=figures.COLOURS.get(c, "#BBBBBB"), edgecolor="white", linewidth=0.3, label=figures.LABELS.get(c, "Other criteria"))
    left += v
ax.set_yticks(range(len(names))); ax.set_yticklabels(names); ax.invert_yaxis(); ax.set_xlim(0, 100); ax.set_xlabel("Share of the quality lost by the model (%)")
ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False, handlelength=1.0)
figs["loss"] = save(fig, "loss_by_criterion")
TEXT = json.loads(Path(__file__).with_name("assessment_text.json").read_text())
B = [("h1", TEXT["title"]), ("p", TEXT["byline"].format(v=__version__))]
J = [dict(type="h1", text=TEXT["title"]), dict(type="byline", text=TEXT["byline"].format(v=__version__))]   # the same blocks for other formats
ntab = nfig = 0
for sec in TEXT["sections"]:
    B.append(("h2", sec["heading"])); J.append(dict(type="h2", text=sec["heading"]))
    for item in sec["body"]:
        if item.startswith("@table:"):                       # @table:<key>:<caption>
            _, key, cap = (item.split(":", 2) + [""])[:3]; ntab += 1
            tab = models if key == "models" else pd.DataFrame(rec) if key == "rec" else EXTRA[key] if key in EXTRA else ctab(key)
            if cap: B.append(("p", f"Table {ntab}. {cap}"))
            B.append(("table", tab))
            J.append(dict(type="table", number=ntab, caption=cap, key=key, columns=[str(c) for c in tab.columns], rows=[[str(v) for v in r] for r in tab.values]))
        elif item.startswith("@fig:"):
            _, key, cap = item.split(":", 2); path = {"f1": f1, "f2": f2}.get(key, figs.get(key)); nfig += 1
            B.append(("fig", path, cap)); J.append(dict(type="fig", number=nfig, file="figures/" + Path(path).name, caption=cap))
        else:
            B.append(("p", item)); J.append(dict(type="ref" if sec["heading"] == "References" else "p", text=item))
if checks: B.append(("p", "Figure lettering checks reported: " + "; ".join(checks) + "."))
figures.write_checks(stage / "figures", copied)
(stage / "report_blocks.json").write_text(json.dumps(J, indent=1, ensure_ascii=False))   # input of notes/reports/build_docx.js
report.render_markdown(B, stage); report.render_html(B, stage, TEXT["title"]); report.publish(stage, out, print); print("written", out, "| lettering:", checks)
