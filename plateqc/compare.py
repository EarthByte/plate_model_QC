"""Several runs side by side, on the criteria and times they have in common.

The quality factor of a run is a mean over the criteria that could be scored
for that model, so two runs are comparable only on the same criteria, over
the same times and with the same settings. `compare` reads finished runs,
keeps the criteria scored in all of them and the times evaluated in all of
them, derives the weights of this common set from the ranks, and recomputes
the quality factor of every run on that basis. Nothing is evaluated again:
the scores come from the tables of the runs.

Typical uses: a model before and after a change, the same plate motions in
two reference frames, or models by different authors.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from . import __version__, figures, report, scoring
from .config import PROJECT_ROOT

_LINE_COLOURS = ["#000000", "#D55E00", "#0072B2", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#999999"]


def load_run(folder):
    """Tables of a finished run that a comparison needs: criteria, scores, quality, episodes, settings."""
    folder = Path(folder).expanduser().resolve()
    for name in ("criteria.csv", "metrics.csv", "quality.csv", "run_config.yaml", "run_manifest.json"):
        if not (folder / name).exists():
            raise FileNotFoundError(f"{folder} is not the folder of a finished run: {name} is missing")
    metrics = pd.read_csv(folder / "metrics.csv", low_memory=False)
    series = metrics[metrics["metric"].isin(["score", "n"])].pivot_table(
        index=["time", "criterion"], columns="metric", values="value", aggfunc="first").reset_index()
    series[["score", "n"]] = series[["score", "n"]].apply(pd.to_numeric, errors="coerce")
    ep = folder / "episodes.csv"
    return dict(folder=folder, tag=folder.name, criteria=pd.read_csv(folder / "criteria.csv"), series=series,
                quality=pd.read_csv(folder / "quality.csv"),
                episodes=pd.read_csv(ep) if ep.exists() and ep.stat().st_size > 1 else pd.DataFrame(),
                cfg=yaml.safe_load((folder / "run_config.yaml").read_text()),
                manifest=json.loads((folder / "run_manifest.json").read_text()))


def _labels(runs):
    """One short name per run: the model, with the tag where a model occurs more than once."""
    models = [r["manifest"]["model"] for r in runs]
    return [m if models.count(m) == 1 else f"{m} ({r['tag']})" for m, r in zip(models, runs)]


def _colours(runs):
    """One line colour per run.

    A run keeps the colour that its model file sets (`model: colour:`), so a
    model looks the same in every comparison; runs without one, and a second
    run of the same colour, take the next free colour of the default series."""
    out, used = [], set()
    for r in runs:
        c = (r["cfg"].get("model") or {}).get("colour")
        c = str(c).lower() if c else None
        out.append(c if c and c not in used else None)
        used.add(c)
    free = [c for c in _LINE_COLOURS if c.lower() not in used]
    for k, c in enumerate(out):
        if c is None:
            out[k] = free.pop(0) if free else _LINE_COLOURS[k % len(_LINE_COLOURS)]
    return out


def _explicit_weights(run):
    """Weights set explicitly (`weight:`) in the configuration a run was made with."""
    crit = (run.get("cfg") or {}).get("criteria") or {}
    return {c: float(v["weight"]) for c, v in crit.items() if isinstance(v, dict) and v.get("weight") is not None}


def common_basis(runs, weighting=None):
    """Criteria scored in every run, with ranks and weights for this set, and the times shared by all.

    A criterion counts as scored in a run if it carries weight there. Ranks, and any weight set
    explicitly, are taken from the first run; the weights are the rank-order-centroid weights of the
    common set, with `weighting` (scoring.parse_weighting) applied on top."""
    scored = [set(r["criteria"].loc[r["criteria"]["weight"] > 0, "criterion"]) for r in runs]
    common = set.intersection(*scored)
    first = runs[0]["criteria"]
    crit = first[first["criterion"].isin(common)][["criterion", "rank", "data"]].copy()
    crit["scored"] = True
    crit = scoring.apply_weighting(crit, weighting, _explicit_weights(runs[0]))
    times = set(np.round(runs[0]["quality"]["time"].values, 6))
    for r in runs[1:]:
        times &= set(np.round(r["quality"]["time"].values, 6))
    return crit, np.array(sorted(times)), scored


def compare(folders, out=None, log=print, weighting=None):
    """Compare finished runs and write the comparison into `out`; returns the folder.

    Written: `compare_criteria.csv` (mean windowed score of every common
    criterion per run), `compare_quality.csv` (quality factor on the common
    basis through time per run), a figure, and `report.md` / `report.html`."""
    if len(folders) < 2:
        raise ValueError("a comparison needs at least two runs")
    runs = [load_run(f) for f in folders]
    labels = _labels(runs)
    crit, times, scored = common_basis(runs, weighting)
    if not len(crit) or len(times) < 2:
        raise ValueError("the runs share no scored criterion or fewer than two evaluated times")
    cfg = runs[0]["cfg"]
    cfg["_project_root"] = str(PROJECT_ROOT)
    notes = []
    for lab, r in zip(labels[1:], runs[1:]):
        for key in ("window_myr",):
            if r["cfg"][key] != cfg[key]:
                notes.append(f"{lab} was run with {key} = {r['cfg'][key]}, {labels[0]} with {cfg[key]}; "
                             f"the comparison uses {cfg[key]}.")
        if r["cfg"]["time"]["step"] != cfg["time"]["step"]:
            notes.append(f"{lab} was run at steps of {r['cfg']['time']['step']:g} Myr, {labels[0]} at "
                         f"{cfg['time']['step']:g} Myr; only the times evaluated in both are compared.")
    step = float(np.median(np.diff(times)))
    cfg = dict(cfg, time=dict(cfg["time"], step=step))
    quality, rows = {}, []
    for lab, r in zip(labels, runs):
        s = r["series"][r["series"]["criterion"].isin(crit["criterion"])
                        & r["series"]["time"].round(6).isin(times)]
        quality[lab] = scoring.windowed_quality(s, crit, cfg, times)
    for c in crit.itertuples():
        row = {"criterion": c.criterion, "rank": c.rank, "weight": c.weight}
        for lab in labels:
            row[lab] = float(np.nanmean(quality[lab][f"s_{c.criterion}"]))
        rows.append(row)
    table = pd.DataFrame(rows)
    qt = pd.DataFrame({"time": times, **{lab: quality[lab]["Q"].values for lab in labels}})

    if out is None:
        out = PROJECT_ROOT / "results" / "compare" / "_vs_".join(
            lab.replace(" ", "_").replace("(", "").replace(")", "") for lab in labels)
    out = Path(out).expanduser().resolve()
    stage = out.parent / f".staging_{out.name}"
    if stage.exists():
        report._retire(stage, out.parent)
    (stage / "figures").mkdir(parents=True)
    table.round(4).to_csv(stage / "compare_criteria.csv", index=False)
    qt.round(5).to_csv(stage / "compare_quality.csv", index=False)
    if "png" not in cfg["figures"]["format"]:
        cfg["figures"]["format"] = ["png"] + list(cfg["figures"]["format"])
    figures.style(cfg)
    fig, problems = comparison_figure(qt, table, labels, cfg, stage / "figures", log, colours=_colours(runs))
    figures.write_checks(stage / "figures")

    B = [("h1", "Comparison of plate model assessments: " + ", ".join(labels)),
         ("p", f"plateqc {__version__}. The runs are compared on the {len(crit)} criteria scored in all of "
               f"them and on the {len(times)} times evaluated in all of them ({times.max():g}-{times.min():g} "
               f"Ma, {step:g} Myr apart). The weights of the criteria follow from their ranks within this "
               f"common set, and the quality factor of every run is recomputed on that basis, so the numbers "
               f"below differ from those in the reports of the single runs.")]
    if weighting:
        B.append(("p", "Weighting chosen for this comparison: " + "; ".join(
            f"{figures.LABELS.get(c, c)} " + ", ".join(f"{k} {v:g}" for k, v in w.items())
            for c, w in weighting.items()) + "."))
    for note in notes:
        B.append(("p", note))
    rows = []
    for lab, r, sc in zip(labels, runs, scored):
        q = quality[lab]
        k = int(q["Q"].idxmin())
        rows.append({"Run": lab, "Folder": f"{r['folder'].parent.name}/{r['tag']}",
                     "plateqc": r["manifest"]["plateqc"],
                     "Q, common basis": f"{q['Q'].mean():.3f}",
                     "Lowest window": f"{q['Q'].iloc[k]:.3f} at {q['time'].iloc[k]:g} Ma",
                     "Q of the run itself": f"{r['manifest']['mean_Q']:.3f}",
                     "Scored there but not compared": ", ".join(
                         figures.LABELS.get(c, c) for c in sorted(sc - set(crit["criterion"]))) or "none"})
    B.append(("table", pd.DataFrame(rows)))
    B.append(("fig", fig, "(a) Quality factor on the common basis through time. (b) Mean score of each common "
                          "criterion over the compared times; the criteria are ordered by rank."))
    B.append(("h2", "Criterion by criterion"))
    t = table.copy()
    t["criterion"] = [figures.LABELS.get(c, c) for c in t["criterion"]]
    t["rank"] = t["rank"].map("{:g}".format)
    t["weight"] = t["weight"].map("{:.3f}".format)
    for lab in labels:
        t[lab] = t[lab].map("{:.3f}".format)
    B.append(("table", t.rename(columns={"criterion": "Criterion", "rank": "Rank", "weight": "Weight"})))
    B.append(("p", "Each entry is the mean of the moving-window score over the compared times. A criterion "
                   "that rests on observations has no score where a run has no data in the window; such "
                   "windows are left out of its mean."))
    B.append(("h2", "Largest shortcomings of each run within the comparison"))
    for lab, r in zip(labels, runs):
        e = r["episodes"]
        if not len(e):
            continue
        e = e[e["criterion"].isin(crit["criterion"]) & (e["t_young"] <= times.max()) & (e["t_old"] >= times.min())]
        rows = [{"Time (Ma)": report._span(x), "Criterion": figures.LABELS.get(x["criterion"], x["criterion"]),
                 "Where": scoring.who(x), "What": str(x.get("detail") or "")}
                for x in e.sort_values("score", ascending=False).head(6).to_dict("records")]
        B.append(("h3", lab))
        B.append(("table", pd.DataFrame(rows)))
    if problems:
        B.append(("p", "Figure lettering checks reported: " + "; ".join(problems) + "."))
    report.render_markdown(B, stage)
    report.render_html(B, stage, "Comparison: " + ", ".join(labels))
    report.publish(stage, out, log)
    log(f"comparison written to {out}")
    return out


def reweight(folder, weighting=None, out=None, log=print):
    """The quality factor of a finished run under another weighting of its criteria; returns the folder.

    Nothing is evaluated again: the scores of every criterion at every time come from the run's
    metrics.csv, and the moving-window quality factor is recomputed with the weights that follow from
    `weighting` (scoring.parse_weighting) on top of the run's own ranks and explicit weights. Written:
    `criteria.csv` (rank and weight as run and as reweighted), `quality.csv` (Q as run and as
    reweighted through time) and `report.md` / `report.html`. The default folder is
    <run folder>_reweighted beside the run."""
    run = load_run(folder)
    tab = run["criteria"]
    base = tab[tab["weight"] > 0][["criterion", "rank", "data", "weight"]].rename(columns={"weight": "weight_run"})
    crit = scoring.apply_weighting(base[["criterion", "rank", "data"]].assign(scored=True), weighting,
                                   _explicit_weights(run))
    crit = crit.merge(base[["criterion", "weight_run"]], on="criterion")
    cfg = dict(run["cfg"], _project_root=str(PROJECT_ROOT))
    times = np.asarray(run["quality"]["time"].values, dtype=float)
    s = run["series"][run["series"]["criterion"].isin(crit["criterion"])]
    q = scoring.windowed_quality(s, crit, cfg, times)
    qt = pd.DataFrame({"time": times, "Q_run": run["quality"]["Q"].values, "Q": q["Q"].values})
    out = Path(out).expanduser().resolve() if out else run["folder"].parent / f"{run['tag']}_reweighted"
    stage = out.parent / f".staging_{out.name}"
    if stage.exists():
        report._retire(stage, out.parent)
    stage.mkdir(parents=True)
    crit[["criterion", "rank", "data", "weight_run", "weight"]].round(4).to_csv(stage / "criteria.csv", index=False)
    qt.round(5).to_csv(stage / "quality.csv", index=False)
    t = crit[["criterion", "rank", "weight_run", "weight"]].copy()
    t["criterion"] = [figures.LABELS.get(c, c) for c in t["criterion"]]
    t["rank"] = t["rank"].map("{:g}".format)
    for c in ("weight_run", "weight"):
        t[c] = t[c].map("{:.3f}".format)
    B = [("h1", f"{run['manifest']['model']}: the quality factor under another weighting"),
         ("p", f"plateqc {__version__}, from the run {run['folder'].parent.name}/{run['tag']} (plateqc "
               f"{run['manifest']['plateqc']}). Nothing was evaluated again. Mean quality factor as run "
               f"{np.nanmean(qt['Q_run']):.4f}, as reweighted {np.nanmean(qt['Q']):.4f}."),
         ("table", t.rename(columns={"criterion": "Criterion", "rank": "Rank", "weight_run": "Weight as run",
                                     "weight": "Weight now"}))]
    report.render_markdown(B, stage)
    report.render_html(B, stage, f"Reweighted: {run['manifest']['model']}")
    report.publish(stage, out, log)
    log(f"mean Q {np.nanmean(qt['Q_run']):.4f} as run, {np.nanmean(qt['Q']):.4f} reweighted; written to {out}")
    return out


def comparison_figure(qt, table, labels, cfg, outdir, log=print, colours=None):
    """Figure of a comparison: (a) quality factor of every run through time on the common basis,
    (b) mean score of every common criterion per run. `colours` gives one colour per run."""
    colours = colours or [_LINE_COLOURS[k % len(_LINE_COLOURS)] for k in range(len(labels))]
    import matplotlib.pyplot as plt
    w = cfg["figures"]["width_mm"] * figures.MM
    n = len(table)
    fig, axes = plt.subplots(2, 1, figsize=(w, 0.34 * w + 0.045 * w * n + 0.1 * w),
                             gridspec_kw=dict(height_ratios=[0.34, 0.045 * n], hspace=0.32, left=0.24,
                                              right=0.97, top=0.985,
                                              bottom=0.075 / (0.34 + 0.045 * n + 0.1)))
    ax = axes[0]
    for k, lab in enumerate(labels):
        ax.plot(qt["time"], qt[lab], color=colours[k], lw=1.1, label=lab)
    ax.set_xlim(qt["time"].max(), qt["time"].min())
    lo = float(np.nanmin(qt[labels].values))
    ax.set_ylim(max(0.0, lo - 0.25 * (1 - lo) - 0.02), 1.0 + 0.3 * (1 - lo) + 0.02)
    ax.set_xlabel("Age (Ma)")
    ax.set_ylabel("Quality factor Q")
    ax.legend(loc="upper center", ncol=min(len(labels), 3), frameon=False, handlelength=1.4,
              columnspacing=1.2)
    figures._letter(ax, 0)
    ax = axes[1]
    y = np.arange(n)
    h = 0.8 / len(labels)
    for k, lab in enumerate(labels):
        ax.barh(y + (k - (len(labels) - 1) / 2) * h, table[lab].values, height=h,
                color=colours[k], lw=0)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{figures.LABELS.get(c, c)} ({r:g})" for c, r in zip(table["criterion"], table["rank"])])
    ax.set_ylim(n - 0.4, -1.3)
    lo = float(np.nanmin(table[labels].values))
    ax.set_xlim(max(0.0, np.floor(10 * lo) / 10 - 0.1), 1.0)
    ax.set_xlabel("Mean score (rank in brackets)")
    figures._letter(ax, 1)
    return figures._save(fig, outdir, "comparison", cfg, log)
