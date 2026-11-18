"""Write the results of a run: tables, GPlates overlay, and the QC report."""
from __future__ import annotations

import base64
import datetime as _dt
import html
import json
import platform
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
import pygplates
import yaml

from . import __version__, figures, recommend, scoring
from .config import public_config, resolve_path

DESCRIPTIONS = {
    "topology": "Every point of the globe lies in exactly one plate polygon, every subduction zone has "
                "a polarity and every boundary has a plate on both sides.",
    "boundary_kinematics": "Ridges and rifts diverge, subduction zones converge, and transforms move "
                           "along strike; scored by boundary length.",
    "paleolatitude": "Paleolatitude of paleomagnetic sampling sites predicted by the model against the "
                     "paleolatitude given by the pole, beyond the pole's A95.",
    "declination": "Orientation of a plate against the declinations of its paleomagnetic sites: the mean angle "
                   "between the model's north and the north the poles give, for every plate and time step with "
                   "enough sites that agree among themselves, beyond the uncertainty of a declination.",
    "plate_speed": "RMS plate speeds against the tectonic speed limits of Zahirovic et al. (2015) for "
                   "continental and oceanic plates; scored by plate area.",
    "boundary_rates": "Spreading and convergence rates below a plausible maximum; scored by boundary length.",
    "arc_magmatism": "Arc-type magmatic rocks lie on the overriding plate within reach of a subduction "
                     "zone at the time they crystallised.",
    "net_rotation": "Net rotation of the lithosphere relative to the mantle stays small.",
    "trench_migration": "Trenches advance or retreat slowly.",
    "driving_forces": "Each plate moves in the direction in which the slabs attached to it pull, as the "
                      "balance of slab pull and mantle drag requires (Clennett et al., 2023); scored by "
                      "trench length, relative to the level of the last 20 Myr.",
    "arc_zircon": "Igneous zircon ages lie within reach of a subduction zone at the time of crystallisation.",
    "metamorphism": "Low T/P metamorphic rocks lie near a subduction zone and intermediate T/P rocks near "
                    "a convergent boundary at the time of metamorphism.",
    "kinematic_continuity": "The velocity of each plate changes little between successive stages, after "
                            "the change common to all plates (a jump of the reference frame) is removed; "
                            "scored by plate area.",
    "climate_lithology": "Evaporites and calcretes, glacial deposits, bauxites and laterites, and carbonate "
                         "platforms lie in the latitude belt of their climate at some time within their "
                         "stratigraphic interval.",
    "ophiolites": "Ophiolites lie within reach of a convergent boundary at their age.",
    "detrital_zircon": "Sediments in which many zircons are little older than the sediment itself were "
                       "deposited near a magmatic arc and lie within reach of a subduction zone at that time.",
    "seafloor_spreading": "Isochrons of the same age on the two plates of a spreading system coincide when "
                          "both are reconstructed to that age.",
    "hotspot_tracks": "Volcanic chains and flood basalts lie close to the hot spot that built them at the "
                      "time they erupted, within the distance the hot spot itself may have moved since.",
    "crust_on_plate": "Continental crust moves with the rigid plate whose polygon it lies in, read over the "
                      "stages before and after each time; scored by continental area.",
    "continental_overlap": "Continental blocks of different plates do not occupy the same place, beyond the "
                           "overlap that tight fits of stretched margins produce; scored by continental area.",
}


# ------------------------------------------------------------------------- output dir
def prepare_output(cfg, tag):
    """Staging directory for a run and the final directory it will be moved to."""
    root = resolve_path(cfg, cfg["output"]["root"]) / cfg["model"]["name"]
    final = root / tag
    stage = root / f".staging_{tag}"
    if stage.exists():
        _retire(stage, root)
    (stage / "figures").mkdir(parents=True)
    return stage, final


def _retire(path, root):
    """Move `path` into to_delete/ (nothing is ever deleted by the workflow)."""
    bin_dir = root.parent / "to_delete"
    bin_dir.mkdir(parents=True, exist_ok=True)
    stamp = _dt.datetime.now().strftime("%Y%m%d_%H%M%S")
    target = bin_dir / f"{root.name}_{path.name.lstrip('.')}_{stamp}"
    shutil.move(str(path), str(target))
    return target


def publish(stage, final, log=print):
    """Replace the previous run of the same tag only once the new one is complete."""
    if final.exists():
        moved = _retire(final, final.parent)
        log(f"  previous results moved to {moved}")
    shutil.move(str(stage), str(final))
    return final


# ----------------------------------------------------------------------------- tables
def write_tables(res, cfg, out):
    """Write every table of a run as CSV into `out`; docs/OUTPUTS.md lists the columns."""
    res["criteria"].to_csv(out / "criteria.csv", index=False)
    res["quality"].round(5).to_csv(out / "quality.csv", index=False)
    res["metrics"].to_csv(out / "metrics.csv", index=False)
    res["issues"].round(6).to_csv(out / "issues.csv.gz", index=False)
    res["episodes"].round(6).to_csv(out / "episodes.csv", index=False)
    if len(res["events"]):
        res["events"].round(4).to_csv(out / "diagnostic_events.csv.gz", index=False)
        res["event_episodes"].round(4).to_csv(out / "diagnostic_episodes.csv", index=False)
    if len(res["failures"]):
        res["failures"].to_csv(out / "failed_times.csv", index=False)
    for name, tab in res.get("paleomag", {}).items():
        if len(tab):
            tab.round(3).to_csv(out / f"paleomag_{name}.csv", index=False)
    for name, tab in res.get("mantle", {}).items():
        if len(tab):
            tab.round(4).to_csv(out / f"{name}.csv", index=False)
    rec = recommend.recommendations(res, cfg)
    if len(rec):
        rec.round(2).to_csv(out / "recommendations.csv", index=False)
    for name, tab in res["tables"].items():
        if len(tab):
            drop = [c for c in ("x", "y", "z", "in_range", "tol", "rsx", "rsy", "rsz", "rpx", "rpy", "rpz",
                                "ring")
                    if c in tab]
            tab.drop(columns=drop).round(4).to_csv(out / f"data_{name}.csv.gz", index=False)


def write_gplates_overlay(res, cfg, out, max_per_time=25):
    """Largest issues of every time as point features that GPlates shows only at that time."""
    issues = res["issues"]
    if not len(issues):
        return None
    step = float(cfg["time"]["step"])
    anchor = res["model"].anchor
    top = (issues[issues["qloss"] > 0].sort_values("qloss", ascending=False)
           .groupby("time").head(max_per_time))
    feats = []
    for r in top.itertuples():
        if not (np.isfinite(r.lon) and np.isfinite(r.lat)):
            continue
        f = pygplates.Feature()
        f.set_geometry(pygplates.PointOnSphere(float(r.lat), float(r.lon)))
        f.set_name(f"{r.criterion}: {r.detail}")
        f.set_valid_time(r.time + step / 2, max(r.time - step / 2, 0.0) if r.time > 0 else -step / 2)
        f.set_reconstruction_plate_id(anchor)
        f.set_shapefile_attributes({
            "criterion": str(r.criterion), "time": float(r.time), "q_loss": float(r.qloss),
            "value": float(r.value) if np.isfinite(r.value) else -999.0, "unit": str(r.unit),
            "plate_a": str(r.plate_a), "plate_b": str(r.plate_b), "region": str(r.region),
            "feature": str(r.feature)})
        feats.append(f)
    path = out / "issues_overlay.gpmlz"
    pygplates.FeatureCollection(feats).write(str(path))
    return path


# ----------------------------------------------------------------------------- report
def _span(r):
    """Time span of an episode as text."""
    return f"{r['t_old']:g}" if r["t_old"] == r["t_young"] else f"{r['t_old']:g}-{r['t_young']:g}"


def _what(r):
    """Description of an episode: its detail text and, where it adds information, the peak value."""
    v = r.get("value")
    s = str(r.get("detail") or "")
    if v is not None and np.isfinite(v) and str(r.get("unit") or "") and "km from" not in s:
        s += f" (peak {v:.3g} {r['unit']})"
    return s


def _episode_table(ep, total, n):
    """The `n` largest episodes as a table for the report."""
    rows = []
    for k, r in enumerate(ep.head(n).to_dict("records"), 1):
        rows.append({"#": k, "Criterion": figures.LABELS.get(r["criterion"], r["criterion"]),
                     "Time (Ma)": _span(r), "Where": scoring.who(r), "Feature": r["feature"],
                     "What": _what(r), "Share of loss (%)": f"{100 * r['score'] / total:.1f}"})
    return pd.DataFrame(rows)


def build_blocks(res, cfg, figs, checks):
    """The report as a list of blocks (headings, paragraphs, tables, figures) that the Markdown and
    HTML writers render."""
    q, crit, ep, issues = res["quality"], res["criteria"], res["episodes"], res["issues"]
    step = float(cfg["time"]["step"])
    name = cfg["model"]["name"]
    total = float(issues["qloss"].sum() * step) if len(issues) else 0.0
    total = total if total > 0 else 1.0
    B = []
    B.append(("h1", f"Plate model quality report: {name}"))
    B.append(("p", f"Evaluated {res['times'].min():g}-{res['times'].max():g} Ma every {step:g} Myr; quality "
                   f"factor in a {cfg['window_myr']:g} Myr moving window. Reference frame of the model: "
                   f"{res['model'].frame}. Generated {_dt.date.today().isoformat()} with plateqc {__version__}."))

    # ---- summary
    worst = q.loc[q["Q"].idxmin()]
    B.append(("h2", "Summary"))
    B.append(("p", f"Mean quality factor Q = {q['Q'].mean():.3f} (internal consistency "
                   f"{q['Q_internal'].mean():.3f}, observations {q['Q_data'].mean():.3f}). "
                   f"Lowest Q = {worst['Q']:.3f} at {worst['time']:g} Ma. Q is the rank-weighted mean of the "
                   f"criterion scores; a score of 1 means no shortcoming was detected."))
    skipped = res["info"].get("not_applicable") or []
    if skipped:
        B.append(("p", "The model consists of rotations and polygons without plate boundaries. The criteria "
                       "that need plate boundaries are left out ("
                       + ", ".join(figures.LABELS.get(c, c).lower() for c in skipped)
                       + "), and Q is the weighted mean of the remaining ones. It is comparable between "
                         "models that were evaluated with the same set of criteria."))
    rows = []
    for r in crit.itertuples():
        s = q[f"s_{r.criterion}"]
        loss = issues.loc[issues["criterion"] == r.criterion, "qloss"].sum() * step if len(issues) else 0
        rows.append({"Rank": f"{r.rank:g}", "Criterion": figures.LABELS.get(r.criterion, r.criterion),
                     "Weight": f"{r.weight:.3f}" if r.scored else "not scored",
                     "Mean score": f"{s.mean():.3f}" if s.notna().any() else "no data",
                     "Lowest score (Ma)": (f"{s.min():.2f} ({q.loc[s.idxmin(), 'time']:g})"
                                           if s.notna().any() else ""),
                     "Share of loss (%)": f"{100 * loss / total:.1f}" if r.scored else "",
                     "Note": r.note})
    B.append(("table", pd.DataFrame(rows)))
    if "quality_timeline" in figs:
        B.append(("fig", figs["quality_timeline"],
                  f"Quality of {name} through time. (a) Quality factor Q (black) with its two components: "
                  "internal consistency (criteria computed from the model alone) and agreement with "
                  "observations; grey shading is the share of the total criterion weight that is active "
                  "in the window. (b) Moving-window score of each criterion, in rank order; grey marks "
                  "windows without data, an asterisk a criterion that is reported but not scored. "
                  "(c) Quality lost to each criterion, so that the stack adds up to 1 - Q."))

    # ---- worst windows
    rec = recommend.recommendations(res, cfg)
    if len(rec):
        B.append(("h2", "Recommendations"))
        B.append(("p", "What to change in the model, in the order of the quality each point costs. Every line "
                       "names the evidence it rests on; open the place in GPlates and judge whether the model "
                       "or the observation is at fault. The last lines follow from the diagnostics of the model "
                       "as a whole and carry no share of the loss."))
        t = rec.copy()
        t["share_pct"] = [f"{v:.1f}" if np.isfinite(v) else "" for v in t["share_pct"]]
        B.append(("table", t.rename(columns={"priority": "#", "share_pct": "Share of loss (%)", "time": "Time (Ma)",
                                             "criterion": "Basis", "where": "Where", "action": "What to do"})
                  [["#", "Share of loss (%)", "Time (Ma)", "Basis", "What to do"]]))
    B.append(("h2", "Weakest time windows"))
    picks = figures.worst_times(q, int(cfg["scoring"]["worst_windows"]),
                                max(float(cfg["window_myr"]), 2 * step))
    rows = []
    half = float(cfg["window_myr"]) / 2
    for t in picks:
        r = q[q["time"] == t].iloc[0]
        losses = {c: r[f"loss_{c}"] for c in crit["criterion"] if f"loss_{c}" in q}
        main = sorted(losses.items(), key=lambda kv: -kv[1])[:3]
        main = ", ".join(f"{figures.LABELS.get(c, c)} ({v:.2f})" for c, v in main if v > 0.005)
        win = issues[(issues["time"] >= t - half) & (issues["time"] <= t + half)]
        top = win.sort_values("qloss", ascending=False).head(1).to_dict("records")
        lead = f"{scoring.who(top[0])}: {top[0]['detail']}" if top else ""
        rows.append({"Time (Ma)": f"{t:g}", "Q": f"{r['Q']:.3f}", "Quality lost to": main,
                     "Largest single issue": lead})
    B.append(("table", pd.DataFrame(rows)))
    if "worst_times_maps" in figs:
        B.append(("fig", figs["worst_times_maps"],
                  "Reconstructions at the weakest times, in the reference frame of the model. Circles are "
                  "the detected issues, coloured by criterion and scaled by the quality they cost; "
                  "continental crust in grey, plate boundaries as coloured lines."))

    # ---- ranked shortcomings
    B.append(("h2", "Largest shortcomings"))
    B.append(("p", "Issues that persist through time are merged into episodes and ranked by the quality they "
                   "cost, integrated over their duration. 'Share of loss' is the fraction of all quality lost "
                   "by the model over the evaluated time range."))
    if len(ep):
        B.append(("table", _episode_table(ep, total, int(cfg["scoring"]["top_episodes"]))))

    # ---- by plate and by region
    if len(issues):
        B.append(("h2", "Shortcomings by plate and by region"))
        a = issues[["plate_a", "plate_a_id", "criterion", "time", "qloss"]].rename(
            columns={"plate_a": "plate", "plate_a_id": "pid"})
        b = issues[["plate_b", "plate_b_id", "criterion", "time", "qloss"]].rename(
            columns={"plate_b": "plate", "plate_b_id": "pid"})
        both = issues["plate_b_id"].notna().values
        a = a.assign(qloss=np.where(both, 0.5, 1.0) * a["qloss"].values)
        b = b[both].assign(qloss=0.5 * b.loc[both, "qloss"].values)
        pl = pd.concat([a[a["pid"].notna()], b])
        rows = []
        for pid, g in sorted(pl.groupby("pid"), key=lambda kv: -kv[1]["qloss"].sum())[:20]:
            byc = g.groupby("criterion")["qloss"].sum().sort_values(ascending=False)
            byt = g.groupby("time")["qloss"].sum()
            names = g["plate"][g["plate"] != ""]
            rows.append({"Plate": f"{names.mode().iloc[0] if len(names) else ''} ({int(pid)})",
                         "Share of loss (%)": f"{100 * g['qloss'].sum() * step / total:.1f}",
                         "Main criteria": ", ".join(figures.LABELS.get(c, c) for c in byc.index[:2]),
                         "Time range (Ma)": f"{g['time'].max():g}-{g['time'].min():g}",
                         "Worst at (Ma)": f"{byt.idxmax():g}"})
        B.append(("p", "Plates ranked by the quality lost on them or along their boundaries (a boundary issue "
                       "is shared equally between the two plates)."))
        B.append(("table", pd.DataFrame(rows)))
        reg = issues[issues["region"].fillna("") != ""]
        if len(reg):
            rows = []
            for region, g in sorted(reg.groupby("region"), key=lambda kv: -kv[1]["qloss"].sum())[:15]:
                byc = g.groupby("criterion")["qloss"].sum().sort_values(ascending=False)
                byt = g.groupby("time")["qloss"].sum()
                rows.append({"Present-day region": region,
                             "Share of loss (%)": f"{100 * g['qloss'].sum() * step / total:.1f}",
                             "Main criteria": ", ".join(figures.LABELS.get(c, c) for c in byc.index[:2]),
                             "Worst at (Ma)": f"{byt.idxmax():g}"})
            B.append(("p", "Misfits to observations grouped by the present-day region of the data."))
            B.append(("table", pd.DataFrame(rows)))

    # ---- per criterion
    B.append(("h2", "Criteria in detail"))
    if "criteria_scores" in figs:
        B.append(("fig", figs["criteria_scores"],
                  "Score of each criterion through time: value at each evaluated time (grey) and "
                  "moving-window mean (colour). Bars give the number of independent observations per "
                  "time step for the criteria that rest on data."))
    for r in crit.itertuples():
        B.append(("h3", f"{figures.LABELS.get(r.criterion, r.criterion)} (rank {r.rank:g})"))
        note = f" {r.note[0].upper() + r.note[1:]}." if r.note else ""
        B.append(("p", DESCRIPTIONS.get(r.criterion, "") + note))
        if f"criterion_{r.criterion}" in figs:
            what = ("how far the model has each plate too far north (red) or south (blue) of the observations"
                    if r.criterion in ("paleolatitude", "climate_lithology") else
                    "the score lost on each plate")
            B.append(("fig", figs[f"criterion_{r.criterion}"],
                      f"{figures.LABELS.get(r.criterion, r.criterion)}. (a) Score at each evaluated time (grey) "
                      f"and its moving-window mean (colour); bars give the number of observations where the "
                      f"criterion rests on data. Below: {what}, for the plates on which the criterion loses "
                      f"most, against time."))
        e = ep[ep["criterion"] == r.criterion] if len(ep) else ep
        if len(e):
            B.append(("table", _episode_table(e, total, 8).drop(columns="Criterion")))
        elif r.scored:
            B.append(("p", "No shortcoming detected."))
        if r.criterion == "plate_speed":
            B += _sustained_speed_blocks(res, cfg)
        if r.criterion == "paleolatitude":
            B += _paleolatitude_blocks(res, cfg, figs)
            B += _paleomag_blocks(res, cfg, figs)
        if r.criterion == "climate_lithology":
            B += _lithology_blocks(res, cfg, figs)
        if r.criterion == "hotspot_tracks":
            B += _hotspot_blocks(res, cfg, figs)
        if r.criterion == "seafloor_spreading":
            B += _spreading_blocks(res, cfg)

    # ---- diagnostics
    B.append(("h2", "Diagnostics (not scored)"))
    if "kinematic_diagnostics" in figs:
        B.append(("fig", figs["kinematic_diagnostics"],
                  "Kinematic state of the model through time. (a) RMS speed of all plates, of continental "
                  "crust and of the fastest plate. (b) Net lithospheric rotation. (c) Trench-normal trench "
                  "velocity, positive towards the overriding plate. (d) Spreading and convergence rates. "
                  "(e) Total length of spreading ridges and subduction zones. (f) Share of the Earth's "
                  "surface in overlapping plate polygons or in gaps between them. (g) Change of plate "
                  "velocity between successive stages, after removal of the change common to all plates: "
                  "median and 95th percentile over the Earth's surface of the largest change within "
                  "each time step."))
    B += _budget_blocks(res, cfg)
    B += _slab_pull_blocks(res, cfg)
    B += _slab_blocks(res, cfg, figs)
    ev = res["event_episodes"]
    titles = {"unsupported_subduction": "Continental-margin subduction zones without arc magmatism of the "
                                        "right age within reach",
              "continental_subduction": "Continental crust on the subducting side of a trench",
              "continent_continent_convergence": "Convergence between continents across a boundary that "
                                                 "is not a subduction zone"}
    for key, title in titles.items():
        e = ev[ev["diagnostic"] == key] if len(ev) else ev
        if not len(e):
            continue
        B.append(("h3", title))
        rows = []
        for x in e.head(12).to_dict("records"):
            rows.append({"Time (Ma)": _span(x), "Plates": scoring.who(x), "Boundary": x["feature"],
                         "Length x duration (1000 km Myr)": f"{x['score'] / 1000:.0f}",
                         "Peak convergence (cm/yr)": f"{x['value']:.1f}"})
        B.append(("table", pd.DataFrame(rows)))
    B.append(("p", "These lists point to places worth checking against the regional geology. They do not "
                   "enter Q because a missing rock record is weak evidence against a reconstruction."))

    # ---- evidence
    B.append(("h2", "Observations used"))
    rows = [{"Dataset": k, "Data": v, "Source file": str(cfg["datasets"][k]["path"])}
            for k, v in res["info"]["dataset_sizes"].items()]
    slab = res.get("mantle", {}).get("slab_tomography")
    if slab is not None and len(slab):
        rows.append({"Dataset": "tomography", "Data": f"{int((slab['slice'] != 'all').sum())} depth slices",
                     "Source file": str(cfg["diagnostics"]["slab_tomography"]["path"])})
    B.append(("table", pd.DataFrame(rows)))
    msg = (f"{res['info']['n_unreconstructable']} data could not be reconstructed because their plate has "
           f"no rotation at their age.")
    if len(res["failures"]):
        msg += (f" {len(res['failures'])} reconstruction times failed and are missing from the scores: "
                + ", ".join(f"{t:g}" for t in res["failures"]["time"]) + " Ma.")
    B.append(("p", msg))
    lettering = [f"{k}: {m}" for k, v in checks.items() for m in v]
    if lettering:
        B.append(("p", "Figure lettering checks reported: " + "; ".join(lettering) + "."))
    B.append(("p", "Thresholds, ranks and weights of this run are stored in run_config.yaml next to this "
                   "report; docs/METHODS.md describes every criterion."))
    return B


def _paleolatitude_blocks(res, cfg, figs):
    """Paleolatitude in detail: by time interval and by plate."""
    tab = res["tables"].get("paleolatitude")
    if tab is None or not len(tab):
        return []
    c = cfg["criteria"]["paleolatitude"]
    B = [("p", f"{len(tab)} poles pass the selection (quality Q >= {c['q_min']}, A95 <= {c['a95_max']} deg, "
               f"age range no wider than the larger of {c['max_age_span_myr']} Myr and "
               f"{100 * c['max_age_span_fraction']:g}% of the age). Each pole is compared at its own age; "
               f"either polarity is accepted. Median misfit over all poles: {tab['misfit'].median():.1f} deg; "
               f"{100 * (tab['misfit'] <= tab['a95']).mean():.0f}% of the poles are matched within their A95 "
               f"and {100 * (tab['excess'] > c['excess_ok_deg']).mean():.0f}% miss by more than A95 + "
               f"{c['excess_ok_deg']} deg.")]
    if "paleolatitude" in figs:
        B.append(("fig", figs["paleolatitude"],
                  "Paleolatitude test against the Global Paleomagnetic Database. (a) Paleolatitude of each "
                  "sampling site in the model against the paleolatitude given by its pole, coloured by age. "
                  "(b) Misfit of every pole (grey) with its median and interquartile range per time bin, "
                  "against the median A95 of the poles in the bin. (c) Median difference between model and "
                  "observed absolute paleolatitude for the plates with most poles; red where the model "
                  "places the plate at a higher latitude than the poles do, blue where it places it lower, "
                  "grey where there are no poles."))

    def stats(g):
        """Summary statistics of a group of poles as one table row."""
        return {"Poles": len(g), "Median misfit (deg)": f"{g['misfit'].median():.1f}",
                "Median A95 (deg)": f"{g['a95'].median():.1f}",
                "Within A95 (%)": f"{100 * (g['misfit'] <= g['a95']).mean():.0f}",
                f"Beyond A95 + {c['excess_ok_deg']} deg (%)":
                    f"{100 * (g['excess'] > c['excess_ok_deg']).mean():.0f}",
                "Model minus observed |lat| (deg)": f"{g['dlat'].median():+.1f}",
                "Mean score": f"{g['p'].mean():.2f}"}

    edges = figures.paleolat_bins(res["times"], cfg["window_myr"])
    edges = edges[::max(1, int(np.ceil((len(edges) - 1) / 18)))]
    if edges[-1] < res["times"].max():
        edges = np.append(edges, res["times"].max())
    rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        g = tab[(tab["age"] >= lo) & (tab["age"] < hi)]
        if len(g):
            rows.append({"Interval (Ma)": f"{lo:g}-{hi:g}", **stats(g)})
    B.append(("p", "Paleolatitude fit by time interval."))
    B.append(("table", pd.DataFrame(rows)))
    rows = []
    for pid, g in sorted(tab.groupby("pid"), key=lambda kv: -len(kv[1]))[:25]:
        worst = g.assign(_b=(g["age"] // 50) * 50).groupby("_b").filter(lambda x: len(x) >= 3)
        wtxt = ""
        if len(worst):
            wb = worst.groupby("_b")["misfit"].median()
            wtxt = f"{wb.idxmax():g}-{wb.idxmax() + 50:g} ({wb.max():.0f} deg)"
        rows.append({"Plate": res["model"].plate_label(pid), "Ages (Ma)": f"{g['age'].min():.0f}-{g['age'].max():.0f}",
                     **stats(g), "Worst 50 Myr interval": wtxt})
    B.append(("p", "Paleolatitude fit by plate, for the plates with most poles."))
    B.append(("table", pd.DataFrame(rows)))
    return B


def _sustained_speed_blocks(res, cfg):
    """Continental plates that stay above the speed limit for longer than a short burst."""
    c = cfg["criteria"]["plate_speed"]
    v_lim, dur = c.get("sustained_cm_yr"), c.get("sustained_myr")
    issues = res["issues"]
    if v_lim is None or not len(issues):
        return []
    step = float(cfg["time"]["step"])
    s = issues[(issues["criterion"] == "plate_speed") & issues["detail"].astype(str).str.startswith("continental")
               & (issues["value"] > v_lim)]
    rows = []
    for pid, g in s.groupby("plate_a_id"):
        g = g.sort_values("time")
        t = g["time"].values
        run = np.concatenate([[0], np.cumsum(np.diff(t) > step + 1e-9)])
        for _, e in g.groupby(run):
            length = e["time"].max() - e["time"].min() + step
            if length > dur:
                rows.append((length, {"Plate": f"{e['plate_a'].iloc[0]} ({int(pid)})",
                                      "Time (Ma)": f"{e['time'].max():g}-{e['time'].min():g}",
                                      "Duration (Myr)": f"{length:g}",
                                      "Peak RMS speed (cm/yr)": f"{e['value'].max():.1f}",
                                      "Share of surface (%)": f"{e['extent'].max():.1f}"}))
    head = (f"Continental plates that move faster than {v_lim:g} cm/yr for more than {dur:g} Myr, a speed "
            f"that Zahirovic et al. (2015) found only in short bursts: ")
    if not rows:
        return [("p", head + "none.")]
    rows = [r for _, r in sorted(rows, key=lambda x: -x[0])][:12]
    return [("p", head + f"{len(rows)} listed, longest first."), ("table", pd.DataFrame(rows))]


def _budget_blocks(res, cfg):
    """Plate mosaic as a whole through time, against its state at the youngest time."""
    m = res["metrics"]
    m = m[m["criterion"] == "global_budget"]
    if not len(m):
        return []
    w = m.pivot_table(index="time", columns="metric", values="value", aggfunc="first").apply(
        pd.to_numeric, errors="coerce").sort_index()
    names = [("n_plates", "Plates", 1, "{:.0f}"), ("plates_above_1pct", "Plates larger than 1% of the surface", 1, "{:.0f}"),
             ("largest_plate_pct", "Largest plate (% of surface)", 1, "{:.0f}"),
             ("continental_area_pct", "Continental area (% of surface)", 1, "{:.1f}"),
             ("ridge_km", "Mid-ocean ridges (1000 km)", 1e-3, "{:.0f}"),
             ("trench_km", "Subduction zones (1000 km)", 1e-3, "{:.0f}"),
             ("transform_km", "Transforms (1000 km)", 1e-3, "{:.0f}"),
             ("production_km2_yr", "Crust produced at ridges (km2/yr)", 1, "{:.1f}"),
             ("consumption_km2_yr", "Crust consumed at trenches (km2/yr)", 1, "{:.1f}")]
    rows = []
    for key, label, f, fmt in names:
        if key not in w or not w[key].notna().any():
            continue
        s = w[key].dropna() * f
        rows.append({"Quantity": label, f"At {s.index.min():g} Ma": fmt.format(s.iloc[0]),
                     "Median": fmt.format(s.median()),
                     "Lowest (Ma)": f"{fmt.format(s.min())} ({s.idxmin():g})",
                     "Highest (Ma)": f"{fmt.format(s.max())} ({s.idxmax():g})"})
    return [("h3", "Plate mosaic as a whole"),
            ("p", "Number and size of plates, length of the plate boundaries, and the area of crust produced at "
                  "ridges and consumed at trenches, through the evaluated time range and at its youngest time. "
                  "On an Earth of constant size production and consumption balance; a model whose values "
                  "leave the range of the recent past for long deserves a second look."),
            ("table", pd.DataFrame(rows))]


def _paleomag_blocks(res, cfg, figs):
    """Reference frame, single plates and hemispheres (diagnostics of the paleolatitude test)."""
    pm = res.get("paleomag", {})
    fr, pl, he = (pm.get(k, pd.DataFrame()) for k in ("frame", "plates", "hemisphere"))
    if not len(fr):
        return []
    d = cfg["diagnostics"]["paleomag_frame"]
    sig = fr[fr["significant"].astype(bool)]
    top = fr.loc[fr["offset_deg"].idxmax()]
    B = [("p", f"Is a misfit shared by all plates or specific to one? The poles of each {d['window_myr']:g} Myr "
               f"window, rotated with their plates into the paleomagnetic frame of the model, should scatter "
               f"about the spin axis. Their mean, the global mean pole, could be determined in {len(fr)} windows "
               f"(at least {d['min_poles']} independent poles from {d['min_plates']} plates; polarity is left "
               f"free). It lies further from the spin axis than its A95 in {len(sig)} of them; the largest "
               f"offset is {top['offset_deg']:.0f} deg at {top['time']:g} Ma (A95 {top['a95']:.0f} deg). An "
               f"offset is common to all plates: it points to the reference frame, to true polar wander or "
               f"to a non-dipole field, not to the motion of one plate. This diagnostic does not enter Q.")]
    if "paleomag_frame" in figs:
        B.append(("fig", figs["paleomag_frame"],
                  "Global mean pole of the model through time. (a) Angular distance of the global mean pole "
                  "from the spin axis, with its A95; dots mark windows in which the offset exceeds A95. "
                  "(b) Median paleolatitude misfit of the poles of each window as modelled, and with the "
                  "global mean pole taken as the spin axis."))
    if len(sig):
        rows = [{"Window centre (Ma)": f"{r.time:g}", "Poles": r.n_poles, "Plates": r.n_plates,
                 "Offset (deg)": f"{r.offset_deg:.1f}", "A95 (deg)": f"{r.a95:.1f}",
                 "Mean pole (lat, lon)": f"{r.gmp_lat:.0f}, {r.gmp_lon:.0f}",
                 "Median misfit (deg)": f"{r.misfit_median_deg:.1f}",
                 "... with the mean pole as spin axis (deg)": f"{r.misfit_median_frame_corrected_deg:.1f}"}
                for r in sig.assign(_x=sig["offset_deg"] - sig["a95"]).sort_values("_x", ascending=False)
                .head(12).itertuples()]
        B.append(("p", "Windows in which the global mean pole is most clearly offset from the spin axis."))
        B.append(("table", pd.DataFrame(rows)))
    if len(pl):
        s = pl[pl["significant"].astype(bool)]
        if len(s):
            s = s.assign(_x=s["dlat_frame_corrected_deg"].abs() - s["pole_a95_median_deg"])
            rows = [{"Plate": f"{r.plate} ({int(r.pid)})", "Window centre (Ma)": f"{r.time:g}",
                     "Poles": r.n_poles,
                     "Model minus observed |lat| (deg)": f"{r.dlat_deg:+.0f}",
                     "... with the mean pole as spin axis (deg)": f"{r.dlat_frame_corrected_deg:+.0f}",
                     "Median A95 (deg)": f"{r.pole_a95_median_deg:.0f}"}
                    for r in s.sort_values("_x", ascending=False).drop_duplicates("pid").head(15).itertuples()]
            B.append(("p", f"Plates whose paleolatitude departs from their poles after the common offset is "
                           f"removed, by more than the A95 of their poles and of the global mean pole "
                           f"({s['pid'].nunique()} plates in {len(s)} plate-windows; each plate is listed at "
                           f"its worst window). These misfits belong to the plate itself."))
            B.append(("table", pd.DataFrame(rows)))
    if len(he):
        sw = he[he["switch"].astype(bool)]
        B.append(("p", f"Hemisphere of each plate. Poles of unknown polarity fix only the absolute "
                       f"paleolatitude, so the model chooses the hemisphere. The signed latitude of a "
                       f"reference point of every plate with poles is tabulated in paleomag_hemisphere.csv "
                       f"({he['pid'].nunique()} plates). The model moves a plate from one hemisphere to the "
                       f"other between successive data windows, both more than {d['min_abs_lat_deg']:g} deg "
                       f"from the equator, in {len(sw)} cases."
                       + (" The table lists those that require the fastest latitudinal motion according "
                          "to the poles; 'saved' is the latitudinal travel that the same hemisphere would "
                          "have needed less." if len(sw) else "")))
        if len(sw):
            rows = [{"Plate": f"{r.plate} ({int(r.pid)})", "Between (Ma)": f"{r.time:g} and {r.since_ma:g}",
                     "Model latitude after the switch (deg)": f"{r.model_lat_deg:+.0f}",
                     "Observed |lat| (deg)": f"{r.observed_abs_lat_deg:.0f}",
                     "Latitudinal rate of the crossing (cm/yr)": f"{r.crossing_rate_cm_yr:.1f}",
                     "Saved by keeping the hemisphere (deg)": f"{r.extra_travel_deg:.0f}"}
                    for r in sw.sort_values("crossing_rate_cm_yr", ascending=False).head(12).itertuples()]
            B.append(("table", pd.DataFrame(rows)))
    return B


def _lithology_blocks(res, cfg, figs):
    """Climate-sensitive lithologies in detail: belts, counts and the figure."""
    tab = res["tables"].get("climate_lithology")
    if tab is None or not len(tab):
        return []
    c = cfg["criteria"]["climate_lithology"]
    names = {"arid": "Evaporites and calcretes", "cold": "Glacial deposits (tillites, dropstones, glendonites)",
             "warm_humid": "Bauxites and laterites", "warm_marine": "Carbonate platforms"}
    rows = []
    for cls, lim in c["classes"].items():
        g = tab[tab["cls"] == cls]
        if not len(g):
            continue
        belt = (f"not poleward of {lim['max_ok_deg']:g} deg (no credit from {lim['max_bad_deg']:g} deg)"
                if "max_ok_deg" in lim else
                f"not equatorward of {lim['min_ok_deg']:g} deg (no credit from {lim['min_bad_deg']:g} deg)")
        rows.append({"Class": names.get(cls, cls), "Belt": belt, "Occurrences": len(g),
                     "Median |lat| (deg)": f"{g['abs_lat'].median():.0f}",
                     "Outside the belt (%)": f"{100 * (g['p'] < 1).mean():.1f}",
                     "Mean score": f"{g['p'].mean():.3f}"})
    B = [("p", f"{len(tab)} occurrences carry a latitude constraint: lithologies of the atlas of Boucot et al. "
               f"(2013) and the carbonate platforms of Zahirovic et al. (2022). Each is reconstructed in the "
               f"paleomagnetic frame at every evaluated time within its age interval and judged at the time "
               f"that fits best."),
         ("table", pd.DataFrame(rows))]
    if "climate_lithology" in figs:
        B.append(("fig", figs["climate_lithology"],
                  "Absolute paleolatitude of climate-sensitive lithologies in the model, at the best-fitting "
                  "time within the stratigraphic interval of each occurrence. Dashed line: limit of the "
                  "belt; dotted line: latitude from which an occurrence receives no credit; shading: outside "
                  "the belt. Occurrences outside the belt are drawn in colour."))
    return B


def _hotspot_blocks(res, cfg, figs):
    """Hot-spot tracks in detail: tolerances, one table row per hot spot and class, and the figure."""
    tab = res["tables"].get("hotspot_tracks")
    if tab is None or not len(tab):
        return []
    c = cfg["criteria"]["hotspot_tracks"]
    kinds = {"trail": "Chain (plume tail)", "lip": "Flood basalts or plateau (plume head)"}
    tol = "; ".join(f"{kinds.get(k, k).lower()}: tolerated to {v['ok_km']:g} km, no credit from {v['bad_km']:g} km"
                    for k, v in c["classes"].items())
    drift = float(c.get("drift_cm_yr", 0.0))
    rows = []
    for (spot, cls), g in tab.groupby(["hotspot", "cls"]):
        rows.append({"Hot spot": spot, "Kind": kinds.get(cls, cls), "Polygons": len(g),
                     "Ages (Ma)": f"{g['age'].max():.0f}-{g['age'].min():.0f}",
                     "Median distance (km)": f"{g['dist'].median():.0f}",
                     "Largest distance (km)": f"{g['dist'].max():.0f}",
                     "Beyond tolerance (%)": f"{100 * (g['p'] < 1).mean():.0f}",
                     "Mean score": f"{g['p'].mean():.2f}"})
    B = [("p", f"{len(tab)} polygons of the volcanic provinces of Johansson et al. (2018) are attributed to "
               f"{tab['hotspot'].nunique()} hot spots ({c['associations']}). Each is reconstructed to its "
               f"eruption age in the frame of the model and its distance to the present position of the "
               f"hot spot is measured. Plumes are not stationary, so {drift:g} cm/yr of hot-spot motion is "
               f"allowed for: {10 * drift:g} km per Myr of age are taken off the distance before it is "
               f"judged. For what remains: {tol}. Chain segments known to record plume motion more than "
               f"plate motion are not used."),
         ("table", pd.DataFrame(rows))]
    if "hotspot_tracks" in figs:
        B.append(("fig", figs["hotspot_tracks"],
                  "Distance between volcanic provinces and the present position of their hot spot at the "
                  "time of eruption, in the frame of the model. Dashed line: tolerated distance, which "
                  "grows with age by the allowance for hot-spot motion; dotted line: distance from which a "
                  "province receives no credit; shading: beyond the tolerance. Provinces beyond the "
                  "tolerance are drawn in colour."))
    return B


def _spreading_blocks(res, cfg):
    """Seafloor spreading in detail: how many pairs of conjugate isochrons were compared and how they fit."""
    tab = res["tables"].get("seafloor_spreading")
    if tab is None or not len(tab):
        return []
    c = cfg["criteria"]["seafloor_spreading"]
    return [("p", f"{len(tab)} pairs of conjugate isochrons (same age, the two plates of one spreading system) "
                  f"between {tab['age'].max():g} and {tab['age'].min():g} Ma were reconstructed to their age "
                  f"with the plate IDs stored in the isochron file. The median distance between the two "
                  f"isochrons of a pair is {tab['dist'].median():.0f} km; {100 * (tab['p'] >= 1).mean():.0f}% "
                  f"of the pairs lie within the tolerated {c['ok_km']:g} km and "
                  f"{100 * (tab['p'] <= 0).mean():.0f}% beyond {c['bad_km']:g} km, where a pair receives no "
                  f"credit. A model that was built from these isochrons passes by construction; the test "
                  f"then confirms that its rotations still close the oceans the way the spreading record "
                  f"requires.")]


def _slab_pull_blocks(res, cfg):
    """Driving forces: how much of the trench length has a subducting plate that moves towards the trench."""
    m = res["metrics"]
    m = m[(m["criterion"] == "trench_migration") & (m["metric"] == "subducting_trenchward_pct")]
    v = pd.to_numeric(m["value"], errors="coerce")
    if not v.notna().any():
        return []
    t = m.loc[v.idxmin(), "time"]
    note = ("" if res["model"].frame == "mantle" else
            " The model is in a paleomagnetic frame, so these are motions relative to the spin axis and the "
            "numbers are indicative only.")
    return [("h3", "Subducting plates and slab pull"),
            ("p", f"Slab pull is the largest force on a plate, so a subducting plate should move towards its "
                  f"trench in a frame fixed to the mantle. The subducting plate does so along "
                  f"{v.median():.0f}% of the trench length in the median over all times (10th to 90th "
                  f"percentile {v.quantile(0.1):.0f}-{v.quantile(0.9):.0f}%), and along {v.min():.0f}% at "
                  f"{t:g} Ma, the lowest value. Where it does not, subduction is driven by the overriding "
                  f"plate advancing over a plate that stands still or retreats; long-lived cases deserve a "
                  f"look.{note}")] + _against_slab_pull_blocks(res, cfg)


def _against_slab_pull_blocks(res, cfg, rows=12):
    """The plates that move against the pull of their slabs, as a table."""
    mt = res.get("mantle", {})
    plates = mt.get("slab_pull")
    if plates is None or not len(plates):
        return []
    d = cfg["diagnostics"]["against_slab_pull"]
    tab = mt.get("against_slab_pull")
    n = 0 if tab is None else len(tab)
    mantle = bool((plates["frame"] == "mantle").any())
    frames = ("both in the frame of the model and after the net rotation of the lithosphere has been taken "
              "out of all plate motions. The second angle depends on the relative plate motions and the plate "
              "boundaries alone, so an entry does not hang on the absolute reference frame"
              if mantle else
              "after the net rotation of the lithosphere has been taken out of all plate motions, which "
              "leaves an angle that depends on the relative plate motions and the plate boundaries alone; the "
              "frame of the model is paleomagnetic and is not used")
    found = ("No plate does." if n == 0 else
             f"{n} such interval{'s were' if n > 1 else ' was'} found"
             + (f"; the {rows} largest by trench length x duration are listed." if n > rows else "."))
    B = [("p", f"Slab pull is not the only force on a plate, and a plate need not follow it closely. A plate "
               f"that moves away from the trenches at which it subducts is another matter: it moves against "
               f"the largest force on it. For every subducting plate the pull of its slabs, the same per "
               f"kilometre of trench everywhere, is compared with the motion of the plate as in the criterion "
               f"Driving forces. Listed are the plates whose motion lies more than {d['min_angle_deg']:g} deg "
               f"from that pull {frames}. A plate is listed if it subducts along at least "
               f"{d['min_trench_km']:g} km of trench and does so at times that add up to at least "
               f"{d['min_duration_myr']:g} Myr. {found}")]
    if n:
        out = []
        for x in tab.head(rows).to_dict("records"):
            row = {"Time (Ma)": _span(x), "Plate": scoring.who(dict(plate_a=x["plate"], plate_a_id=x["plate_id"])),
                   "Against its slabs for (Myr)": f"{x['duration_myr']:g}",
                   "Trench (km)": f"{x['trench_km']:.0f}",
                   "Plate area (million km2)": f"{x['area_mkm2']:.{0 if x['area_mkm2'] >= 10 else 1}f}"}
            if mantle:
                row["Angle to slab pull (deg)"] = "" if pd.isna(x["angle_deg"]) else f"{x['angle_deg']:.0f}"
                row["Same without net rotation (deg)"] = f"{x['angle_nnr_deg']:.0f}"
            else:
                row["Angle to slab pull, net rotation removed (deg)"] = f"{x['angle_nnr_deg']:.0f}"
            out.append(row)
        B.append(("table", pd.DataFrame(out)))
        B.append(("p", "For each entry the motion of the plate, the polarity of its trenches and the plate "
                       "they are assigned to are worth checking, and so is the possibility that the plate "
                       "is in fact two plates with a boundary the model does not have. The area tells how "
                       "much plate those slabs would have to move: a small plate may be carried along by "
                       "its neighbours, a large one may not. The list does not enter Q."))
    return B


def _slab_blocks(res, cfg, figs):
    """Subduction zones against tomography: the verdict in words, one table row per depth, the figure."""
    mt = res.get("mantle", {})
    summ = mt.get("slab_tomography")
    if summ is None or not len(summ):
        return []
    d = cfg["diagnostics"]["slab_tomography"]
    a = summ[summ["slice"] == "all"].iloc[0]
    depths = summ[summ["slice"] != "all"]
    slow, fast = sorted(float(x) for x in d["sinking_cm_yr"])
    side = "east" if a["best_shift_deg"] > 0 else "west"
    best = ("no turned copy fits better" if a["n_better"] == 0 else
            f"{int(a['n_better'])} of {int(a['n_shifts'])} turned copies fit better, the best of them the "
            f"model turned {abs(a['best_shift_deg']):g} deg to the {side}")
    frame = res["model"].frame
    verdict = ("A frame that is fixed to the mantle should fit better than nearly all of its turned copies."
               if frame == "mantle" else
               "The model is in a paleomagnetic frame, which does not fix longitude, so it is not expected "
               "to pass this test.")
    B = [("h3", "Subduction zones against mantle tomography"),
         ("p", f"Fast seismic anomalies in the lower mantle mark where slabs have sunk. The trenches of the "
               f"model between {a['age_old']:g} and {a['age_young']:g} Ma are compared with the tomography "
               f"model at {len(depths)} depths from {depths['depth_km'].min():g} to "
               f"{depths['depth_km'].max():g} km, each depth with the trenches of the times that sinking "
               f"rates of {slow:g}-{fast:g} cm/yr assign to it, sampled {d.get('offset_km', 0):g} km from the "
               f"trench on the overriding side. Beneath the trenches the S-velocity anomaly averages "
               f"{a['anomaly']:+.2f} times the RMS anomaly of its depth. The same trenches turned about the "
               f"spin axis in steps of {d['shift_step_deg']:g} deg average {a['shifted_mean']:+.2f} with a "
               f"standard deviation of {a['shifted_sd']:.2f}: the model lies {a['z']:.1f} standard "
               f"deviations above its turned copies, and {best}. {verdict} The test recognises a frame that "
               f"is wrong in longitude by some tens of degrees; it does not resolve a few degrees, and it "
               f"says nothing about times before {a['age_old']:g} Ma.")]
    rows = [{"Depth (km)": f"{r.depth_km:g}", "Trench ages (Ma)": f"{r.age_old:g}-{r.age_young:g}",
             "Anomaly (RMS)": f"{r.anomaly:+.2f}",
             "Turned copies": f"{r.shifted_mean:+.2f} +/- {r.shifted_sd:.2f}", "z": f"{r.z:+.1f}",
             "Copies that fit better": f"{int(r.n_better)} of {int(r.n_shifts)}",
             "Best shift (deg east)": f"{r.best_shift_deg:g}"} for r in depths.itertuples()]
    B.append(("table", pd.DataFrame(rows)))
    if "slab_tomography" in figs:
        B.append(("fig", figs["slab_tomography"],
                  "S-velocity anomaly beneath the trenches of the model, in units of the RMS anomaly of each "
                  "depth; positive is fast. (a) Against the angle by which the model is turned about the "
                  "spin axis before the comparison: every depth slice (grey) and their mean (black). "
                  "(b) Per depth: the model as it is and the mean and standard deviation of its turned "
                  "copies."))
    return B


def _md_table(df):
    """A DataFrame as a Markdown table."""
    if not len(df):
        return ""
    esc = lambda v: str(v).replace("|", "/").replace("\n", " ")
    lines = ["| " + " | ".join(df.columns) + " |", "|" + "|".join("---" for _ in df.columns) + "|"]
    lines += ["| " + " | ".join(esc(v) for v in row) + " |" for row in df.values]
    return "\n".join(lines)


def render_markdown(blocks, out):
    """Write report.md; the figures are linked from the figures/ folder."""
    parts, nfig = [], 0
    for b in blocks:
        if b[0] in ("h1", "h2", "h3"):
            parts.append("#" * int(b[0][1]) + " " + b[1])
        elif b[0] == "p":
            parts.append(b[1])
        elif b[0] == "table":
            parts.append(_md_table(b[1]))
        elif b[0] == "fig":
            nfig += 1
            parts.append(f"![Figure {nfig}](figures/{Path(b[1]).name})\n\n**Figure {nfig}.** {b[2]}")
    path = out / "report.md"
    path.write_text("\n\n".join(p for p in parts if p) + "\n")
    return path


_CSS = """body{font-family:Helvetica,Arial,sans-serif;max-width:1100px;margin:2em auto;padding:0 1em;
color:#222;line-height:1.45}h1{font-size:1.6em}h2{font-size:1.25em;border-bottom:1px solid #ccc;
padding-bottom:.2em;margin-top:2em}h3{font-size:1.05em;margin-top:1.5em}table{border-collapse:collapse;
font-size:.82em;margin:.8em 0;width:100%}th,td{border:1px solid #ccc;padding:3px 6px;text-align:left;
vertical-align:top}th{background:#f0f0f0}img{max-width:100%}figcaption{font-size:.85em;margin:.4em 0 1.6em}
figure{margin:1em 0}"""


def render_html(blocks, out, title):
    """Write report.html with the figures embedded, so that the file is self-contained."""
    parts, nfig = [], 0
    for b in blocks:
        if b[0] in ("h1", "h2", "h3"):
            parts.append(f"<{b[0]}>{html.escape(b[1])}</{b[0]}>")
        elif b[0] == "p":
            parts.append(f"<p>{html.escape(b[1])}</p>")
        elif b[0] == "table" and len(b[1]):
            parts.append(b[1].to_html(index=False, border=0, escape=True))
        elif b[0] == "fig":
            nfig += 1
            png = Path(b[1]).with_suffix(".png")
            data = base64.b64encode(png.read_bytes()).decode()
            parts.append(f'<figure><img src="data:image/png;base64,{data}" alt="Figure {nfig}">'
                         f"<figcaption><b>Figure {nfig}.</b> {html.escape(b[2])}</figcaption></figure>")
    path = out / "report.html"
    path.write_text(f"<!doctype html><html><head><meta charset='utf-8'><title>{html.escape(title)}</title>"
                    f"<style>{_CSS}</style></head><body>{''.join(parts)}</body></html>")
    return path


def write_manifest(res, cfg, out, checks):
    """Write run_config.yaml (the exact configuration) and run_manifest.json (versions, input files,
    run time, summary numbers, lettering checks)."""
    import gplately
    (out / "run_config.yaml").write_text(yaml.safe_dump(public_config(cfg), sort_keys=False))
    q = res["quality"]
    manifest = dict(
        plateqc=__version__, python=platform.python_version(),
        pygplates=str(pygplates.Version.get_imported_version()), gplately=gplately.__version__,
        created=_dt.datetime.now().isoformat(timespec="seconds"), model=cfg["model"]["name"],
        model_files=res["model"].files, runtime_s=round(res["info"]["runtime_s"], 1),
        mean_Q=float(q["Q"].mean()), min_Q=float(q["Q"].min()),
        min_Q_time=float(q.loc[q["Q"].idxmin(), "time"]), n_issues=int(len(res["issues"])),
        n_failed_times=int(len(res["failures"])), figure_checks=checks, info=res["info"])
    (out / "run_manifest.json").write_text(json.dumps(manifest, indent=2, default=str))


def write_all(res, cfg, tag, log=print):
    """Write tables, figures, report, overlay and manifest into a staging folder and move it into place."""
    stage, final = prepare_output(cfg, tag)
    write_tables(res, cfg, stage)
    if "png" not in cfg["figures"]["format"]:
        cfg["figures"]["format"] = ["png"] + list(cfg["figures"]["format"])
    figs, checks = figures.make_all(res, cfg, stage / "figures", log)
    blocks = build_blocks(res, cfg, figs, checks)
    render_markdown(blocks, stage)
    render_html(blocks, stage, f"Plate model quality report: {cfg['model']['name']}")
    write_gplates_overlay(res, cfg, stage)
    write_manifest(res, cfg, stage, checks)
    final = publish(stage, final, log)
    log(f"  results written to {final}")
    return final


# ------------------------------------------------------------- re-render a stored run
def load_results(folder):
    """Read a finished run back from its folder (tables only; nothing is recomputed)."""
    from .config import PROJECT_ROOT
    from .model import PlateModel
    folder = Path(folder).expanduser().resolve()
    cfg = yaml.safe_load((folder / "run_config.yaml").read_text())
    cfg["_project_root"], cfg["_model_config_path"] = str(PROJECT_ROOT), ""

    def rd(name, text=()):
        """Read one table of the run, or an empty table if the file is absent; the `text` columns are
        read as strings."""
        p = folder / name
        if not p.exists():
            return pd.DataFrame()
        df = pd.read_csv(p, low_memory=False)
        for c in text:
            if c in df:
                df[c] = df[c].fillna("").astype(str)
        return df

    text = ("plate_a", "plate_b", "feature", "region", "detail", "unit", "extent_unit", "note", "label")
    metrics = rd("metrics.csv")
    series = metrics[metrics["metric"].isin(["score", "n"])].pivot_table(
        index=["time", "criterion"], columns="metric", values="value", aggfunc="first").reset_index()
    series[["score", "n"]] = series[["score", "n"]].apply(pd.to_numeric, errors="coerce")
    quality = rd("quality.csv")
    failures = rd("failed_times.csv")
    if not len(failures):
        failures = pd.DataFrame(columns=["time", "error"])
    names = [p.name[5:-7] for p in sorted(folder.glob("data_*.csv.gz"))]
    manifest = json.loads((folder / "run_manifest.json").read_text())
    res = dict(times=quality["time"].values, criteria=rd("criteria.csv", text), series=series,
               metrics=metrics, quality=quality, issues=rd("issues.csv.gz", text),
               episodes=rd("episodes.csv", text), events=rd("diagnostic_events.csv.gz", text),
               event_episodes=rd("diagnostic_episodes.csv", text), failures=failures,
               tables={n: rd(f"data_{n}.csv.gz", text) for n in names},
               paleomag={n: rd(f"paleomag_{n}.csv", ("plate",)) for n in ("frame", "plates", "hemisphere")},
               mantle={n: rd(f"{n}.csv", ("slice", "plate", "frame"))
                       for n in ("slab_tomography", "slab_tomography_shifts", "slab_pull", "against_slab_pull")},
               model=PlateModel(cfg),
               info=manifest["info"])
    return res, cfg, manifest


def rerender(folder, log=print):
    """Redraw the figures and rewrite the report of a finished run in place."""
    folder = Path(folder).expanduser().resolve()
    res, cfg, manifest = load_results(folder)
    figs, checks = figures.make_all(res, cfg, folder / "figures", log)
    blocks = build_blocks(res, cfg, figs, checks)
    rec = recommend.recommendations(res, cfg)       # derived text: kept in step with the report
    if len(rec):
        rec.round(2).to_csv(folder / "recommendations.csv", index=False)
    render_markdown(blocks, folder)
    render_html(blocks, folder, f"Plate model quality report: {cfg['model']['name']}")
    manifest["figure_checks"] = checks
    (folder / "run_manifest.json").write_text(json.dumps(manifest, indent=2, default=str))
    # the log of the run keeps the outcome of every drawing, the latest last
    stamp = _dt.datetime.now().isoformat(timespec="seconds")
    lines = [f"report and figures redrawn {stamp} with plateqc {__version__}"]
    lines += [f"  FIGURE CHECK {k}: {m}" for k, v in checks.items() for m in v] or ["  figure checks: none reported"]
    with open(folder / "run.log", "a") as fh:
        fh.write("\n".join(lines) + "\n")
    log(f"  report and figures rewritten in {folder}")
    return folder
