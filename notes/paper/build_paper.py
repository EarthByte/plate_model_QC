"""The draft of the paper on the benchmark runs (AGU, Geochemistry, Geophysics, Geosystems) and its Supporting
Information, from the text in notes/paper/paper.md and notes/paper/supplement.md and the finished runs.

Usage, from the plate_model_QC folder, after notes/reports/compare_groups.sh 1-10 and
notes/reports/build_assessment_report.py (whose tables and figures are taken over):
    python notes/paper/build_paper.py [<run tag>] [<report folder>] [<output folder>]
defaults: full_v0.10.0, results/reports/plate_model_assessment_full_v0.10.0, manuscript.
Written to the output folder: paper_v<n>.md, supplement_v<n>.md, paper_v<n>.docx and supplement_v<n>.docx (by
notes/reports/build_docx.js; n is the version in notes/paper/VERSION), the figures (Figure 1.. of the paper, Figure S1.. of
the Supporting Information), the tables as CSV and figure_check_v<n>.csv: every figure taken into the paper checked for
lettering of at least 8 pt at final size, a width of at most 180 mm and 300 dpi.

The text files are Markdown with a few marks:
  % key: value                  title page entries (title, authors, affiliations, corresponding, running)
  ## Heading / ### Heading      section and subsection
  - text                        a Key Point (in the section headed Key Points)
  @fig:<key>: <caption>         a figure; <key> is a figure of the report (f1, f2, phan, full, lp, meso, prot, neo, line,
                                era, loss, arc, lat), one drawn here (boundaries, ediacaran) or a map drawn
                                by notes/paper/map_figures.py (anatomy, arcmap, maps) or notes/paper/block_speeds.py (speeds) or notes/paper/cryogenian.py (cryo), which run first
  @table:<key>: <caption>       a table (Supporting Information only); <key> is a table of the report or one made here
  {fig:<key>} {sfig:<key>} {tab:<key>} {text:<key>}   replaced by Figure n, Figure Sn, Table Sn, Text Sn
  ### Text S<n>. <title> {#<key>} a text of the Supporting Information that the paper can cite as {text:<key>}
Tables go to the Supporting Information only, as AGU asks of supporting material."""
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "reports"))
import ediacaran_vgp as edi  # noqa: E402
from plateqc import figures  # noqa: E402

tag = sys.argv[1] if len(sys.argv) > 1 else "full_v0.10.0"
# the version of the manuscript, in every file name it writes (paper_v2.docx, ...): notes/paper/VERSION, raised by hand
# for each version that goes to the co-authors or the journal
VERSION = (Path(__file__).resolve().parent / "VERSION").read_text().strip()
STEM = "Liu_etal_G3_plate_reconstructions"          # file names: <STEM>_v<n>.docx (paper), <STEM>_SI_v<n>.docx (Supporting Information)
PAPER, SUPP = f"{STEM}_v{VERSION}", f"{STEM}_SI_v{VERSION}"
# the detrital zircon samples: OneDZ with Puetz et al. from plateqc 0.10.0 on, Puetz et al. alone before
ONEDZ = tuple(int(x) for x in re.findall(r"\d+", tag.split("_v")[-1])[:3]) >= (0, 10, 0) if "_v" in tag else True
report = Path(sys.argv[2] if len(sys.argv) > 2 else f"results/reports/plate_model_assessment_{tag}")
out = Path(sys.argv[3] if len(sys.argv) > 3 else "manuscript")
here = Path(__file__).resolve().parent
root = Path("results")
stage = out.parent / (".staging_" + out.name)
if stage.exists():
    shutil.rmtree(stage)
(stage / "figures").mkdir(parents=True)
(stage / "tables").mkdir()

FULL = ["Cao2024", "Muller2025", "Zahirovic2022", "Corcho2026", "Tomopac2", "Li2023", "Domeier2014"]
NAME = {"Cao2024": "Cao et al. (2024)", "Muller2025": "Müller et al. (2025)", "Zahirovic2022": "Zahirovic et al. (2022)",
        "Corcho2026": "Rodriguez Corcho & Zahirovic (2026)", "Tomopac2": "Tomopac2", "Li2023": "Li et al. (2023)",
        "Domeier2014": "Domeier & Torsvik (2014)", "ScoteseWright2018": "Scotese & Wright (2018)", "Scotese2016": "Scotese (2016)",
        "TorsvikCocks2017": "Torsvik & Cocks (2017)", "Wu2024": "Wu et al. (2024)"}
SHORT = {"Cao2024": "Cao 2024", "Muller2025": "Müller 2025", "Zahirovic2022": "Zahirovic 2022", "Corcho2026": "Corcho 2026",
         "Tomopac2": "Tomopac2", "Li2023": "Li 2023", "Domeier2014": "Domeier 2014", "Scotese2016": "Scotese 2016"}
COL = {"Cao2024": "#000000", "Muller2025": "#D55E00", "Zahirovic2022": "#E69F00", "Corcho2026": "#AA4499", "Tomopac2": "#44AA99",
       "Li2023": "#777777", "Domeier2014": "#0072B2", "Scotese2016": "#009E73"}
LS = {"Cao2024": "-", "Muller2025": "--", "Zahirovic2022": "-.", "Corcho2026": ":", "Tomopac2": (0, (5, 1, 1, 1)),
      "Li2023": "-", "Domeier2014": "--", "Scotese2016": ":"}
MK = {"Cao2024": "o", "Muller2025": "s", "Zahirovic2022": "^", "Li2023": "D", "Scotese2016": "v"}
cfg = {"figures": {"format": ["png"], "dpi": 300, "width_mm": 180, "min_font_pt": 8, "font_pt": 8}}
figures.style(cfg)
plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8})
W = 180 / 25.4
checks = []
OWN = {}                     # check of the figures drawn here: their path -> (width mm, height mm, smallest lettering pt, problems)


def save(fig, name):
    size = (fig.get_figwidth() * 25.4, fig.get_figheight() * 25.4, figures.smallest_font(fig))
    p, problems = figures._save(fig, stage / "figures", name, cfg, print)
    checks.extend(f"{name}: {x}" for x in problems)
    OWN[str(p)] = size + (problems,)
    return p


MIN_PT, MAX_MM, MIN_DPI = 8.0, 180.0, 300.0   # lettering at least 8 pt at final size, at most full page width, 300 dpi
AUDIT = []


def audit(n, prefix, src):
    """Check one figure taken into the paper: final width, resolution, smallest lettering and the lettering problems
    found when it was drawn (figures._save; figures_check.csv beside the figure)."""
    from PIL import Image
    src = Path(src)
    if str(src) in OWN:
        w, h, small, problems = OWN[str(src)]
        dpi = cfg["figures"]["dpi"]
    else:
        c = figures.read_check(src)
        if c is None or not pd.notna(c.get("width_mm")):
            AUDIT.append(dict(figure=f"{prefix}{n}", source=str(src), width_mm=None, dpi=None, smallest_font_pt=None,
                              problems="not checked: draw it again with plateqc 0.10.0 or later and the scripts of the paper"))
            checks.append(f"Figure {prefix}{n}: not checked ({src})")
            return
        w, h, dpi = float(c["width_mm"]), float(c["height_mm"]), float(c["dpi"])
        small = float(c["smallest_font_pt"]) if pd.notna(c.get("smallest_font_pt")) else None
        problems = [x for x in str(c.get("problems") if pd.notna(c.get("problems")) else "").split("; ") if x]
    px = Image.open(src).size[0]
    eff_dpi = px / (w / 25.4)
    bad = list(problems)
    if small is not None and small < MIN_PT - 1e-6:
        bad.append(f"smallest lettering {small:.1f} pt (< {MIN_PT:g} pt)")
    if w > MAX_MM + 0.5:
        bad.append(f"{w:.0f} mm wide (> {MAX_MM:g} mm)")
    if eff_dpi < MIN_DPI - 1:
        bad.append(f"{eff_dpi:.0f} dpi (< {MIN_DPI:g})")
    AUDIT.append(dict(figure=f"{prefix}{n}", source=str(src), width_mm=round(w, 1), dpi=round(eff_dpi),
                      smallest_font_pt=None if small is None else round(small, 1), problems="; ".join(bad)))
    checks.extend(f"Figure {prefix}{n}: {x}" for x in bad)


def quality(m):
    return pd.read_csv(root / m / tag / "quality.csv")


# ---------------------------------------------------------------- tables and figures of the report
blocks = json.loads((report / "report_blocks.json").read_text())
TABLES = {b["key"]: pd.DataFrame(b["rows"], columns=b["columns"]) for b in blocks if b["type"] == "table"}
REPORT_FIG = {"f1": "quality_through_time.png", "f2": "criterion_scores_by_model.png", "era": "quality_by_era.png",
              "loss": "loss_by_criterion.png", "lat": "Li2023_criterion_paleolatitude.png", "arc": "Domeier2014_criterion_arc_magmatism.png",
              "maps": "Cao2024_worst_times_maps.png"}
for k in ("phan", "neo", "full", "lp", "prot", "meso", "line"):
    REPORT_FIG[k] = f"comparison_{k}.png"
FIGS = {k: report / "figures" / v for k, v in REPORT_FIG.items()}
maps = Path(f"results/reports/paper_maps_{tag}")        # drawn by notes/paper/map_figures.py
for k, v in (("anatomy", "anatomy_of_a_reconstruction.png"), ("arcmap", "arc_record_380Ma.png"), ("maps", "weakest_time_by_era.png"),
             ("speeds", "block_speeds_through_time.png"), ("cryo", "cryogenian_two_models.png")):
    if not (maps / v).exists():
        sys.exit(f"missing {maps / v}: run notes/paper/map_figures.py {tag}, notes/paper/block_speeds.py {tag} and notes/paper/cryogenian.py {tag} first")
    FIGS[k] = maps / v

# ---------------------------------------------------------------- tables made here
crit = pd.read_csv(root / "Muller2025" / tag / "criteria.csv")
WHAT = {
    "topology": ("internal", "plate polygons tile the globe without gaps or overlaps; every subduction zone has a polarity; no boundary with a plate on one side only"),
    "boundary_kinematics": ("internal", "relative motion across a boundary agrees with its type: ridges diverge, subduction zones converge, transforms slip (0.5-2 cm/yr of the wrong sense tolerated and failed)"),
    "continental_overlap": ("internal", "continental blocks of different plates overlap no deeper than tight fits of stretched margins (150-300 km)"),
    "crust_on_plate": ("internal", "continental crust moves with the rigid plate whose polygon it lies in, read over the stages before and after each time (2-10 cm/yr; 100 km next to the plate's outline left out)"),
    "kinematic_continuity": ("internal", "the velocity of a plate changes smoothly from one stage pole to the next (5-15 cm/yr jumps)"),
    "paleolatitude": ("observational", "paleolatitude of each paleomagnetic site against its pole (Global Paleomagnetic Database; misfit beyond A95, 5-25°)"),
    "arc_magmatism": ("observational", "arc-type igneous rocks (SiO2 >= 56 wt%, Nb/Nb* <= 0.5) lie within reach of a trench on its upper plate (600-1500 km)"),
    "boundary_rates": ("internal", "spreading and convergence rates within plausible bounds (20-30 cm/yr)"),
    "declination": ("observational", "orientation of a plate against the declinations of at least three agreeing site cells (10-40° beyond the uncertainty)"),
    "driving_forces": ("internal", "plates move as slab pull balanced by mantle drag requires (Clennett et al., 2023), relative to the present-day level"),
    "plate_speed": ("internal", "RMS plate speed below tectonic speed limits (continental 10-15, oceanic 20-30 cm/yr; Zahirovic et al., 2015)"),
    "seafloor_spreading": ("observational", "conjugate seafloor isochrons, of which at least one is preserved, coincide when reconstructed (100-500 km)"),
    "climate_lithology": ("observational", "evaporites, tillites, bauxites and carbonate platforms lie in their climate belts (Boucot et al., 2013; Zahirovic et al., 2022)"),
    "hotspot_tracks": ("observational", "volcanic provinces lie near their hot spot at their eruption age, allowing 0.5 cm/yr of plume motion (Johansson et al., 2018)"),
    "net_rotation": ("internal", "net lithospheric rotation below 0.25°/Myr"),
    "trench_migration": ("internal", "trench-normal migration speeds below 3-10 cm/yr"),
    "arc_zircon": ("observational", "igneous zircons (Wu et al., 2023) lie within reach of a trench, tested like arc magmatism"),
    "detrital_zircon": ("observational", ("detrital zircon age spectra of convergent-margin type lie near a trench (K. Li et al., 2026; Puetz et al., 2024; Cawood et al., 2012)" if ONEDZ else
                        "detrital zircon age spectra of convergent-margin type lie near a trench (Puetz et al., 2024; Cawood et al., 2012)")),
    "metamorphism": ("observational", "low and intermediate thermobaric ratios lie near trenches and convergent boundaries"),
    "ophiolites": ("observational", "supra-subduction ophiolites (Furnes et al., 2014) lie near a trench at their formation age"),
}
FRAME_ONLY = {"driving_forces", "hotspot_tracks", "net_rotation", "trench_migration"}
W_PALEO = pd.read_csv(root / "Cao2024" / tag / "criteria.csv").set_index("criterion")["weight"]           # full plates, paleomagnetic frame
W_CONT = pd.read_csv(root / "Cao2024_continents" / tag / "criteria.csv").set_index("criterion")["weight"]  # continental motion only
n_paleo, n_cont = int((W_PALEO > 0).sum()), int((W_CONT > 0).sum())


def _w(series, c):
    """A weight for the table, or a dash where the criterion is not scored in that set."""
    v = float(series.get(c, 0.0))
    return f"{v:.3f}" if v > 0 else "-"


crit_tab = pd.DataFrame([{"Criterion": figures.LABELS.get(r.criterion, r.criterion), "Rank": int(r.rank),
                          f"Weight, mantle frame ({len(crit)})": f"{r.weight:.3f}",
                          f"Weight, paleomagnetic frame ({n_paleo})": _w(W_PALEO, r.criterion),
                          f"Weight, continents only ({n_cont})": _w(W_CONT, r.criterion),
                          "Kind": WHAT[r.criterion][0] + (", mantle frames only" if r.criterion in FRAME_ONLY else ""),
                          "What is tested (score 1 to 0 between the values given)": WHAT[r.criterion][1]} for r in crit.itertuples()])
DATA = [("Paleomagnetic poles", "Global Paleomagnetic Database (gpmdb.net), Q >= 3, A95 <= 16°", 9971, "0-3470"),
        ("Arc-type igneous rocks", "whole-rock geochemistry distributed with Cao et al. (2024)", 8669, "0-2010"),
        ("Igneous zircon U-Pb ages", "Wu et al. (2023)", 15240, "0-1799"),
        ("Metamorphic zircon U-Pb ages", "Wu et al. (2023)", 5338, "0-1799"),
        ("Detrital zircon samples", "OneDZ (K. Li et al., 2026) and Puetz et al. (2024), convergent category", 4028, "1-3415") if ONEDZ else
        ("Detrital zircon samples", "Puetz et al. (2024)", 1696, "1-3415"),
        ("Metamorphic thermobaric ratios", "distributed with Cao et al. (2024)", 275, "5-2009"),
        ("Ophiolites", "Furnes et al. (2014)", 77, "4-550"),
        ("Seafloor isochron points", "Seton et al. (2020), release of Zahirovic et al. (2022)", 63545, "5-200"),
        ("Climate-sensitive lithologies", "Boucot et al. (2013)", 3614, "14-524"),
        ("Carbonate platforms", "Zahirovic et al. (2022)", 730, "6-488"),
        ("Volcanic provinces", "Johansson et al. (2018)", 2548, "0-650")]
data_tab = pd.DataFrame(DATA, columns=["Observations", "Source", "Number", "Age range (Ma)"])

INTERVALS = [(0, 66), (66, 145), (145, 252), (252, 359), (359, 410), (410, 541), (541, 1000), (1000, 1800), (1800, 2001)]
rows = []
for c in ("boundary_kinematics", "arc_magmatism", "arc_zircon", "driving_forces"):
    for m in FULL:
        q = quality(m)
        if "s_" + c not in q or q["s_" + c].isna().all():
            continue
        if c == "driving_forces" and m in ("Cao2024", "Li2023", "Domeier2014"):
            continue                                           # not a mantle frame: not scored
        row = {"Criterion": figures.LABELS.get(c, c), "Model": SHORT[m]}
        for a, b in INTERVALS:
            x = q[(q.time >= a) & (q.time < b)]
            row[f"{b - (1 if b == 2001 else 0)}-{a} Ma"] = f"{x['s_' + c].mean():.2f}" if len(x) > 0.5 * (min(b, q.time.max() + 1) - a) and len(x) > 5 else ""
        rows.append(row)
interval_tab = pd.DataFrame(rows)

EDI_MODELS = ["Cao2024", "Li2023", "Scotese2016"]
P = {m: edi.poles(root / m / tag) for m in EDI_MODELS}
edi_rows = []
for m in EDI_MODELS:
    for name, a, b in edi.PERIODS:
        if (P[m]["age"].between(a, b)).sum() < 8:
            continue
        s = edi.summary(P[m], name, a, b)
        edi_rows.append(s | {"model": m})
E = pd.DataFrame(edi_rows)
fmt = lambda v, d=0: "" if not np.isfinite(v) else f"{v:.{d}f}"
edi_tab = pd.DataFrame([{"Model": SHORT[r.model], "Period": r.period, "Poles": r.poles, "Median misfit (°)": fmt(r.misfit_median),
                         "Below 0.5 (%)": fmt(r.below_half), "One plate, ≤2 Myr: median angle (°) (pairs)": f"{fmt(r.one_plate_2myr)} ({r.one_plate_2myr_n})",
                         "Two plates, ≤2 Myr: median angle (°) (pairs)": f"{fmt(r.two_plates_2myr)} ({r.two_plates_2myr_n})",
                         "Two plates within 30° (%)": fmt(r.two_plates_within30)} for r in E.itertuples()])
edi_rock = pd.DataFrame([{"Model": SHORT[r.model], "Period": r.period,
                          "Igneous pairs, one plate, ≤5 Myr: median angle (°) (pairs)": f"{fmt(r.igneous_pairs_5myr)} ({r.igneous_pairs_n})",
                          "Sedimentary pairs: median angle (°) (pairs)": f"{fmt(r.sedimentary_pairs_5myr)} ({r.sedimentary_pairs_n})",
                          "Igneous poles: median misfit (°) (poles)": f"{fmt(r.igneous_misfit)} ({r.igneous_n})",
                          "Sedimentary poles: median misfit (°) (poles)": f"{fmt(r.sedimentary_misfit)} ({r.sedimentary_n})"} for r in E.itertuples()])
cq = []
pc = P["Cao2024"]
for name, a, b in edi.PERIODS:
    s5 = edi.pair_angles(pc, a, b, 5.0)
    s5 = s5[s5.same]
    for lab, sel in (("both of quality 5 or more", (s5.q_i >= 5) & (s5.q_j >= 5)), ("both of quality 3", (s5.q_i <= 3) & (s5.q_j <= 3))):
        x = s5[sel]
        cq.append({"Period": name, "Pairs of one plate, ≤5 Myr": lab, "Median angle (°)": fmt(np.median(x.angle)) if len(x) else "", "Pairs": len(x)})
edi_q = pd.DataFrame(cq)
frame = pd.read_csv(root / "Cao2024" / tag / "paleomag_frame.csv")
frame = frame[frame.time.between(530, 650)]
edi_frame = pd.DataFrame([{"Window centre (Ma)": int(t.time), "Poles": int(t.n_poles), "Plates": int(t.n_plates),
                           "Mean pole off the spin axis (°)": f"{t.offset_deg:.0f}" + (" *" if t.significant else ""),
                           "Median misfit (°)": f"{t.misfit_median_deg:.0f}", "Median misfit, common rotation removed (°)": f"{t.misfit_median_frame_corrected_deg:.0f}"}
                          for t in frame.itertuples()])
# paleolatitude of the continents, model against model (notes/paper/paleolatitude_spread.py): median difference from
# the paleomagnetic frame of Cao et al. (2024) and from the mantle frame of Zahirovic et al. (2022), by interval
LSD = Path("results/reports/paleolatitude_spread")
la = pd.read_csv(LSD / "paleolatitude_spread.csv")
lb = pd.read_csv(LSD / "paleolatitude_spread_vs_Zahirovic2022_as_distributed.csv")
NAMES = SHORT | {"ScoteseWright2018": "Scotese & Wright 2018", "TorsvikCocks2017": "Torsvik & Cocks 2017", "Wu2024": "Wu 2024"}
LIV = [("90-0 Ma", 0, 90), ("250-100 Ma", 100, 250), ("410-260 Ma", 260, 410), ("540-420 Ma", 420, 540)]
rows = []
for name in ["Cao2024", "Muller2025", "Zahirovic2022", "Corcho2026", "Tomopac2", "ScoteseWright2018", "Scotese2016",
             "TorsvikCocks2017", "Wu2024"]:
    for frame in ("paleomag", "as distributed"):
        if frame == "as distributed" and (name in ("ScoteseWright2018", "Scotese2016", "Cao2024", "Wu2024")):
            continue                                          # one frame only: the PALEOMAP models in their hybrid frame
        a = la[(la.model == name) & (la.frame == frame)]
        b = lb[(lb.model == name) & (lb.frame == frame)]
        if not len(a) and not len(b):
            continue
        row = {"Model": NAMES[name], "Frame": "hot spots to 95 Ma, then paleomagnetic" if name.startswith("Scotese") else "moving hot spots to 70 Ma (corrected 20-70 Ma), then paleomagnetic" if name == "Wu2024"
               else "paleomagnetic" if frame == "paleomag" else "mantle (as distributed)"}
        for lab, lo, hi in LIV:
            x = a[(a.age >= lo) & (a.age <= hi)]["median"]
            y = b[(b.age >= lo) & (b.age <= hi)]["median"]
            row[lab] = "" if not len(x) else f"{x.median():.1f} / {y.median():.1f}" if len(y) else f"{x.median():.1f} / -"
        rows.append(row)
latspread = pd.DataFrame(rows)
# the frame of each model against the global apparent polar wander path of Vaes et al. (2023) (notes/paper/apwp_check.py)
ap = pd.read_csv(LSD / "apwp_check.csv")
rows = []
for (name, frame), g in ap.groupby(["model", "frame"], sort=False):
    y, o = g[g.age < 95], g[g.age >= 95]
    rows.append({"Model": NAMES[name], "Frame": "hot spots to 95 Ma, then paleomagnetic" if name.startswith("Scotese") else "moving hot spots to 70 Ma (corrected 20-70 Ma), then paleomagnetic" if name == "Wu2024"
                 else "paleomagnetic" if frame == "paleomag" else "mantle (as distributed)",
                 "95-0 Ma: median angle (°)": f"{y.angle.median():.1f}", "95-0 Ma: within A95 (%)": f"{100 * (y.angle <= y.a95).mean():.0f}",
                 "320-95 Ma: median angle (°)": f"{o.angle.median():.1f}" if len(o) else "",
                 "320-95 Ma: within A95 (%)": f"{100 * (o.angle <= o.a95).mean():.0f}" if len(o) else ""})
apwp_tab = pd.DataFrame(rows)
TABLES.update({"criteria": crit_tab, "data": data_tab, "intervals": interval_tab, "edi": edi_tab, "edi_rock": edi_rock,
               "edi_q": edi_q, "edi_frame": edi_frame, "latspread": latspread, "apwp": apwp_tab})

# ---------------------------------------------------------------- figures drawn here
# (1) the record of plate boundaries through time
fig, axes = plt.subplots(3, 2, figsize=(W, 0.95 * W), sharey="row",
                         gridspec_kw=dict(width_ratios=[0.8, 1.2], wspace=0.06, hspace=0.12, left=0.075, right=0.99, top=0.9, bottom=0.07))
SER = [("boundary_kinematics", "Boundary kinematics", FULL), ("arc_magmatism", "Arc magmatism", FULL),
       ("driving_forces", "Driving forces", ["Muller2025", "Zahirovic2022", "Corcho2026", "Tomopac2"])]
for i, (c, lab, models) in enumerate(SER):
    for j, (lo, hi) in enumerate(((541, 2001), (0, 541))):      # old to young from left to right
        ax = axes[i, j]
        for m in models:
            q = quality(m)
            if "s_" + c not in q:
                continue
            s = q[(q.time >= lo) & (q.time < hi)].sort_values("time")
            if s["s_" + c].notna().sum() < 5:
                continue
            y = s["s_" + c].rolling(11 if lo < 541 else 31, center=True, min_periods=3).mean()   # wider before 541 Ma, where data are sparse
            ax.plot(s["time"], y, color=COL[m], ls=LS[m], lw=1.0, label=SHORT[m])
        ax.set_xlim(hi - 1, lo)
        ax.set_xticks([1800, 1400, 1000, 600] if lo == 541 else [500, 400, 300, 200, 100, 0])
        ax.set_ylim(0.2 if c == "arc_magmatism" else 0.4, 1.02)
        if j == 0:
            ax.set_ylabel(f"{lab} score")
        if i < 2:
            ax.tick_params(labelbottom=False)
        else:
            ax.set_xlabel("Age (Ma)")
        figures._letter(ax, 2 * i + j, x=0.015)
h, l = axes[1, 1].get_legend_handles_labels()
for h_, l_ in zip(*axes[1, 0].get_legend_handles_labels()):
    if l_ not in l:
        h.append(h_); l.append(l_)
fig.legend(h, l, loc="upper center", bbox_to_anchor=(0.53, 0.995), ncol=4, frameon=False, handlelength=2.6, columnspacing=1.2)
FIGS["boundaries"] = save(fig, "boundary_record_through_time")

# (2) the Ediacaran poles
fig, axes = plt.subplots(1, 3, figsize=(W, 0.46 * W), gridspec_kw=dict(wspace=0.32, left=0.07, right=0.99, top=0.88, bottom=0.27))
per = [p[0] for p in edi.PERIODS]
ax = axes[0]
pos, data, cols = [], [], []
for k, (name, a, b) in enumerate(edi.PERIODS):
    s5 = edi.pair_angles(pc, a, b, 5.0)
    s5 = s5[s5.same]
    for d_, (kind, col) in enumerate((("igneous", "#D55E00"), ("sedimentary", "#0072B2"))):
        x = s5[(s5.kind_i == kind) & (s5.kind_j == kind)].angle.values
        pos.append(k + (d_ - 0.5) * 0.36)
        data.append(x if len(x) else [np.nan])
        cols.append(col)
bp = ax.boxplot(data, positions=pos, widths=0.3, patch_artist=True, showfliers=False, medianprops=dict(color="k", lw=1.0))
for patch, col, hatch in zip(bp["boxes"], cols, ["", "///"] * len(per)):
    patch.set_facecolor(col)
    patch.set_alpha(0.55)
    patch.set_hatch(hatch)
ax.set_xticks(range(len(per)))
ax.set_xticklabels(per, rotation=90, ha="center")
ax.set_ylabel("Angle between two poles (°)")
ax.set_ylim(0, 95)
figures._letter(ax, 0, x=0.03)
ax = axes[1]
for m in EDI_MODELS:
    e = E[E.model == m].set_index("period")
    x = [per.index(p) for p in e.index]
    ax.plot(x, e["two_plates_2myr"], color=COL[m], ls=LS[m], marker=MK[m], ms=4, lw=1.0, label=SHORT[m])
    ax.plot(x, e["one_plate_2myr"], color=COL[m], ls=LS[m], marker=MK[m], ms=4, lw=1.0, mfc="white")
ax.axhline(60, color="0.5", lw=0.8, ls=(0, (2, 2)))
ax.text(3.3, 61.5, "random", ha="right", va="bottom", color="0.35")
ax.set_xticks(range(len(per)))
ax.set_xticklabels(per, rotation=90, ha="center")
ax.set_xlim(-0.3, 3.3)
ax.set_ylim(0, 75)
ax.set_ylabel("Median angle, ages ≤2 Myr apart (°)")
figures._letter(ax, 1, x=0.03)
ax = axes[2]
for m in EDI_MODELS:
    e = E[E.model == m].set_index("period")
    x = np.array([per.index(p) for p in e.index])
    ax.plot(x, e["igneous_misfit"], color=COL[m], ls=LS[m], marker=MK[m], ms=4, lw=1.0)
    ax.plot(x, e["sedimentary_misfit"], color=COL[m], ls=LS[m], marker=MK[m], ms=4, lw=1.0, mfc="white")
ax.set_xticks(range(len(per)))
ax.set_xticklabels(per, rotation=90, ha="center")
ax.set_xlim(-0.3, 3.3)
ax.set_ylim(0, 32)
ax.set_ylabel("Median paleolatitude misfit (°)")
from matplotlib.lines import Line2D  # noqa: E402
hs = [bp["boxes"][0], bp["boxes"][1]] + [Line2D([], [], color=COL[m], ls=LS[m], marker=MK[m], ms=4, lw=1.0) for m in EDI_MODELS]
fig.legend(hs, ["Igneous pairs", "Sedimentary pairs"] + [SHORT[m] for m in EDI_MODELS], loc="upper center", bbox_to_anchor=(0.53, 0.995),
           ncol=5, frameon=False, handlelength=2.0, columnspacing=1.0)
figures._letter(ax, 2, x=0.03)
FIGS["ediacaran"] = save(fig, "ediacaran_poles")

# ---------------------------------------------------------------- the text
def parse(path):
    """Blocks of a text file; figures and tables keep their keys, numbers come later."""
    meta, out_, para = {}, [], []
    section = None

    def flush():
        if para:
            out_.append({"type": "ref" if section == "References" else "p", "text": " ".join(para).strip()})
            para.clear()
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        s = line.rstrip()
        if s.startswith("% "):
            k, v = s[2:].split(":", 1)
            meta[k.strip()] = v.strip()
        elif s.startswith("### "):
            flush()
            t = s[4:]
            mk = re.search(r"\{#(\w+)\}$", t)
            out_.append({"type": "h3", "text": re.sub(r"\s*\{#\w+\}$", "", t), "anchor": mk.group(1) if mk else None})
        elif s.startswith("## "):
            flush()
            section = s[3:]
            out_.append({"type": "h2", "text": section})
        elif s.startswith("- ") and section == "Key Points":
            flush()
            out_.append({"type": "kp", "text": s[2:]})
        elif s.startswith("@fig:") or s.startswith("@table:"):
            flush()
            kind, key, cap = (s[1:].split(":", 2) + [""])[:3]
            out_.append({"type": "fig" if kind == "fig" else "table", "key": key.strip(), "caption": cap.strip()})
        elif not s.strip():
            flush()
        else:
            para.append(s.strip())
    flush()
    return meta, out_


pmeta, pblocks = parse(here / "paper.md")
smeta, sblocks = parse(here / "supplement.md")
fignum = {}
for b in pblocks:
    if b["type"] == "fig" and b["key"] not in fignum:
        fignum[b["key"]] = str(len(fignum) + 1)
sfig, stab, stext = {}, {}, {}
for b in sblocks:
    if b["type"] == "fig":
        sfig[b["key"]] = f"S{len(sfig) + 1}"
    elif b["type"] == "table":
        stab[b["key"]] = f"S{len(stab) + 1}"
    elif b["type"] == "h3" and b.get("anchor"):
        stext[b["anchor"]] = re.match(r"Text (S\d+)", b["text"]).group(1)
missing = []


def resolve(text):
    def rep(mo):
        kind, key = mo.group(1), mo.group(2)
        table = {"fig": fignum, "sfig": sfig, "tab": stab, "text": stext}[kind]
        if key not in table:
            missing.append(f"{kind}:{key}")
            return f"[{kind}:{key}?]"
        return {"fig": "Figure ", "sfig": "Figure ", "tab": "Table ", "text": "Text "}[kind] + table[key]
    return re.sub(r"\{(fig|sfig|tab|text):([\w-]+)\}", rep, text)


def render(meta, blks, numbers, prefix, name):
    """Blocks for build_docx.js and a Markdown file."""
    J = [dict(type="h1", text=meta["title"])]
    md = [f"# {meta['title']}", ""]
    for k in ("authors", "affiliations", "corresponding", "running"):
        if k in meta:
            J.append(dict(type="byline", text=meta[k]))
            md += [meta[k], ""]
    for b in blks:
        t = b["type"]
        if t in ("h2", "h3"):
            J.append(dict(type=t, text=b["text"]))
            md += [("## " if t == "h2" else "### ") + b["text"], ""]
        elif t in ("p", "ref", "kp"):
            txt = resolve(b["text"])
            J.append(dict(type=t, text=txt))
            md += [("- " if t == "kp" else "") + txt, ""]
        elif t == "fig":
            n = numbers["fig"][b["key"]]
            src = FIGS[b["key"]]
            audit(n, prefix, src)
            dst = f"figures/Figure_{n}.png"
            shutil.copy(src, stage / dst)
            cap = resolve(b["caption"])
            J.append(dict(type="fig", number=n, file=dst, caption=cap))
            md += [f"![Figure {n}]({dst})", "", f"**Figure {n}.** {cap}", ""]
        elif t == "table":
            n = numbers["tab"][b["key"]]
            tab = TABLES[b["key"]]
            tab.to_csv(stage / "tables" / f"Table_{n}.csv", index=False)
            cap = resolve(b["caption"])
            J.append(dict(type="table", number=n, caption=cap, key=b["key"], columns=[str(c) for c in tab.columns],
                          rows=[[str(v) for v in r] for r in tab.values]))
            md += [f"**Table {n}.** {cap}", "", "| " + " | ".join(map(str, tab.columns)) + " |", "|" + "---|" * len(tab.columns)]
            md += ["| " + " | ".join(map(str, r)) + " |" for r in tab.values] + [""]
    (stage / f"{name}_blocks.json").write_text(json.dumps(J, indent=1, ensure_ascii=False))
    (stage / f"{name}.md").write_text("\n".join(md), encoding="utf-8")


render(pmeta, pblocks, {"fig": fignum, "tab": {}}, "", PAPER)
render(smeta, sblocks, {"fig": sfig, "tab": stab}, "S", SUPP)
pd.DataFrame(AUDIT).to_csv(stage / f"figure_check_v{VERSION}.csv", index=False)
words = sum(len(re.sub(r"\{[^}]*\}", "x", b["text"]).split()) for b in pblocks if b["type"] == "p")
caps = sum(len(b["caption"].split()) for b in pblocks if b["type"] == "fig")
abstract = next((b for i, b in enumerate(pblocks) if b["type"] == "p" and pblocks[i - 1].get("text") == "Abstract"), None)
pls = next((b for i, b in enumerate(pblocks) if b["type"] == "p" and pblocks[i - 1].get("text") == "Plain Language Summary"), None)
kps = [b["text"] for b in pblocks if b["type"] == "kp"]
js = Path(__file__).resolve().parents[1] / "reports" / "build_docx.js"
if shutil.which("node"):
    for name in (PAPER, SUPP):
        subprocess.run(["node", str(js), str(stage), str(stage / f"{name}.docx"), f"{name}_blocks.json"], check=True)
else:                                                # the Word files are made where node and its package docx are
    print("node not found: no Word files; make them with  node notes/reports/build_docx.js", out, f"{out}/{PAPER}.docx {PAPER}_blocks.json  (and supplement)")
if out.exists():
    for f in out.iterdir():           # files kept beside the paper that the build does not write (cover letter, reviewers)
        earlier = f.stem.startswith(STEM) and f.suffix in (".docx", ".pdf") and not f.stem.endswith(f"_v{VERSION}")
        if f.is_file() and not f.name.startswith(".") and not f.name.startswith("~$") \
                and (earlier or not f.stem.startswith(("paper", "supplement", "figure_check", STEM))) \
                and not (stage / f.name).exists():   # earlier versions stay; PDFs of this version are made anew from its .docx
            shutil.copy2(f, stage / f.name)
    old = out.parent / "to_delete" / f"{out.name}_{pd.Timestamp.now():%Y%m%d_%H%M%S}"
    old.parent.mkdir(exist_ok=True)
    shutil.move(str(out), str(old))
    print("previous version moved to", old)
shutil.move(str(stage), str(out))
nref = sum(1 for b in pblocks if b["type"] == "ref")
print(f"written {out}: {len(fignum)} figures, {len(sfig)} figures and {len(stab)} tables in the Supporting Information, {nref} references")
print(f"words: text {words}, figure captions {caps}; publication units about {(words + caps) / 500 + len(fignum):.1f} (AGU: 25 for a research article)")
print(f"abstract {len(abstract['text'].split()) if abstract else '?'} words (< 250), plain language summary {len(pls['text'].split()) if pls else '?'} words (<= 200), "
      f"key points: {[len(k) for k in kps]} characters (<= 140 each)")
print(f"version {VERSION}: {out}/{PAPER}.docx, {SUPP}.docx (PDFs are made from them); figure check {out}/figure_check_v{VERSION}.csv: "
      f"{sum(1 for a in AUDIT if not a['problems'])} of {len(AUDIT)} figures pass (lettering >= {MIN_PT:g} pt, width <= {MAX_MM:g} mm, >= {MIN_DPI:g} dpi)")
print("unresolved references:", sorted(set(missing)) or "none", "| lettering:", checks or "no problems")
