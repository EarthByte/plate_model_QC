"""The G-cubed paper as one zip archive for its co-authors: the manuscript, plateqc, the inputs of the benchmark and
the benchmark runs the paper rests on.

    python notes/paper/make_share_package.py [<run tag>] [<zip>] [--list]

Run from the plate_model_QC folder. <run tag> defaults to full_v0.10.0; <zip> to
~/Documents/GPlates/Liu_etal_G3_plateqc_<run tag>_<yyyymmdd>.zip. --list writes nothing and prints what would go in,
with sizes. The archive holds one folder laid out as the GPlates folder in which the work was done, so that plateqc
and the paper scripts find their inputs at the relative paths they use:

    plate_model_QC/            plateqc (committed files), the sources of the paper (notes/paper/paper.md and
                               supplement.md), the manuscript of the current version, the input data plateqc reads,
                               and the benchmark: the runs of every model, the comparisons, the assessment report
                               and the map figures of the paper
    GPlately-pyGMT-tutorials/  the published plate models as served by GPlately's plate model manager, and the
                               observation compilations plateqc reads

Only one file is written (the zip, first under a temporary name and renamed when complete), so that an interrupted run
leaves no partial archive under the final name and endpoint security sees a single output.
"""
import datetime
import re
import subprocess
import sys
import zipfile
from pathlib import Path

Q = Path(__file__).resolve().parents[2]                  # plate_model_QC
G, TUT = Q.parent, Q.parent / "GPlately-pyGMT-tutorials"
args = [a for a in sys.argv[1:] if not a.startswith("--")]
TAG = args[0] if args else "full_v0.10.0"
STAMP = datetime.date.today().strftime("%Y%m%d")
ROOT = f"Liu_etal_G3_plateqc_{TAG}_{STAMP}"
VERSION = (Q / "notes/paper/VERSION").read_text().strip()
STEM = "Liu_etal_G3_plate_reconstructions"
# the benchmark of the paper (notes/paper/run_benchmark.sh)
FULL = ["Cao2024", "Muller2025", "Zahirovic2022", "Corcho2026", "Tomopac2", "Li2023", "Domeier2014"]
CONT = ["ScoteseWright2018", "Scotese2016", "TorsvikCocks2017", "Wu2024"]
BARE = ["Cao2024", "Muller2025", "Zahirovic2022", "Li2023", "Domeier2014"]
# the plate model manager folders the model files of config/models/*.yaml name, and the models read from data/
PMM = ["cao2024", "muller2025", "zahirovic2022", "domeier2014", "scotese2016", "scotese_and_wright2018",
       "torsvikcocks2017", "muller2022", "merdith2021"]
LOCAL = ["Corcho2026", "Tomopac2", "Li2023", "Wu2024"]
LEAVE_OUT = {".gitignore", "docs/DECISIONS.md"}          # repository housekeeping and the decision record
SKIP_NAMES = {".DS_Store"}
SKIP_SUFFIX = {".pyc", ".nc", ".jpg", ".png", ".pdf", ".sbn", ".sbx", ".cache"}   # rasters, previews, caches


def tracked():
    """Committed files of plate_model_QC as they stand in the working folder (which must hold no uncommitted changes)."""
    git = ["git", "-c", "safe.directory=*", "-C", str(Q)]
    st = subprocess.run(git + ["status", "--porcelain", "--untracked-files=no"], capture_output=True, text=True, check=True).stdout
    if st.strip():
        msg = f"plate_model_QC has uncommitted changes to tracked files; commit them first:\n{st}"
        if "--list" not in sys.argv:
            sys.exit(msg)
        print("(listing anyway)", msg.splitlines()[0])
    out = subprocess.run(git + ["ls-files", "-z"], capture_output=True, text=True, check=True).stdout
    return [Q / f for f in out.split("\0") if f and (Q / f).is_file() and f not in LEAVE_OUT]


def tree(path, skip_suffix=frozenset()):
    """Every file under a folder (or the file itself), without system files, caches and the suffixes given."""
    if path.is_file():
        return [path]
    if not path.is_dir():
        sys.exit(f"missing: {path}")
    return [p for p in sorted(path.rglob("*")) if p.is_file() and p.name not in SKIP_NAMES and "__pycache__" not in p.parts
            and not p.name.startswith("~$") and p.suffix.lower() not in skip_suffix]


files = []                                              # (path on disk, path in the archive)
add = lambda paths: files.extend((p, f"{ROOT}/{p.relative_to(G)}") for p in paths)

# plateqc and the paper
add(tracked())
add([Q / "notes/paper/paper.md", Q / "notes/paper/supplement.md"])
ms = Q / "manuscript"
add([ms / f"{n}{s}" for n in (f"{STEM}_v{VERSION}", f"{STEM}_SI_v{VERSION}") for s in (".docx", ".pdf")])
add([ms / f"figure_check_v{VERSION}.csv"])
add(tree(ms / "figures") + tree(ms / "tables"))
# inputs: the plate models and the observations
for m in LOCAL:
    add(tree(Q / "data/plate_models" / m))
add(tree(Q / "data/Cao_2024_1.8Ga_model_GSF_zenodo"))
add(tree(Q / "data/detrital_zircon"))
for m in PMM:
    add(tree(TUT / "gplately_data" / m, SKIP_SUFFIX))
add([TUT / "Notebooks/pmm_local.py"])
for d in sorted(set(re.findall(r"\.\./GPlately-pyGMT-tutorials/([^\s\"',]+)", (Q / "config/default.yaml").read_text()))):
    if d.split("/")[0] not in ("Notebooks", "gplately_data"):      # every file or folder the datasets name (paths, grids)
        add(tree(TUT / d))
# outputs: the benchmark under TAG
runs = [Q / "results" / m / TAG for m in FULL + CONT] + [Q / "results" / f"{m}_continents" / TAG for m in BARE]
runs += sorted((Q / "results/compare").glob(f"*_{TAG}"))
runs += [Q / "results/reports" / f"plate_model_assessment_{TAG}", Q / "results/reports" / f"paper_maps_{TAG}",
         Q / "results/reports/paleolatitude_spread"]       # paleolatitude_spread.py and apwp_check.py
for r in runs:
    add(tree(r, {".pyc"}))

seen, unique = set(), []
for p, a in files:
    if a not in seen:
        seen.add(a)
        unique.append((p, a))
version = re.search(r'__version__\s*=\s*"([^"]+)"', (Q / "plateqc/__init__.py").read_text()).group(1)
README = f"""The G-cubed paper on testing global plate reconstructions: manuscript, software, inputs and benchmark
({datetime.date.today():%d %B %Y}; plateqc {version}; benchmark runs tagged {TAG}; manuscript version {VERSION})
=====================================================================================================

For the co-authors only. Please do not pass this archive on before the paper and the repository are public.

What is here
------------
plate_model_QC/manuscript/           the manuscript ({STEM}_v{VERSION}.docx / .pdf), its Supporting Information
                                     ({STEM}_SI_v{VERSION}), the figure and table files, and figure_check_v{VERSION}.csv
                                     (size, resolution and smallest lettering of every figure against AGU's guidelines).
plate_model_QC/notes/paper/          the sources of the paper (paper.md, supplement.md) and the scripts that make its
                                     figures, tables and Word files (build_paper.py, map_figures.py, block_speeds.py,
                                     cryogenian.py, paleolatitude_spread.py, apwp_check.py) and run the whole benchmark
                                     (run_benchmark.sh).
plate_model_QC/results/              the benchmark: one run per model at 1 Myr steps (<model>/{TAG}/: report.md and
                                     report.html, quality.csv, criteria.csv, issues, figures), the five full-plate models
                                     once more without their plate boundaries (<model>_continents/), the comparison
                                     groups (compare/*_{TAG}), the assessment report of all models
                                     (reports/plate_model_assessment_{TAG}), the map figures of the paper
                                     (reports/paper_maps_{TAG}) and the comparison of paleolatitudes and reference frames
                                     (reports/paleolatitude_spread).
plate_model_QC/                      plateqc itself (plateqc/, config/, docs/, tests/, tools/; README.md is the guide)
                                     and the input data it reads (data/).
GPlately-pyGMT-tutorials/            the published plate models as GPlately's plate model manager serves them
                                     (gplately_data/), read offline through Notebooks/pmm_local.py, and the observation
                                     compilations (data/).

The software is MIT licensed. The published models and data sets keep their own licences; cite their sources (in the
paper and in plate_model_QC/docs/METHODS.md) when using them.

How to run the benchmark again
------------------------------
Python 3.11 or later with pygplates, gplately, plate-model-manager, numpy, scipy, pandas, shapely, pyyaml,
matplotlib and pygmt. From {ROOT}/plate_model_QC:

    bash notes/paper/run_benchmark.sh mytag 8         # all models, comparisons, report and paper figures; 8 cores

A single model:

    python -m plateqc run config/models/Cao2024.yaml --nproc 8 --tag mytag

How to build the manuscript
---------------------------
From {ROOT}/plate_model_QC, after the benchmark (node with its package docx makes the Word files):

    python notes/paper/build_paper.py {TAG}
"""
total = sum(p.stat().st_size for p, _ in unique)
if "--list" in sys.argv:
    groups = {}
    for p, a in unique:
        parts = a.split("/")
        k = "/".join(parts[1:4]) if parts[2] in ("results", "data", "gplately_data") else "/".join(parts[1:3])
        groups[k] = groups.get(k, 0) + p.stat().st_size
    for k, v in sorted(groups.items()):
        if v > 1e6:
            print(f"{v / 1e6:9.1f} MB  {k}")
    print(f"{len(unique)} files, {total / 1e6:.0f} MB before compression")
    sys.exit()
out = Path(args[1]).expanduser() if len(args) > 1 else G / f"{ROOT}.zip"
tmp = out.with_name(out.name + ".part")
with zipfile.ZipFile(tmp, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6, allowZip64=True) as z:
    z.writestr(f"{ROOT}/README.txt", README)
    for k, (p, a) in enumerate(unique, 1):
        z.write(p, a)
        if k % 1000 == 0:
            print(f"  {k} of {len(unique)} files", flush=True)
tmp.replace(out)
with zipfile.ZipFile(out) as z:
    bad = z.testzip()
print(f"written {out}: {len(unique) + 1} files, {total / 1e6:.0f} MB before compression, {out.stat().st_size / 1e6:.0f} MB zipped;"
      f" {'archive tested, no errors' if bad is None else 'CORRUPT MEMBER ' + bad}")
