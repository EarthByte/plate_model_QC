"""THE EVALUATED RUNS AND COMPARISONS OF THE BENCHMARK AS ONE ARCHIVE FOR A DATA REPOSITORY.

    python notes/paper/make_public_runs.py <tag> [out.zip] [without=<model>,<model>]

From results/<model>/<tag>/ of every model evaluated under the tag: the tables of scores and what they rest on
(criteria.csv, quality.csv, metrics.csv, episodes.csv, diagnostic_episodes.csv, recommendations.csv, slab_pull.csv,
against_slab_pull.csv, paleomag_frame.csv, paleomag_hemisphere.csv, paleomag_plates.csv), the report (report.md) and the
record of the run (run_config.yaml, run_manifest.json, with folder names of the machine taken out). From
results/compare/<group>_<tag>/: compare_criteria.csv, compare_quality.csv, report.md. The tables of single observations
(data_*.csv.gz) are left out: they repeat entries of the published compilations, which keep their own licences, and a run
of the software on those compilations writes them again. One zip is written (default
results/reports/plateqc_benchmark_full_v<released version>.zip), with a README.txt. without=: models evaluated under the tag that are not part
of the benchmark.
"""
import glob
import os
import re
import sys
import zipfile

opts = dict(a.split("=", 1) for a in sys.argv[1:] if "=" in a)
args = [a for a in sys.argv[1:] if "=" not in a]
tag = args[0]
released = re.search(r'__version__\s*=\s*"([^"]+)"', open("plateqc/__init__.py", encoding="utf8").read()).group(1)
made = tag.split("_v")[-1]
NAME = f"plateqc_benchmark_full_v{released}"                 # the archive and its top folder carry the released version
out = args[1] if len(args) > 1 else f"results/reports/{NAME}.zip"
WITHOUT = set(x for x in opts.get("without", "").split(",") if x)
RUN = ["criteria.csv", "quality.csv", "metrics.csv", "episodes.csv", "diagnostic_episodes.csv", "recommendations.csv",
       "slab_pull.csv", "against_slab_pull.csv", "paleomag_frame.csv", "paleomag_hemisphere.csv", "paleomag_plates.csv",
       "report.md", "run_config.yaml", "run_manifest.json"]
CMP = ["compare_criteria.csv", "compare_quality.csv", "report.md"]


def clean(text):
    """Folder names of the machine the run was made on are taken out: paths begin at the folder they name last."""
    return re.sub(r"(/Users|/home|/sessions)/[^\s\"',]*?/(plate_model_QC|GPlately-pyGMT-tutorials)/", r"\2/", text)


runs = sorted(glob.glob(f"results/*/{tag}"))
groups = sorted(glob.glob(f"results/compare/*_{tag}"))
if not runs:
    sys.exit(f"no run under the tag {tag}")
same = "" if made == released else (f" The runs record plateqc {made}, the number version {released} had while they were made;"
                                    f" the scoring of {released} is unchanged.")
os.makedirs(os.path.dirname(out), exist_ok=True)
tmp = out + ".tmp"
n = 0
with zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as z:
    models = []
    for r in runs:
        model = r.split("/")[1]
        if model in ("compare", "reports") or model in WITHOUT:
            continue
        models.append(model)
        for f in RUN:
            p = os.path.join(r, f)
            if not os.path.exists(p):
                continue
            arc = f"{NAME}/runs/{model}/{f}"
            if f in ("run_manifest.json", "run_config.yaml", "report.md"):
                z.writestr(arc, clean(open(p, encoding="utf8").read()))
            else:
                z.write(p, arc)
            n += 1
    names = []
    for g in groups:
        name = os.path.basename(g)[:-len("_" + tag)]           # the group's name without the run tag
        names.append(name)
        for f in CMP:
            p = os.path.join(g, f)
            if os.path.exists(p):
                z.writestr(f"{NAME}/comparisons/{name}/{f}", clean(open(p, encoding="utf8").read()))
                n += 1
    z.writestr(f"{NAME}/README.txt", f"""Evaluated runs and comparisons of the benchmark of published plate models, plateqc {released}

Made with plate_model_QC (https://github.com/EarthByte/plate_model_QC), run tag {tag}: every model evaluated at 1 Myr
steps over its time range (bash notes/paper/run_benchmark.sh {tag}), and the comparison groups of
notes/reports/compare_groups.sh.{same}

runs/<model>/           one folder per evaluated model ({len(models)}): {', '.join(models)}
                        (<model>_continents: a full-plate model evaluated without its plate boundaries)
  criteria.csv          score of every criterion over the whole run
  quality.csv           quality factor and criterion scores through time
  metrics.csv           every metric the scores rest on, by time
  episodes.csv, diagnostic_episodes.csv, recommendations.csv
                        the largest shortcomings by time, plate and region, and what would mend them
  slab_pull.csv, against_slab_pull.csv, paleomag_*.csv
                        plate driving forces and paleomagnetic diagnostics
  report.md             the report of the run (its figures are made by the software)
  run_config.yaml, run_manifest.json
                        the configuration and record of the run (software versions, model files)
comparisons/<group>/    {len(names)} groups: compare_criteria.csv, compare_quality.csv, report.md

Not included: the tables of single observations (data_*.csv.gz of a run). They repeat entries of the published
data compilations cited in the paper, which keep their own licences; running the software on those compilations
writes them again.
""")
os.replace(tmp, out)
print(f"written {out}: {n} files of {len(models)} runs and {len(names)} comparison groups, {os.path.getsize(out) / 1e6:.1f} MB")
