#!/bin/bash
# The benchmark of the paper from the top, from the plate_model_QC folder:
#   bash notes/paper/run_benchmark.sh [<run tag>] [<worker processes>]
# 1. every model at 1 Myr steps over its own time range, with all criteria that apply to it (results/<model>/<tag>);
# 2. the five full-plate models of the paper's continents comparison once more without their plate boundaries
#    (results/<model>_continents/<tag>);
# 3. the ten comparison groups (results/compare/, notes/reports/compare_groups.sh);
# 4. the assessment report, whose figures and tables the paper takes over (results/reports/plate_model_assessment_<tag>);
# 5. the map figures, the figure of block speeds and the Cryogenian figure (results/reports/paper_maps_<tag>).
# The paper itself is then assembled by notes/paper/build_paper.py from its text. A run that exists is skipped.
# Models read from the plate model manager of GPlately need its server or its local cache; Corcho2026, Tomopac2,
# Li2023 and Wu2024 need their published files in data/plate_models/ (see each configuration).
T="${1:-full_v0.10.0}"
N="${2:-8}"
FULL="Cao2024 Muller2025 Zahirovic2022 Corcho2026 Tomopac2 Li2023 Domeier2014"
CONT="ScoteseWright2018 Scotese2016 TorsvikCocks2017 Wu2024"
BARE="Cao2024 Muller2025 Zahirovic2022 Li2023 Domeier2014"
for m in $FULL $CONT; do
  [ -f "results/$m/$T/quality.csv" ] && { echo "$m exists"; continue; }
  python -m plateqc run "config/models/$m.yaml" --nproc "$N" --tag "$T" || echo "$m FAILED"
done
for m in $BARE; do
  [ -f "results/${m}_continents/$T/quality.csv" ] && { echo "${m}_continents exists"; continue; }
  python -m plateqc run "config/models/$m.yaml" --continents-only --nproc "$N" --tag "$T" || echo "${m}_continents FAILED"
done
for g in 1 2 3 4 5 6 7 8 9 10; do bash notes/reports/compare_groups.sh "$g" "$T"; done
python notes/reports/build_assessment_report.py results "$T" "$T" "results/reports/plate_model_assessment_$T"
python notes/paper/map_figures.py "$T"
python notes/paper/block_speeds.py "$T"
python notes/paper/cryogenian.py "$T"
python notes/paper/paleolatitude_spread.py
python notes/paper/paleolatitude_spread.py --ref=Zahirovic2022:mantle
python notes/paper/apwp_check.py
