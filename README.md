# plate_model_QC

Quality control of GPlates plate models, with or without plate boundaries.
`plateqc` scores a plate model against ranked, time-dependent criteria, combines the scores into a
quality factor in a moving time window, and writes a report that lists the
largest shortcomings of the model by time, plate and region.

## What it tests

| Rank | Criterion | Test | Basis |
|---|---|---|---|
| 1 | Topology | every point of the globe in exactly one plate; subduction polarity present; plates on both sides of every boundary | model only |
| 1 | Continental overlap | continental blocks of different plates do not overlap more deeply than stretched margins do | model only |
| 1 | Boundary kinematics | ridges and rifts diverge, trenches converge, transforms slip along strike | model only |
| 2 | Crust on its plate | continental crust moves with the rigid plate whose polygon it lies in | model only |
| 2 | Kinematic continuity | plate velocities change little between successive stages, the change of the reference frame apart | model only |
| 2 | Paleolatitude | site paleolatitudes from the Global Paleomagnetic Database against the model | GPMDB |
| 3 | Declination | orientation of a plate against the declinations of its paleomagnetic sites, for plates with three sites or more that agree | GPMDB |
| 3 | Plate speed | RMS plate speed against tectonic speed limits | model only |
| 3 | Boundary rates | spreading and convergence rates below plausible maxima | model only |
| 3 | Driving forces | each plate moves as the pull of its slabs requires (torque balance of slab pull and mantle drag); scored for models in a mantle reference frame | model only |
| 3 | Seafloor spreading | conjugate isochrons coincide when reconstructed to their age | seafloor isochrons |
| 3 | Arc magmatism | arc-type rocks on the overriding plate within reach of a trench | whole-rock geochemistry |
| 4 | Climate lithologies | evaporites and calcretes, glacial deposits, bauxites and laterites, carbonate platforms in the latitude belt of their climate | lithology atlas, carbonate platforms |
| 4 | Net rotation, trench migration | the lithosphere as a whole rotates little and trenches move slowly; scored for models in a mantle reference frame | model only |
| 4 | Hot-spot tracks | volcanic chains and flood basalts lie near their hot spot at the time they erupted, hot-spot motion allowed for; scored for models in a mantle reference frame | volcanic provinces |
| 5 | Igneous zircon | zircon crystallisation ages within reach of a trench | zircon U-Pb compilation |
| 5 | Metamorphism | low T/P rocks near trenches, intermediate T/P rocks near convergent boundaries | thermobaric gradients |
| 5 | Detrital zircon | sediments rich in zircons of their own age within reach of a trench at the time of deposition | detrital zircon databases |
| 5 | Ophiolites | subduction-related ophiolites near a convergent boundary at their age | ophiolite catalogue |

Further results are reported without entering the quality factor: subduction
zones along continental margins that lack arc magmatism of the right age;
modelled collisions (continental crust entering a trench, or
continent-continent convergence across another boundary type) with or without
a metamorphic record; the global mean pole of each time window, which
separates a paleolatitude misfit shared by all plates from the misfit of a
single plate; the hemisphere the model chooses for each plate, with every
change of hemisphere between successive data windows; continental plates that
stay above 15 cm/yr for more than 10 Myr; the plate mosaic as a whole
(plate count and sizes, boundary lengths, crust produced and consumed); the
share of the trench length whose subducting plate moves towards its trench,
as slab pull requires; the plates that move away from the trenches at which
they subduct for 10 Myr or more, whatever the reference frame; and
the fit of the trenches to the fast seismic anomalies in the lower mantle,
measured against the same model turned about the spin axis.

A model that consists of rotations and continental polygons only is scored on
the criteria that need no plate boundaries: continental overlap, kinematic
continuity, paleolatitude, declination, plate speed, climate lithologies and, in a mantle
frame, hot-spot tracks. `docs/METHODS.md` describes every criterion, threshold
and formula; `docs/VALIDATION.md` records how the workflow was benchmarked.

## Documentation

| File | Content |
|---|---|
| `docs/COOKBOOK.md` | step by step: how to set up a model, run it, read the report and quote the result |
| `docs/METHODS.md` | every criterion and diagnostic: what is tested, formulas, thresholds, references |
| `docs/VALIDATION.md` | how the workflow was benchmarked and what the thresholds rest on |
| `docs/DECISIONS.md` | design decisions and their reasons |
| `docs/ARCHITECTURE.md` | flow of a run, modules, tables, reference frames, how to add a model, dataset or criterion |
| `docs/OUTPUTS.md` | every output file and every column |
| `config/default.yaml` | all settings, each with a comment |

Every module, class and function carries a docstring; `Snap` in
`plateqc/snapshot.py` documents the two tables all criteria work from.

## Layout

```
plate_model_QC/
├── plateqc/            the Python package
├── config/
│   ├── default.yaml    all criteria, ranks, thresholds and datasets
│   ├── hotspot_provinces.csv   which volcanic province belongs to which hot spot
│   ├── ophiolites.csv  ophiolite catalogue
│   └── models/         one small file per plate model
├── docs/               COOKBOOK, METHODS, VALIDATION, DECISIONS, ARCHITECTURE, OUTPUTS
├── tools/              scripts that prepare datasets
├── notes/paper/        the benchmark of the paper from the top, and its figures
├── notes/reports/      the comparison groups and the assessment report of the benchmark
├── tests/              fast checks of the scoring machinery
├── data/               observational datasets that are not part of the tutorial suite
├── Papers/             background literature
└── results/<model>/<run>/   output of each run
```

The workflow expects the GPlately-pyGMT tutorial suite next to this folder
(`../GPlately-pyGMT-tutorials`). It reads the Global Paleomagnetic Database
snapshot, the zircon compilation, the lithology atlas, the carbonate platforms,
the isochrons, the volcanic provinces and the tomography slices
from the suite's `data/` folder and shares
its plate-model cache (`gplately_data/`), so models already downloaded for the
notebooks are not downloaded again. Two datasets live in this folder: the
arc geochemistry and metamorphic data of Cao et al. (2024) and the detrital
zircon data under `data/` (not tracked): OneDZ (Li et al., 2026; the zip of CSV files
from Zenodo, 10.5281/zenodo.19690702, in `data/OneDZ/`) and the databases of
Puetz et al. (2024; workbooks DB8 to DB10 in `data/detrital_zircon/`). They are
condensed once into one table of samples:
`python tools/build_detrital_zircon_samples.py data/detrital_zircon data/detrital_zircon/puetz2024_samples.csv`, then
`python tools/build_detrital_zircon_samples_onedz.py data/OneDZ/Li_OneDZ_ESSD2026_onedz_datasets_csv.zip data/detrital_zircon/detrital_zircon_samples.csv add=data/detrital_zircon/puetz2024_samples.csv`.
All paths can be changed in the YAML files.

## Requirements

`pygplates`, `gplately` (with `plate_model_manager`), `numpy`, `pandas`,
`scipy`, `matplotlib`, `pyyaml` and `xarray` (for the tomography slices); for
the videos also `pygmt` and `ffmpeg`. The `gplately-pygmt` environment of the
tutorial suite has all of them.

## Use

Run from the `plate_model_QC` folder. `docs/COOKBOOK.md` is the recipe to
follow for a new model; in short:

```
python -m plateqc check config/models/Cao2024.yaml
python -m plateqc run   config/models/Cao2024.yaml --tmin 0 --tmax 100 --step 5 --tag pilot
python -m plateqc run   config/models/Cao2024.yaml --nproc 8
python -m plateqc compare results/Muller2025/0-1800Ma_step1 results/Cao2024/0-1800Ma_step1
python -m plateqc reweight results/Cao2024/0-1800Ma_step1 --rank paleolatitude=1 --weight ophiolites=0
python -m plateqc video results/Cao2024/0-1800Ma_step1 --step 5 --nproc 8
```

`check` verifies that the model, every dataset and every Python module is in
place and reports what is missing; for a model from the plate model manager it
also states whether the model server can be used and, if not, why (a cached
model loads without it). `run` evaluates the model and writes
`results/<model>/<tag>/`; `--out` sends the results to another folder. Without
`--tmin/--tmax/--step` the time range of the model file is used.
`--continents-only` evaluates a full-plate model without its plate boundaries,
for comparison with models of continental motion. `compare`
sets two or more finished runs side by side on the criteria and times they
have in common and writes `results/compare/<runs>/`. `reweight` recomputes the quality factor of a finished run under another weighting of its criteria, from the scores the run has stored, and writes `<run folder>_reweighted/`. `video` writes one video
per criterion for a finished run (global maps through time; needs PyGMT and
ffmpeg). Every report opens with recommendations for improving the model. One reconstruction time takes about two seconds per core.

A model that is not in the plate model manager, such as one under
construction, is described by its files: copy
`config/models/_template_local_files.yaml` and fill in the paths. Leave out
the topology files for a rotation-only model, or set `topologies: false` to
evaluate a topological model without its plate boundaries. A model in a mantle
frame gets its paleomagnetic frame from `paleomag_anchor_plate_id` or from the
rotation file of its companion model (`paleomag_rotation`).

Model files provided: `Cao2024` (plate boundaries, paleomagnetic frame),
`Muller2025` (its counterpart in a mantle frame, with revised plate boundaries), `Zahirovic2022` (plate
boundaries and deforming networks, mantle frame, 0-410 Ma: the model GPlates ships with, from the
plate model manager), `Li2023` and
`Li2023_Ib` (plate boundaries, 2000-540 Ma: the two scenarios of Li, Liu & Ernst 2023, read from the
files published with the paper under `data/plate_models/Li2023/`), `Muller2022` (mantle
frame, 0-1000 Ma), `Merdith2021` (0-1000 Ma) and `Domeier2014` (410-250 Ma);
`ScoteseWright2018`, `Scotese2016`, `TorsvikCocks2017`, `Li2008` and `Wu2024`
(rotation only; `Wu2024` is read from the files published with the paper,
kept under `data/plate_models/Wu2024/`); `Tomopac2` (plate boundaries, mantle frame, 0-250 Ma:
Muller2022 with the subduction history of the Pacific realm revised from mantle tomography by
Chen et al. 2025, read from the published files under `data/plate_models/Tomopac2/`) and
`Corcho2026` (plate boundaries, mantle frame, 0-410 Ma: the western margin of North America
rebuilt by Rodriguez Corcho & Zahirovic 2026 inside a global model, read from the files of
Zenodo record 10.5281/zenodo.21809464 under `data/plate_models/Corcho2026/`). The two PALEOMAP models have a hybrid frame, tied to hot
spots for 0-95 Ma and paleomagnetic before, declared with `frame_intervals`.

## Output of a run

| File | Content |
|---|---|
| `report.html`, `report.md` | the QC report (the HTML file is self-contained) |
| `quality.csv` | quality factor Q, its internal and observational parts, and the windowed score, evidence factor and quality loss of every criterion at every time |
| `metrics.csv` | every score and diagnostic at every time (long format) |
| `criteria.csv` | rank, weight and status of each criterion in this run |
| `issues.csv.gz` | every detected issue: time, criterion, paleo-position, plates, region, magnitude and the quality it costs |
| `episodes.csv` | issues merged through time and ranked by integrated quality loss |
| `diagnostic_events.csv.gz`, `diagnostic_episodes.csv` | unsupported subduction and modelled collisions |
| `data_<criterion>.csv.gz` | per-datum results of the data criteria (for example every pole with observed and modelled paleolatitude) |
| `paleomag_frame.csv`, `paleomag_plates.csv`, `paleomag_hemisphere.csv` | global mean pole of each window; each plate's paleolatitude residual with and without the common offset; signed latitude of each plate and its changes of hemisphere |
| `slab_pull.csv`, `against_slab_pull.csv` | every subducting plate at every time against the pull of its slabs, with and without net rotation; the plates that move against their slabs for 10 Myr or more |
| `slab_tomography.csv`, `slab_tomography_shifts.csv` | seismic anomaly beneath the trenches per depth, for the model and for the model turned about the spin axis |
| `issues_overlay.gpmlz` | the largest issues of every time as point features; load into GPlates on top of the model, each feature shows only at its own time |
| `figures/` | figures of the report as PNG and PDF |
| `run_config.yaml`, `run_manifest.json`, `run.log` | exact configuration, software versions, input files and log |

A run is written to a staging folder and moved into place when complete. If a
run with the same tag exists, the earlier one is moved to
`results/to_delete/`; the workflow never deletes anything.

## Changing ranks, thresholds and data

Everything is in `config/default.yaml`; a model file overrides any entry.
Ranks set the weights (rank-order-centroid weights, tied ranks share a
weight); an explicit `weight:` on a criterion overrides its rank. The weights
are a choice of the user: ranks and weights can be set in a model file, on the
command line of `run`, `check` and `compare` (`--rank criterion=rank`,
`--weight criterion=weight`, each repeatable; a weight of 0 leaves a criterion
out of the quality factor), and for a finished run with `reweight`, which
evaluates nothing again. Weights are relative: all weights in use are
normalised to sum to 1. Setting
`enabled: false` removes a criterion. Datasets are declared once under
`datasets:` and referred to by name from the criteria.

## Figures

Figures carry no titles: panel letters, axis labels and data identifiers only,
with the description in the caption of the report. Before a figure is saved its
lettering is checked for overlap, clipping and size below
`figures.min_font_pt`; anything found is written to the log and the manifest.

## The benchmark of the paper

The runs, comparisons, report and figures of the paper on the benchmark of published plate models are made from
the `plate_model_QC` folder by

```
bash notes/paper/run_benchmark.sh full_v0.10.0 8
```

(the runs of the paper carry the tag `full_v0.10.0`, the number version 1.0.0 had while they were made; its scoring
is unchanged), which evaluates every model at 1 Myr steps over its time range (and five full-plate models once more without their
plate boundaries), makes the ten comparison groups (`notes/reports/compare_groups.sh`), the assessment report
(`notes/reports/build_assessment_report.py`), the map figures (`notes/paper/map_figures.py`) and the figure of the
speeds of continental blocks (`notes/paper/block_speeds.py`). `notes/paper/build_paper.py` draws the remaining
figures, writes the tables of the Supporting Information and assembles the paper from its text, which is published
with the paper; `notes/reports/build_docx.js` (Node.js with the package `docx`) writes the Word files.

The evaluated runs and comparisons of the paper (scores, metrics, reports and run records; written by
`notes/paper/make_public_runs.py`) are archived at https://doi.org/10.5281/zenodo.25025697

## Citing

Cite the release you used; `CITATION.cff` gives the reference (on GitHub: "Cite this repository"), and every release is
archived on Zenodo with its own DOI. Version 1.0.0: https://doi.org/10.5281/zenodo.25024972

## Licence

MIT; see `LICENSE`. The observational datasets and plate models that the
workflow reads are not part of this repository and keep their own licences.
