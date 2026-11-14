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
| 2 | Kinematic continuity | plate velocities change little between successive stages, the change of the reference frame apart | model only |
| 2 | Paleolatitude | site paleolatitudes from the Global Paleomagnetic Database against the model | GPMDB |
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
continuity, paleolatitude, plate speed, climate lithologies and, in a mantle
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
zircon databases of Puetz et al. (2024) under `data/` (not tracked; the zircon
workbooks DB8 to DB10 are condensed once with
`python tools/build_detrital_zircon_samples.py data/detrital_zircon data/detrital_zircon/puetz2024_samples.csv`). All paths can be changed in the YAML files.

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
have in common and writes `results/compare/<runs>/`. `video` writes one video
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
`Muller2025` (its counterpart in a mantle frame, with revised plate boundaries), `Muller2022` (mantle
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

## platepatch (in development)

The folder `platepatch/` holds a second package, the first part of a workflow
that builds revised plate models and judges them with plateqc. It takes a group
of plates from a donor model and lays it into a base model of the same lineage:
`rotations` works out which plates have to travel together and verifies that no
other plate moves; `insert` and `patch` cut the new plates into the plate
boundaries of the base over a span of ages, keeping every untouched section of
the base as it is written and reporting each decision; `kinematics` names the
new boundaries, type and subduction polarity, after the motion of the plates.
It also takes a boundary out: `merge` lets one plate take in another over a
span of ages, and `rotations.ride` makes a plate move with another from a
given age back while every plate that hangs from it keeps its own motion.
`reverse` turns a subduction zone round where the geological record has the
other plate going down: the line changes polarity and carrier and lies at the
other margin of the ocean until the ocean has closed, and a neighbouring
boundary that then stops short of it is drawn out to meet it.
`rotations.retime` runs a motion earlier: the path a plate takes between two
ages is taken between an older pair instead and the plate holds its place
afterwards, for a basin that the geological record closes earlier than the
model does.
`splice` joins two models in time: every plate keeps the rotations of the
young model up to the join, exactly as that model has them, and takes those of
the old model before it; a plate that holds crust on both sides stands in one
place at the join and keeps the older motion of the old model relative to the
plate it is fixed to. A terrane that only the old model divides off keeps
its own older path and rides on the young plate that holds it after the join.
`cut` gives the plate boundaries of each model the side of the join they live
on, and `realias` keeps those of the old model on the old model's own paths,
so that they tile the globe before the join exactly as they did.
The result is a rotation file and a topology file that plateqc evaluates like
any other model. `tests/test_platepatch.py` holds its tests (`python
tests/test_platepatch.py`). It needs `shapely` in addition to the packages
plateqc needs.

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
weight); an explicit `weight:` on a criterion overrides its rank. Setting
`enabled: false` removes a criterion. Datasets are declared once under
`datasets:` and referred to by name from the criteria.

## Figures

Figures carry no titles: panel letters, axis labels and data identifiers only,
with the description in the caption of the report. Before a figure is saved its
lettering is checked for overlap, clipping and size below
`figures.min_font_pt`; anything found is written to the log and the manifest.

## Licence

MIT; see `LICENSE`. The observational datasets and plate models that the
workflow reads are not part of this repository and keep their own licences.
