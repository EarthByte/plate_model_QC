# Architecture

How `plateqc` is put together: the flow of a run, what each module does, the
tables that pass between them, and how to add a model, a dataset or a
criterion. `METHODS.md` says what is computed and why; this file says where.

## Flow of a run

`python -m plateqc run <model.yaml>` goes through these steps.

1. **Configuration** (`config.py`). `config/default.yaml` is merged with the
   model file and with the command-line overrides into one nested dictionary.
2. **Model** (`model.py`). `PlateModel` loads the rotation files, the plate
   boundaries if the model has any, the static and continental polygons, and
   the paleomagnetic frame.
3. **Datasets** (`datasets.py`). Every dataset needed by a criterion that
   applies to the model is read into a table with one row per datum and given
   plate IDs from the model's own static polygons.
4. **Time loop** (`engine.py`, `snapshot.py`). For every evaluated time a
   `Snap` resolves the model once and exposes two tables, the boundary points
   and the grid. The model-only criteria (`criteria_kinematic.py`) and the
   distance measurements of the data criteria (`criteria_data.distance_step`)
   are computed from them, and so is the tomography beneath the trenches
   (`mantle.slab_step`). Times are independent and are distributed over
   worker processes with `--nproc`.
5. **Scoring after the loop** (`criteria_data.py`, `paleomag.py`). The data
   criteria are scored once all times are known, so that each datum can be
   judged at its best-fitting time: paleolatitude, lithologies, hot-spot
   tracks and the distance criteria. The diagnostics of the paleomagnetic
   frame and of the tomography test (`mantle.summarise`) follow.
6. **Quality factor** (`scoring.py`). Ranks become weights, scores become
   moving-window means, the quality factor and the quality lost per criterion
   follow, every issue receives its share of the lost quality, and issues are
   merged into episodes.
7. **Output** (`report.py`, `figures.py`). Tables, figures, the report in
   Markdown and HTML, the GPlates overlay and the manifest are written into a
   staging folder that is moved into place when complete.

`python -m plateqc report <folder>` repeats step 7 from the stored tables,
`python -m plateqc compare <folder> <folder> ...` sets finished runs side by
side (`compare.py`), and
`python -m plateqc check <model.yaml>` runs steps 1 and 2 and lists what is
missing: datasets, the hot-spot table and the tomography slices
(`datasets.auxiliary_inputs`).

## Modules

| Module | Responsibility |
|---|---|
| `cli.py` | command line: `check`, `run`, `report`, `compare`, `video` |
| `config.py` | merging of configurations, path resolution, list of times |
| `model.py` | `PlateModel`: files, rotations, paleomagnetic frame, partitioning of data, reconstruction of points, continental polygons, overlap depth; state of the plate-model server |
| `snapshot.py` | `Snap`: boundary points and grid of one reconstruction time |
| `geo.py` | spherical geometry, the scoring ramp, equal-area cells, region labels |
| `criteria_kinematic.py` | criteria that need the model only; the plate-mosaic diagnostic; every subducting plate against the pull of its slabs, and the list of plates that move against them |
| `criteria_data.py` | criteria that use observations, hot-spot tracks among them; subduction-support and collision diagnostics |
| `paleomag.py` | global mean pole, plate residuals, hemisphere tracks |
| `mantle.py` | subduction zones against tomography: loading of the depth slices, sampling beneath the trenches per time, comparison with the turned copies |
| `datasets.py` | loaders of the observational datasets; list of the other inputs a run needs |
| `scoring.py` | applicability, weights, quality factor, issue weighting, episodes |
| `engine.py` | time loop and assembly of the results |
| `figures.py` | all figures and the lettering check |
| `report.py` | tables, report, overlay, manifest, re-rendering of a stored run |
| `recommend.py` | recommendations for the model from the episodes and the diagnostics of a run |
| `video.py` | videos of a finished run with PyGMT: frame data from the model, drawing of a frame, streaming into ffmpeg; signed latitude offsets and signed turns per plate |
| `compare.py` | several finished runs on their common criteria and times: common weights, recomputed quality factor, comparison report |

## Tables that pass between the modules

**Configuration.** A nested dictionary with the keys of `config/default.yaml`:
`time`, `window_myr`, `sampling`, `scoring`, `criteria`, `diagnostics`,
`datasets`, `figures`, `output`, and `model` from the model file. Keys that
start with an underscore are bookkeeping and are not written to the run.

**Snapshot tables.** `Snap.boundaries` and `Snap.grid`; their columns are
listed in the docstring of `Snap`. All velocities are in cm/yr, all vectors
are unit vectors, and the boundary normal points to the left plate.

**Dataset tables.** One row per datum with `ds` (dataset name), `id`, `label`,
`lon`, `lat` (present day), `age`, `age_min`, `age_max` (Ma), `pid` (plate ID
in the model under test), `cls` (class within the dataset), `region`
(present-day region, a label only) and `x`, `y`, `z`. Pole datasets add
`pole_lon`, `pole_lat`, `a95`, `q` and `rocktype`; polygon datasets add
`area_km2` and `ring` (the outline as unit vectors), with `lon`, `lat` a point
inside the polygon; line datasets are stored as points along the lines with
`line` (number of the feature) and `conj` (conjugate plate ID). `criteria_data.prepare` adds `t_near` (the evaluated time
nearest to the age), `in_range` and `tol`.

**Result of a criterion at one time.** Every model-only criterion is a
function `f(snap, params)` that returns `(row, issues)`. `row` is a dictionary
with `score` (0 to 1, or NaN where the criterion cannot be evaluated), `n`
(what the score rests on) and further metrics. `issues` is a list of records
whose `loss` values add up to `1 - score`.

**Issue record.** `time`, `criterion`, `loss`, `lon`, `lat` (position in the
frame of the model at that time), `plate_a_id`, `plate_b_id`, `plate_a`,
`plate_b`, `feature`, `region`, `value` with `unit` (the measured magnitude),
`extent` with `extent_unit` (how much boundary, area or data is affected) and
`detail` (one sentence for the report). `scoring.weight_issues` adds `qloss`.

**Series.** One row per criterion and time with `score` and `n`; the input of
`scoring.windowed_quality`.

## Criteria at a glance

| Criterion | Computed | Needs plate boundaries | Frame |
|---|---|---|---|
| `topology` | per time, `criteria_kinematic` | yes | any |
| `continental_overlap` | per time, `criteria_kinematic` | no | any |
| `crust_on_plate` | per time, `criteria_kinematic` (`Snap.crust_against_plate`) | yes | any (relative motion) |
| `boundary_kinematics` | per time, `criteria_kinematic` | yes | any |
| `kinematic_continuity` | per time, `criteria_kinematic` | no | any (common rotation removed) |
| `paleolatitude` | after the loop, `criteria_data.score_paleolatitude` | no | paleomagnetic |
| `plate_speed` | per time, `criteria_kinematic` | no | anchor frame of the model |
| `boundary_rates` | per time, `criteria_kinematic` | yes | any |
| `arc_magmatism`, `arc_zircon`, `metamorphism`, `ophiolites` | distances per time, scored after the loop (`criteria_data`) | yes | any |
| `climate_lithology` | after the loop, `criteria_data.score_lithologies` | no | paleomagnetic |
| `driving_forces` | per time, `criteria_kinematic` | yes | scored in a mantle frame only; relative to the level of the last 20 Myr |
| `net_rotation`, `trench_migration` | per time, `criteria_kinematic` | yes | scored in a mantle frame only (`scoring.restrict_to_frames` confines them to the times of that frame) |
| `hotspot_tracks` | after the loop, `criteria_data.score_hotspots` | no | scored in a mantle frame only, likewise |
| `seafloor_spreading` | after the loop, `criteria_data.score_isochrons` | no | any (relative motion of two plates) |

## Reference frames

Three settings of a model file decide how frames are handled.

- `anchor_plate_id` is the frame in which the model is reconstructed. Plate
  speeds, net rotation, trench migration and all maps use it.
- `frame` states what that frame is: `mantle` or `paleomag`. Net rotation,
  trench migration and hot-spot tracks carry `frames: [mantle]` in the
  configuration and are scored only for a model that declares a mantle frame;
  for any other model they are computed and reported with weight zero. The
  tomography diagnostic is computed for every model with plate boundaries.
  So is the list of plates that move against their slabs: it rests on the
  angle without net rotation, which no frame enters, and adds the angle in
  the frame of the model only at times at which that is a mantle frame.
- The paleomagnetic frame gives latitudes relative to the spin axis, which
  paleolatitude, its diagnostics and the lithology belts need. It is either an
  anchor plate of the model's own rotation file (`paleomag_anchor_plate_id`)
  or the rotation file of a companion model with the same relative plate
  motions (`paleomag_rotation`), read either plate by plate or, with
  `via_plate_id`, for one plate only, the others following through the
  model's own relative motions. `PlateModel.pm_rotation` is the single place
  where this choice is resolved.

A mantle-frame model is therefore scored on the same criteria as a
paleomagnetic-frame model plus net rotation, trench migration and hot-spot
tracks. All criteria that describe relative plate motion or the fit to
observations of the lithosphere give the same result in both frames.

## Models without plate boundaries

`PlateModel.has_topology` is False when no topological feature is loaded, or
when the model file says `topologies: false`. `Snap` then builds its grid from
the reconstructed continental polygons and returns an empty boundary table.
`scoring.applicable` leaves out every criterion and diagnostic marked
`needs: topology` in the configuration; `engine.run` records them in the
manifest (`info.not_applicable`) and the report names them.

## Adding things

**A model.** Copy `config/models/_template_local_files.yaml`, or one of the
plate-model-manager files, and set the name, the frame and the time range.
Nothing else is needed.

**A hot spot or a volcanic chain.** Add a row to
`config/hotspot_provinces.csv`: hot spot, position, class, the keyword that
identifies the polygons, and optionally the oldest age to be used.

**A dataset.** Declare it under `datasets:` in `config/default.yaml` with a
`kind`. Point data in GPML use `gpml_points`, polygons with an age or an age
span `gpml_polygons`, lines such as isochrons `gpml_lines`, any CSV table with
position and age `csv_points`. A new file format needs a loader in `datasets.py` that
returns the columns `id`, `label`, `lon`, `lat`, `age`, `age_min`, `age_max`
(and `cls` if the dataset has classes), registered in `_LOADERS`.

**A model-only criterion.** Write `f(snap, params) -> (row, issues)` in
`criteria_kinematic.py`, with the losses of the issues adding up to
`1 - score`, register it in `KINEMATIC`, and add a block under `criteria:` in
`config/default.yaml` with `enabled`, `rank`, the thresholds and, if it needs
plate boundaries, `needs: topology`. Add its label and colour in `figures.py`
and its one-sentence description in `report.py`. The quality factor, the
report tables and the figures pick it up from there.

**A distance criterion.** If the test is "data of this kind lie near that
kind of boundary", add the name to `DISTANCE_CRITERIA` in `criteria_data.py`
and a configuration block with `datasets`, `age_tolerance_myr`, `cell_deg`,
`target` (`subduction`, `convergent` or `any`), `ok_km`, `bad_km` and
`reference_score`. No further code is needed.

**Another data criterion.** Write a function that returns
`(series, issues, table)` like `score_lithologies`, and call it in
`engine.run` next to the others.

**A diagnostic.** Compute it in `engine.run` (after the loop) or in
`engine._process_time` (per time, as a metrics row), store it in the results,
write it in `report.write_tables` and describe it in `report.build_blocks`. A
diagnostic never enters `scoring.windowed_quality`.

**A figure.** Write `f(res, cfg, outdir, log) -> (path, problems)` in
`figures.py`, end it with `_save`, and add it to `make_all`. `_save` runs the
lettering check; a figure is finished when the check reports nothing.

## Conventions

- Times are in Ma and increase into the past; stage velocities at time t are
  taken over [t + 1 Myr, t].
- Convergence is positive, divergence negative. Trench advance is positive
  towards the overriding plate.
- Subduction polarity `Left` means that the overriding plate lies to the left
  of the boundary, the side the normal points to.
- Scores are fractions between 0 and 1 of boundary length, area or
  independent data that pass a test, with a linear ramp (`geo.ramp`) between a
  tolerated and a failing value.
- Plate IDs of data always come from the static polygons of the model under
  test (`PlateModel.partition`).
- Nothing is deleted: a run with an existing tag moves the earlier results to
  `results/to_delete/`.

## Tests

`python tests/test_core.py` runs the checks of the scoring machinery in a few
seconds without a plate model. A change to a criterion is complete when these
pass, a pilot run reports no lettering problems, and the losses of the issues
add up to `1 - score` for the criterion that was touched.
