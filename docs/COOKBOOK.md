# Cookbook

How to assess a plate model with `plateqc`, from the first check to a result
that can be quoted. Follow the steps in order. All commands are run from the
`plate_model_QC` folder.

## 1. Get the pieces in place

You need a Python environment with `pygplates`, `gplately`, `numpy`, `pandas`,
`scipy`, `matplotlib` and `pyyaml`, and the GPlately-pyGMT tutorial suite next
to this folder (`../GPlately-pyGMT-tutorials`): it holds the observational
datasets and the cache of published plate models. Confirm that the workflow
itself is sound before you look at any model:

```
python tests/test_core.py
```

Every test must be listed as `ok`.

## 2. Describe the model

A model is described by one small file in `config/models/`.

- A published model that the plate model manager knows: copy `Cao2024.yaml`
  and change `name` and `pmm_name`.
- Your own model, or one under construction: copy
  `_template_local_files.yaml` and enter the paths of the rotation files, the
  plate-boundary files, the static polygons and the continental polygons.

Four entries decide what the assessment means. Get them right before running
anything.

| Entry | What to enter | What it decides |
|---|---|---|
| `anchor_plate_id` | the plate ID the model is reconstructed relative to | the frame of all maps, plate speeds, net rotation and trench motion |
| `frame` | `mantle` if that frame is meant to be fixed to the mantle, `paleomag` if it is fixed to the spin axis | whether net rotation, trench migration, driving forces and hot-spot tracks are scored |
| `frame_intervals` (optional) | the frame by age, for a model that changes it: `- {frame: mantle, min: 0, max: 95}` for a model tied to hot spots for the last 95 Myr and to paleomagnetic poles before | the times at which those four criteria are scored |
| `paleomag_anchor_plate_id` or `paleomag_rotation` | where latitudes relative to the spin axis come from: an anchor plate of the same rotation file, or the rotation file of the companion model with the same relative motions (with `via_plate_id`, only that plate is read from the companion and the others follow through the model's own relative motions) | paleolatitude and climate lithologies; without it they are skipped |
| `max_age` and `time` | the oldest time with rotations, and the range to assess | no rotation is extrapolated beyond the model |

Declare the frame the model was built in, not the one you would like it to
pass. A paleomagnetic frame declared as `mantle` is charged for net rotation
it was never meant to avoid, and a mantle frame declared as `paleomag` escapes
the four tests that are specific to it. If the model changes its frame with
age, say so with `frame_intervals`; the absolute rotations of the reference
plate and their sources in the rotation file show where the change lies.

For a model without plate boundaries, leave out `topology_files`. To put a
topological model on the same footing as a rotation-only one, set
`topologies: false`.

## 3. Check before you run

```
python -m plateqc check config/models/MyModel.yaml
```

The last line must read `READY`. Anything marked `MISSING` is a file the run
would stop on. The lines about the plate-model server only matter if the
model has to be downloaded; a model already in the cache loads without it.

## 4. Run a pilot

Never start with the full run. A pilot at coarse steps takes a minute or two
and shows whether the set-up is right:

```
python -m plateqc run config/models/MyModel.yaml --step 5 --nproc 4 --tag pilot
```

Read the log on the screen (it is also kept as `run.log`) before the report:

- `frame:` is what you declared.
- Each `dataset` line gives the number of data and how many fall `outside the
  static polygons`. A large number there means the static polygons do not
  cover the continents, and the data criteria rest on fewer data than you
  think.
- `not evaluated:` lists the criteria that were left out because the model
  has no plate boundaries. Check that this is what you expect.
- A `WARNING ... failed` line names a reconstruction time that could not be
  resolved. That is a defect of the model at that time; open it in GPlates.

## 5. Read the report in this order

Open `results/MyModel/pilot/report.html`.

0. **The recommendations.** The report opens with a list of what to change in
   the model, most costly first: plate or boundary, time, what is wrong and in
   which direction to correct it. Start there, and use the rest of the report
   to check each point before acting on it. The same list is in
   `recommendations.csv`.
1. **The criteria table.** It says which criteria were scored, with what
   weight, and which were computed but not scored and why. Everything that
   follows depends on this list.
2. **Quality through time.** `Q` is the weighted mean of the criterion scores
   in a moving window of 10 Myr. Read it together with `Weight in use`: where
   that curve is low, few observations exist and Q rests on the internal
   consistency of the model alone. A high Q in such a window says that the
   model is self-consistent, not that it is confirmed.
3. **The weakest times and the largest shortcomings.** Each row names a time
   range, the plates or region, the criterion, and the share of all lost
   quality. This list is the product of the assessment: it tells you where to
   look.
4. **Shortcomings by plate and by region**, to see whether the problems
   cluster.
5. **Criteria in detail**, for the criterion you are working on. Each has a
   summary figure: its score through time, and below it the plates on which
   it loses most, against time. For paleolatitude and climate lithologies the
   lower panel is signed: red where the model has a plate too far north, blue
   where it has it too far south.
6. **Diagnostics.** They are not part of Q. Use them as pointers: a missing
   rock record is weak evidence, and the frame tests there give one number
   for the whole model. The table of plates that move against their slabs
   is the most specific of them: each row names a plate, an interval and a
   length of trench, and `slab_pull.csv` holds the angle of every subducting
   plate at every time. Load the model in GPlates at the middle of the
   interval and look at the trenches at which that plate goes down.

## 6. Look at the shortcomings in GPlates

Load the model in GPlates and add `issues_overlay.gpmlz` from the results
folder. Each issue appears as a point at its own time only, with the
criterion, the plates and the magnitude as attributes. Step to the times of
the largest shortcomings and judge each one: an error of the model, a
questionable datum, or a place where the criterion does not apply. Record
which it was. The workflow finds candidates; the decision is geological.

## 6b. Watch the model fail, criterion by criterion

```
python -m plateqc video results/MyModel/pilot --nproc 4
```

writes one video per criterion into `results/MyModel/pilot/videos/`. Each
frame is a global map at one time: plates coloured by the score the criterion
loses on them, continental crust, plate boundaries, velocity arrows and the
issues. The paleolatitude and climate videos colour a plate by how far it is
too far north (red) or south (blue), the declination video by how far it is
turned anticlockwise (red) or clockwise (blue) of where its paleomagnetic
sites put it; a plate judged on its declinations stays on screen for 10 Myr
either side of the time step. `--criteria paleolatitude,arc_magmatism`
restricts the run, `--step 10` thins the frames. PyGMT and ffmpeg must be
installed. Two criteria over 361 times take about eight minutes on four
processes; all videos have the same frame size, so they can be shown side by
side.

## 7. Run at full resolution

When the pilot is clean, run the model at the steps of its rotation file,
normally 1 Myr:

```
python -m plateqc run config/models/MyModel.yaml --nproc 8
```

One reconstruction time takes about two seconds per core. Some defects exist
only at this resolution: a velocity jump between two stage poles, or a
boundary that breaks for a single time step, is invisible at 5 Myr steps.

## 8. Improve the model and run again

Change the model, not the settings, and give every run its own tag:

```
python -m plateqc run config/models/MyModel.yaml --nproc 8 --tag after_fix_1
```

Then set the two runs side by side:

```
python -m plateqc compare results/MyModel/before results/MyModel/after_fix_1
```

The comparison is written to `results/compare/` with a report of its own:
the quality factor of both runs on the criteria and times they share, and
the score of each criterion. An improvement
shows as an episode that has disappeared or shrunk; check also that no new
one has appeared elsewhere, because moving a plate to satisfy one datum often
breaks a boundary next to it. A run with a tag that already exists moves the
earlier results to `results/to_delete/`; nothing is deleted.

## 9. Rules for reading the numbers

- **Q measures one model against the criteria. It is not a ranking of
  models.** Two values of Q are comparable only if the same criteria were
  scored over the same time range with the same settings. `python -m plateqc
  compare` does exactly that for finished runs: it keeps what the runs share
  and recomputes Q on that basis. Use its numbers, not the Q values of the
  single reports, whenever two models are set against each other.
- **A criterion tests a model only against data the model was not built
  from.** A model fitted to the paleomagnetic poles of the database will pass
  the paleolatitude criterion, and a mantle frame optimised against hot-spot
  trails will pass the hot-spot criterion. The score is then a check that the
  fit was carried through, and should be reported as such.
- **Scores of the rock-record criteria are relative to a reference level.**
  Arc rocks, zircons and lithologies never sample one setting only, so the
  score is expressed against what a well-constrained recent reconstruction
  achieves. A score below 1 means worse than that level.
- **The frame criteria reach only as far back as their record.** Hot-spot
  tracks end at 135 Ma and the tomography test at 250 Ma. Before that a
  mantle frame is judged by net rotation and trench migration.
- **To compare a full-plate model with a model of continental motion**, run
  the full-plate model a second time with `--continents-only`. It is then
  scored on the criteria that need no plate boundaries, its results go to
  `results/<model>_continents/`, and `compare` puts the two on one basis.
- **To recognise a model across several comparisons**, give it a line colour
  in its model file (`model: colour: "#0072B2"`); a run without one takes the
  next free colour of the default series.
- **Seafloor spreading is tested with the plate IDs of the isochron file.**
  Leave the criterion on only if the oceanic plates of your model carry the
  IDs of the EarthByte global models; otherwise set
  `criteria: {seafloor_spreading: {enabled: false}}` in the model file.
- **Hot spots move.** The hot-spot criterion allows for 0.5 cm/yr of plume
  motion and leaves out the chains known to record plume motion or a
  fracture zone. A chain that is flagged lies beyond that allowance; whether
  the frame or the plume is responsible is for you to decide.
- **Ophiolites and detrital zircons test subduction zones only.** Both use
  the part of their record that formed next to a trench: subduction-related
  ophiolites, and sediments rich in zircons of their own age. A flagged entry
  means that the model has no subduction zone within reach at that time.
- **Sparse criteria speak quietly.** With one or two data in a window a
  criterion has almost no weight. Do not read a single ophiolite or a single
  metamorphic rock as a verdict on the model.

## 10. Changing thresholds, weights and data

Every rank and threshold is in `config/default.yaml`, and
`docs/METHODS.md` and `docs/VALIDATION.md` give the reason for each value. If
your question needs different settings, put them in the model file, which
overrides the defaults, and leave `default.yaml` alone, so that the change
travels with the run. Do not loosen a threshold to make a model pass: a
threshold is changed when the measurement behind it changes.

The weights of the criteria are yours to choose. The default ranks put
internal consistency first, the position of the plates (paleolatitude, crust
moving with its plate, smooth motion) second, physical plausibility and the
records that tie boundaries to rocks third, frame-dependent and indirect tests
fourth and the proxies of tectonic setting last (`docs/METHODS.md`, Quality
factor). A study that cares about one aspect more than another sets its own:

```
python -m plateqc run config/models/MyModel.yaml --rank paleolatitude=1 --weight ophiolites=0
python -m plateqc reweight results/MyModel/<tag> --rank arc_magmatism=1
python -m plateqc compare results/A/<tag> results/B/<tag> --weight topology=0.05
```

`--rank` moves a criterion within the rank-order-centroid weights; `--weight`
replaces the weight that follows from its rank (weights are relative and are
normalised to sum to 1; 0 leaves the criterion out of Q); both can be
repeated. `reweight` and `compare` change no score, only how the scores are
combined, so another weighting of a finished run takes seconds. Quote the
weighting with any quality factor you report under it, and check whether your
conclusion holds under the default weights too.

To add your own observations, declare the file under `datasets:` (a GPML
point file, a GPML polygon file with ages, or any CSV table with longitude,
latitude and age) and name it in the `datasets` list of the criterion it
belongs to. `docs/ARCHITECTURE.md` explains how to add a criterion.

## 11. Quoting a result

State the version of `plateqc`, the model and its files, the time range and
step, and any setting that departs from the defaults. All of this is written
into `run_manifest.json` and `run_config.yaml` in the results folder; keep
that folder with the result. Quote Q together with the number of criteria
scored, and name the largest shortcomings: a quality factor without its list
of shortcomings says little.

## If something goes wrong

| What you see | What to do |
|---|---|
| `NOT READY: fix the entries marked MISSING` | a dataset, a model file, the hot-spot table or the tomography folder is not where the configuration says; correct the path in the YAML file |
| `Plate-model server not reachable` | the model is loaded from the local cache; this only matters for a model that has never been downloaded on this machine |
| `WARNING <time> Ma failed` | the model cannot be resolved at that time; the error text is in `failed_times.csv`, and the time is missing from the scores |
| paleolatitude and climate lithologies `not evaluated` | the model file gives no paleomagnetic frame (step 2) |
| a criterion without a curve in part of the time range | no observations of that kind exist there; Q is computed from the others |
| `video` stops with "PyGMT cannot be used" or "ffmpeg is not installed" | install them in the environment (`conda install -c conda-forge pygmt ffmpeg`) |
| `FIGURE CHECK` lines in the log | lettering of a figure overlaps or is clipped; the figure is still written, and `python -m plateqc report results/MyModel/<tag>` redraws it |
