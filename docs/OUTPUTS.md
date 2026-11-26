# Output of a run

Every run writes one folder, `results/<model>/<tag>/`. This file lists its
contents and the meaning of every column. Times are in Ma, distances in km,
velocities in cm/yr, angles and coordinates in degrees.

## Report and figures

| File | Content |
|---|---|
| `report.html` | the QC report, self-contained (figures embedded) |
| `report.md` | the same report in Markdown, with the figures linked |
| `figures/figures_check.csv` | one row per figure: width and height at final size (mm), resolution, smallest lettering (pt), lettering problems (overlaps, clipping, text below `figures.min_font_pt`) |
| `figures/quality_timeline` | quality factor, criterion scores, quality lost per criterion |
| `figures/criteria_scores` | score and data count of each criterion through time |
| `figures/paleolatitude` | modelled against observed paleolatitude; misfit by time and plate |
| `figures/paleomag_frame` | global mean pole through time |
| `figures/climate_lithology` | paleolatitude of the climate-sensitive lithologies |
| `figures/hotspot_tracks` | distance of volcanic provinces from their hot spot at the time of eruption |
| `figures/slab_tomography` | seismic anomaly beneath the trenches, for the model and for the model turned about the spin axis |
| `figures/kinematic_diagnostics` | speeds, net rotation, trench motion, boundary rates and lengths, coverage, velocity jumps |
| `figures/worst_times_maps` | reconstructions at the weakest times with the issues |
| `figures/criterion_<name>` | one per criterion: score through time, and the plates on which it loses most against time (signed latitude offset for paleolatitude and climate lithologies) |
| `recommendations.csv` | what to change in the model, most costly first: `priority`, `share_pct` (share of all quality lost; empty for points from diagnostics), `time`, `criterion`, `where`, `action` |
| `videos/<criterion>.mp4` | written by `python -m plateqc video`: global maps through time with plates coloured by the score lost on them (or by the signed latitude offset, or by the signed turn against the declinations), plate boundaries, velocity arrows and issues; all videos have the same frame size |
| `issues_overlay.gpmlz` | the largest issues of every time as point features; loaded into GPlates on top of the model, each feature shows only at its own time |

Each figure is written as PNG and PDF. A figure whose data are absent (for
example the lithology figure of a Precambrian run) is not drawn.

## Run record

| File | Content |
|---|---|
| `run_config.yaml` | the complete configuration of the run: defaults, model file and command-line overrides merged |
| `run_manifest.json` | `plateqc`, `python`, `pygplates`, `gplately` versions; `created`; `model`; `model_files` (every input file of the model); `runtime_s`; `mean_Q`, `min_Q`, `min_Q_time`; `n_issues`; `n_failed_times`; `figure_checks` (lettering problems per figure); `info` with `n_unreconstructable`, `not_applicable` (criteria left out for a model without plate boundaries) and `dataset_sizes` |
| `run.log` | the log of the run and of every later redrawing of the report |
| `failed_times.csv` | only if a time failed: `time` and the error text |

## Quality

**`criteria.csv`**, one row per criterion that applies to the model.

| Column | Meaning |
|---|---|
| `criterion` | name of the criterion |
| `rank` | rank from the configuration (1 matters most) |
| `scored` | False for a criterion that is reported but carries no weight (wrong frame, no paleomagnetic frame) |
| `data` | True for a criterion that rests on observations |
| `note` | why a criterion is not scored |
| `weight` | weight in the quality factor; the weights sum to 1 |

**`quality.csv`**, one row per evaluated time.

| Column | Meaning |
|---|---|
| `time` | centre of the moving window |
| `s_<criterion>` | mean score of the criterion in the window |
| `e_<criterion>` | evidence factor: 1 for model-only criteria, N / (N + 5) for data criteria |
| `n_<criterion>` | number of independent data in the window (data criteria) |
| `Q` | quality factor |
| `coverage` | share of the total weight that is active in the window |
| `Q_internal`, `Q_data` | the same weighted mean over the model-only and the data criteria |
| `loss_<criterion>` | quality lost to the criterion; the losses add up to 1 - Q |

**`metrics.csv`**, long format: `time`, `criterion`, `metric`, `value`. Every
criterion has `score` and `n`; the data criteria that use a reference level
also have `raw_score`. The other metrics:

| Criterion | Metrics |
|---|---|
| `topology` | `gap_pct`, `overlap_pct` (% of the surface in no plate, in more than one); `sz_no_polarity_pct`, `one_sided_boundary_pct` (% of length); `n_plates`, `n_networks` |
| `continental_overlap` | `overlap_pct` (% of the continental area covered by more than one plate); `deep_overlap_pct` (deeper than the tolerated depth); `depth_p95_km`; `continental_area_pct` (% of the surface) |
| `crust_on_plate` | `moving_pct` (% of the continental area that lies inside a rigid plate polygon, more than `edge_km` from its outline, and moves faster than the tolerated speed relative to that plate); `speed_p95` (cm/yr, of those nodes) |
| `boundary_kinematics` | `div_ok_pct`, `con_ok_pct`, `trf_ok_pct` (% of ridge and rift, trench, transform length that moves as its type requires); `div_length_km`, `con_length_km`, `trf_length_km` |
| `kinematic_continuity` | `jump_p50`, `jump_p95`, `jump_max` (change of velocity between successive stages; over the surface, of the largest change within the time step); `frame_jump_deg_myr` (change common to all plates); `area_above_ok_pct` |
| `plate_speed` | `rms_global`, `rms_continental`, `fastest_plate_rms`, `fastest_plate` |
| `boundary_rates` | `spreading_median`, `spreading_p95` (full rate); `convergence_median`, `convergence_p95`; `ridge_length_km`, `trench_length_km` |
| `net_rotation` | `net_rotation_deg_myr` |
| `trench_migration` | `trench_median`, `trench_p05`, `trench_p95` (trench-normal velocity, positive towards the overriding plate); `advancing_pct` (% of trench length); `subducting_trenchward_pct` (% of trench length whose subducting plate moves towards the trench) |
| `paleolatitude` | `misfit_median_deg`; `n_undefined_total` (poles whose plate has no rotation at their age) |
| `arc_magmatism`, `arc_zircon`, `metamorphism`, `ophiolites` | `distance_median_km` |
| `climate_lithology` | `abs_lat_median_deg` |
| `hotspot_tracks` | `distance_median_km` (over the hot spots with volcanism of that age) |
| `seafloor_spreading` | `distance_median_km` (over the pairs of conjugate isochrons of that age) |
| `subduction_support` (diagnostic) | `margin_trench_km` (trench length along continental margins); `supported_pct` (with arc rocks of the right age nearby); `n` (data available) |
| `collisions` (diagnostic) | `collision_km`; `supported_pct`; `n` |
| `global_budget` (diagnostic) | `n_plates`; `plates_above_1pct`; `largest_plate_pct`; `continental_area_pct`; `ridge_km`, `trench_km`, `transform_km`, `other_boundary_km`; `production_km2_yr`, `consumption_km2_yr` |

## Issues and episodes

**`issues.csv.gz`**, one row per detected issue and time.

| Column | Meaning |
|---|---|
| `time`, `criterion` | when and by which criterion |
| `loss` | share of the criterion's lost score (1 - score) at that time |
| `qloss` | share of the lost quality (1 - Q) at that time |
| `lon`, `lat` | position in the frame of the model at that time |
| `plate_a_id`, `plate_b_id`, `plate_a`, `plate_b` | plates involved (one plate, or the two sides of a boundary) |
| `feature` | boundary feature, datum label or kind of issue |
| `region` | present-day region of a datum (data criteria) |
| `value`, `unit` | the measured magnitude |
| `extent`, `extent_unit` | boundary length, area or number of data affected |
| `detail` | one sentence that states the issue |

**`episodes.csv`**: issues of one criterion, plate pair and region that follow
each other within one window, merged and ranked. `t_old`, `t_young`,
`n_times`; `score` (quality lost, integrated over time, in quality points x
Myr); `peak` and `peak_time`; the plates, region and feature of the issues;
`value` and `extent`, the largest of the episode; `lon`, `lat` and `detail` of
the largest issue at the peak time.

**`diagnostic_events.csv.gz`**: `time`, `diagnostic` (`unsupported_subduction`,
`continental_subduction`, `continent_continent_convergence`), `lon`, `lat`,
plates, `feature`, `length_km`, `supported_km` (length with a rock record
nearby), `value` (peak convergence). **`diagnostic_episodes.csv`** merges them
through time like the episodes, with `score` in km x Myr.

## Results per datum

**`data_paleolatitude.csv.gz`**, one row per pole that passed the selection.

| Column | Meaning |
|---|---|
| `id`, `label`, `ds`, `rocktype` | result number, rock name, dataset, rock type |
| `lon`, `lat` | sampling site, present day |
| `pole_lon`, `pole_lat`, `a95`, `q` | pole, its A95, quality sum |
| `age`, `age_min`, `age_max`, `t_near` | age and its range; the evaluated time at which the pole is counted |
| `pid`, `plate`, `region`, `cell` | plate in the model, present-day region, declustering cell |
| `lat_obs` | paleolatitude of the site given by the pole |
| `lat_pred` | latitude of the site in the paleomagnetic frame of the model |
| `misfit` | smaller of the two differences between `lat_pred` and plus or minus `lat_obs` |
| `dlat` | absolute modelled minus absolute observed paleolatitude |
| `excess` | misfit beyond A95 |
| `p` | score of the pole |
| `plon`, `plat` | site reconstructed in the frame of the model |

**`data_arc_magmatism`, `data_arc_zircon`, `data_metamorphism`,
`data_ophiolites` (`.csv.gz`)**, one row per datum at its best-fitting time.

| Column | Meaning |
|---|---|
| `ds`, `i`, `label`, `cls` | dataset, row in the dataset, label, class |
| `lon`, `lat`, `age`, `pid`, `region`, `cell` | present-day position, age, plate, region, declustering cell |
| `t`, `dt`, `t_near` | best-fitting time, its distance from the age, the time at which the datum is counted |
| `plon`, `plat` | position at `t` in the frame of the model |
| `d_sz`, `d_conv`, `d_any` | distance to the nearest trench, convergent boundary, boundary of any type |
| `side` | +1 on the overriding plate of the nearest trench, -1 on the subducting plate, 0 unknown |
| `sz_feature`, `over_pid`, `sub_pid` | the nearest trench and its two plates |
| `dist` | the distance the criterion uses |
| `p` | score of the datum |
| `ok` | True where the datum could be reconstructed |

**`data_climate_lithology.csv.gz`**, one row per occurrence: `ds`, `id`,
`label`, `cls` (`arid`, `cold`, `warm_humid`), `lon`, `lat`, `age`, `age_min`,
`age_max` (interval of the map), `pid`, `region`, `cell`, `t_best`
(best-fitting time), `abs_lat` (absolute paleolatitude at that time), `p`
(score), `n_times` (evaluated times in the interval), `plon`, `plat`.

**`data_hotspot_tracks.csv.gz`**, one row per polygon attributed to a hot
spot: `ds`, `id`, `label`, `cls` (`trail` or `lip`), `hotspot`, `lon`, `lat` (a
point inside the polygon, present day), `area_km2`, `age`, `t_near`, `pid`,
`pid_embedded` (plate ID stored in the dataset), `region`, `dist` (distance
from the present position of the hot spot to the polygon at its eruption age,
0 inside), `drift_km` (allowance for hot-spot motion at that age), `tol_km`
(tolerated distance including the allowance), `p` (score), `plon`, `plat`
(position of the point at that age in the frame of the model).

**`data_seafloor_spreading.csv.gz`**, one row per pair of conjugate isochrons:
`age`, `t_near`, `pid`, `conj` (the two plates), `n_points`, `dist` and
`dist_p90` (median and 90th percentile of the distance between the two
isochrons at their age), `plon`, `plat` (position in the frame of the model),
`label`, `region`, `p` (score).

## Mantle frame and slab pull

**`slab_pull.csv`**, one row per subducting plate and time: `time`,
`plate_id`, `plate`, `trench_km` (length of trench at which the plate
subducts), `area_mkm2` (area of the plate, million km2), `angle_deg` (angle
between the pull of its slabs and the torque its motion needs, in the frame
of the model; above 90 the plate moves away from its trenches),
`angle_nnr_deg` (the same angle after the net rotation of the lithosphere has
been removed), `frame` (frame of the model at that time), `lon`, `lat` (mean
position of those trenches).

**`against_slab_pull.csv`**, the plates that move against their slabs, largest
first (written when there is at least one): `plate_id`, `plate`, `t_old`,
`t_young`, `duration_myr` (number of times in the entry x time step),
`trench_km`, `area_mkm2`, `angle_deg`, `angle_nnr_deg` (medians over the
entry; `angle_deg` over the times in a mantle frame, empty for a model in a
paleomagnetic frame), `trench_km_max`, and `lon`, `lat` of the trenches at
the time of the longest trench.

**`slab_tomography.csv`**, one row per depth slice and one for all of them
(`slice` = `all`): `slice`, `depth_km`, `age_old`, `age_young` (trench ages
compared with the slice), `n_times`, `trench_length_km` (mean per time),
`anomaly` (mean velocity anomaly beneath the trenches in units of the RMS
anomaly of the depth, positive is fast), `shifted_mean`, `shifted_sd` (the
same for the model turned about the spin axis), `z` ((anomaly - shifted_mean)
/ shifted_sd), `n_better` of `n_shifts` (turned copies with a higher anomaly),
`best_shift_deg` (best-fitting shift, east positive).

**`slab_tomography_shifts.csv`**, one row per slice and shift: `slice`,
`depth_km`, `shift_deg` (angle by which the model is turned east; 0 is the
model as it is), `anomaly`.

## Comparison of runs

`python -m plateqc compare` writes a folder of its own (default
`results/compare/<runs>/`): `report.html` and `report.md`;
`compare_criteria.csv`, one row per common criterion with `rank`, `weight`
(within the common set) and the mean windowed score of every run;
`compare_quality.csv`, the quality factor of every run on the common basis at
every common time; and `figures/comparison`.

## Another weighting of a run

`python -m plateqc reweight <run folder>` writes `<run folder>_reweighted/`
(or `--out`): `criteria.csv`, one row per scored criterion with `rank`, `data`,
`weight_run` (as run) and `weight` (as reweighted); `quality.csv`, `time`,
`Q_run` and `Q`; and `report.md` / `report.html`. A comparison made with
`--rank` or `--weight` states the weighting in its report.

## Paleomagnetic frame

**`paleomag_frame.csv`**, one row per window with a global mean pole: `time`
(window centre), `n_poles`, `n_plates`, `gmp_lon`, `gmp_lat`, `a95`,
`offset_deg` (distance from the spin axis), `significant` (offset larger than
A95), `misfit_median_deg` and `misfit_median_frame_corrected_deg` (median
paleolatitude misfit as modelled, and with the global mean pole taken as the
spin axis).

**`paleomag_plates.csv`**, one row per plate and window: `time`, `pid`,
`plate`, `n_poles`, `dlat_deg` and `dlat_frame_corrected_deg` (median absolute
modelled minus absolute observed paleolatitude, as modelled and after the
common offset is removed), `misfit_median_deg`,
`misfit_median_frame_corrected_deg`, `pole_a95_median_deg`,
`mean_pole_offset_from_gmp_deg` and `mean_pole_a95_deg` (the plate's mean pole
relative to the global mean pole; this includes local rotations),
`significant`.

**`paleomag_hemisphere.csv`**, one row per plate and window with poles:
`time`, `pid`, `plate`, `n_poles`, `model_lat_deg` (signed latitude of the
plate's reference point in the model), `observed_abs_lat_deg` (absolute
paleolatitude of that point from the poles), `switch` (the model has the point
in the other hemisphere than in the previous data window), `since_ma` (that
window), `extra_travel_deg` (latitudinal travel that keeping the hemisphere
would have saved), `crossing_rate_cm_yr` (latitudinal speed that the crossing
requires).
