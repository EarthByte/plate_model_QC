# Validation

How the workflow was benchmarked. Numbers refer to plateqc 0.3.1 with
pyGPlates 1.0.0 and GPlately 2.0.0. Six models from the plate model manager
were evaluated. Three have plate boundaries: Cao et al. (2024) in a
paleomagnetic frame, its mantle-frame counterpart Müller et al. (2025), and
Müller et al. (2022). Three are rotation-only models: Scotese & Wright (2018),
Torsvik & Cocks (2017) and Li et al. (2008).

## Inputs

The Cao et al. (2024) model delivered by the plate model manager (`Cao2024`)
is byte-identical, for both rotation files and all five topology files, to the
Zenodo deposit of the paper (https://doi.org/10.5281/zenodo.13628813).

Partitioning the 43,364 samples of the geochemistry compilation with the static
polygons of the model reproduces the plate IDs stored in the file for 99.8% of
the samples. All data of all datasets fall inside a static polygon.

The static polygons of different plates overlap in places: 44 of the 9,971
paleomagnetic sites, 46 of the 8,669 arc samples and 6 of the 15,240 igneous
zircons lie in polygons of more than one plate. Which polygon a search returns
first differs between installations, so the partition resolves these cases by
rule (a plate with a rotation at the age of the datum, then the smallest
polygon, then the lowest plate ID). Runs under macOS and under Linux then use
the same 6,454 poles and 14,695 zircons.

## Conventions

The boundary normal returned by pyGPlates points to the left plate: a point
displaced along the normal lies in the left plate for 99.75% of sampled
boundary points, the remainder being at plate junctions. With polarity `Left`
meaning that the overriding plate is on the left, the present-day snapshot
gives the Pacific plate subducting beneath Japan, Kamchatka, the Aleutians,
the Marianas and Tonga-Kermadec, the Cocos plate beneath North America and
the Caribbean, and Australia beneath Java.

## Scoring machinery

`tests/test_core.py` (26 tests, a few seconds, no plate model needed) checks
that:

- the grid is equal-area and the declustering cells have equal area;
- the net-rotation estimate recovers the rotation rate of a rigidly rotating
  shell (0.37°/Myr to within 0.001°/Myr);
- the paleolatitude given by a site and its pole does not change when both are
  rotated together;
- rank weights sum to 1, tied ranks share a weight and frame-gated criteria
  receive none;
- the quality lost to the criteria adds up to 1 - Q at every time, and a data
  criterion without data leaves Q to the remaining criteria;
- issues separated by less than one window merge into one episode whose score
  is the integrated loss;
- kinematic continuity returns a full score when all plates change their
  rotation by the same amount, reports that amount as the frame jump, and
  attributes a change of one plate to that plate;
- the global mean pole recovers an axis 15° from the spin axis from poles of
  mixed polarity to within 1.5°;
- the latitude belts of the lithologies ramp as specified;
- the common rotation is recovered exactly from velocities sampled on one
  eighth of the sphere and equals the net rotation on the whole sphere;
- overlapping continental blocks are scored by the depth of the overlap;
- a volcanic province that the model carries onto its hot spot scores 1, one
  that ends 10° away is scored by its distance, the losses add up to
  1 - score, turning the hot spots by 20° removes the credit, the allowance
  for hot-spot motion is taken off the distance, and a polygon older than the
  age limit of its chain is not used;
- conjugate isochrons that a model closes exactly score 1, and a misfit of 3°
  is scored by its distance and carried by one issue;
- a comparison keeps the criteria scored in every run and the times evaluated
  in every run, with weights that sum to 1;
- trenches above a fast band in a synthetic tomography model fit better than
  each of their 35 turned copies, and a time outside the age window of a depth
  is not compared with it.

For every criterion and time of the Cao2024 run the losses of the issues add
up to 1 - score.

## Present-day benchmark (Cao2024, 0 Ma)

| Quantity | Value |
|---|---|
| Ridge and rift length that diverges | 97.6% |
| Subduction-zone length that converges | 99.0% |
| Transform length within 30° of strike-slip | 84.9% |
| Gaps and overlaps in plate coverage | 0.0% |
| Median full spreading rate | 3.7 cm/yr |
| Median convergence rate at trenches | 5.2 cm/yr |
| Median trench-normal trench velocity | -1.6 cm/yr (retreat) |
| Global RMS plate speed (paleomagnetic frame) | 5.9 cm/yr |

## Continental overlap

Overlap of continental polygons of different plates, as a share of the
continental area, and depth of the grid nodes inside an overlap:

| Model | Overlap at the youngest time | Median | Largest (Ma) | 95th pct. of depth | Deepest overlap |
|---|---|---|---|---|---|
| Cao2024 | 0.3% | 2.8% | 8.5% (230) | 67-135 km | 215 km |
| Muller2025 | 0.3% | 2.8% | 8.4% (230) | polygons and relative motions of Cao2024 | |
| Muller2022 | 0.2% | 3.4% | 8.2% (240) | | |
| ScoteseWright2018 | 0.0% | 4.9% | 6.4% (240) | 95-105 km | 189 km |
| TorsvikCocks2017 | 0.2% | 1.3% | 2.3% | 46-63 km | 190 km |
| Li2008 | 0.9% (530 Ma) | 2.1% | 2.9% (610) | 50-315 km | 407 km |

The 95th percentile of depth is given for reconstructed times. Three models
overlap most at 230-240 Ma, in the Pangea fit, by 6-8% of the continental area,
and their overlaps are shallow: 95% of the
overlapping nodes lie within 135 km of the edge and none deeper than 215 km
(South America and Africa, Australia and Antarctica, North America and
Yucatan). In Li2008 two pairs of blocks reach 330-410 km into each other
(Amazonia and Marie Byrd Land at 1090-635 Ma, Rio de la Plata and Marie Byrd
Land at 700-540 Ma). The tolerance of 150 km and the failure depth of 300 km
separate the two cases: deep overlap never exceeds 0.4% of the continental
area in the first five models and reaches 0.8% in Li2008.

Polygon files hold overlaps of their own, at the present day, where nothing
has been reconstructed. Four of the polygon sets have such overlaps deeper
than 150 km:

| Model | Plates that overlap at the present day | Depth | Relative motion in the past |
|---|---|---|---|
| Li2008 | Laurentia (1101) and Baffin Island (1107) | 352 km | none |
| Wu2024 | South China (602) and "S.China before Grenville" (60202) | 405 km | none |
| TorsvikCocks2017 | Afghan (506) and Lut (583) | 190 km | from 100 Ma back |
| Scotese2016 | plates 701 and 905 | 318 km | from 100 Ma back |

The first two pairs never move relative to each other, so their overlap is
the same at every time and is left out; charged, it would be the largest
single issue of both models (in Li2008 the overlap score would be 0.995
instead of 0.998). The other two pairs are charged at the times at which they have
moved. The remaining six polygon sets have no present-day overlap deeper than
150 km, and their scores do not depend on the rule (ScoteseWright2018 at
5 Myr steps: identical with and without it).

## Continental crust on its plate

A continental block that carries a rotation of its own while it lies inside
the polygon of another rigid plate moves through that plate with no boundary
between them. The criterion reads the speed of the block relative to the
plate at every continental grid node that lies inside one rigid plate polygon
(deforming networks excluded), over the stage before and the stage after the
time, and keeps the smaller of the two. Read over the older stage alone, the
start of a topology slice counts as motion: Cao2024 scores 0.985 at 300 Ma
that way (Mongolian blocks handed to plate 701 at that age) and 1.000 with
both stages. Nodes within 100 km of the plate's outline are left out; 2 cm/yr
is tolerated and 10 cm/yr is a full failure.

Measured on the benchmark models at 20-Myr steps before the criterion was
adopted: Cao2024 0.9978, Muller2025 0.9978, Zahirovic2022 0.9975, Corcho2026
0.9973 (0-400 Ma), Tomopac2 0.9959 (0-240 Ma), Domeier2014 0.9994
(260-400 Ma), Li2023 1.0000 (560-1960 Ma). The typical case is India inside
the polygon of plate 801 at 40 Ma (2.6 cm/yr). In the 1-Myr runs the
full-plate models score 0.996 to 1.000. A model whose re-pathed Cimmerian
blocks ride through a fast Tethyan plate scores 0.972 at 250 Ma.

The overlap of narrow blocks is left to the depth rule of the overlap
criterion: the benchmark models hold 14 to 17 blocks per age with half or
more of their area on another plate's continental crust at shallow depth,
almost all of them small blocks of closed rifts and back-arc basins drawn
with their stretched crust, which geometry does not set apart from a block
that lies where it should not.

## Kinematic continuity

Change of plate velocity between successive 1 Myr stages in Cao2024, measured
at every stage boundary from 1 to 1799 Ma (26,284 plate-times) and weighted by
plate area, after removal of the change of net rotation:

| Interval (Ma) | Median | 95th pct. | 99th pct. | Area above 5 cm/yr | Area above 15 cm/yr |
|---|---|---|---|---|---|
| 0-100 | 0.1 cm/yr | 1.7 cm/yr | 4.3 cm/yr | 0.6% | 0.0% |
| 100-250 | 0.1 | 2.4 | 4.2 | 0.6% | 0.0% |
| 250-410 | 0.0 | 2.7 | 8.8 | 2.6% | 0.2% |
| 410-1000 | 0.0 | 1.1 | 6.2 | 1.5% | 0.1% |
| 1000-1800 | 0.0 | 0.3 | 2.4 | 0.5% | 0.0% |

For the last 100 Myr, where the rotations rest on the seafloor-spreading
record, 99.4% of plate area and time changes velocity by less than 5 cm/yr and
less than 0.01% by more than 15 cm/yr. The exceptions are small plates of the
Pacific realm and the reorganisation at 83 Ma, when 20% of the surface changes
by more than 5 cm/yr. These two values are the thresholds of the
criterion. Before 250 Ma the changes are concentrated at a few times at which
most of the surface changes velocity at once: 410 Ma (median change 14 cm/yr,
frame jump 1.5°/Myr), 440, 560, 585, 760, 1100 and 1110 Ma. They mark the
junctions of the building blocks of the model and the times at which the
rotations of most plates are tabulated.

The mean score over 395-415 Ma is 0.952 when evaluated every Myr and 0.960
when evaluated every 5 Myr: the score does not depend on the time step.

Cao2024 and Muller2025 have the same relative plate motions over 1800 Myr and
differ in reference frame. Their mean continuity scores are equal (0.996), and
the share of the surface that changes velocity by more than 5 cm/yr within a
5 Myr step is 5.2% in both over the whole range and 2.7% over 0-100 Ma, while
the largest frame jump is 1.5°/Myr in Cao2024 (410 Ma) and 0.5°/Myr in
Muller2025 (1235 Ma). Removing the common rotation makes the criterion
independent of the frame.

## Arc affinity of the geochemistry compilation

Share of 1° cells with samples of 0-60 Ma that lie on the overriding plate
within 600 km of a trench, and within 1000 km of a trench, for different
selections of the I-type, magnesian compilation:

| Selection | Cells | Within 600 km | Within 1000 km | Median distance |
|---|---|---|---|---|
| all samples | 1814 | 35% | 61% | 794 km |
| SiO2 ≥ 56 wt% | 1046 | 46% | 75% | 645 km |
| Nb/Nb* ≤ 0.5 | 763 | 52% | 77% | 569 km |
| SiO2 ≥ 56 wt% and Nb/Nb* ≤ 0.5 (adopted) | 592 | 55% | 79% | 537 km |

With the adopted selection the median distance to the trench is 273 km along
the Andean margin and 281 km in Arabia-Iran-Anatolia. The samples that remain
far from a trench are Paleogene magmatism of the North American Cordillera
inboard of the flat slab and post-collisional magmatism of Tibet. The selection
keeps between 40% and 65% of the cells in every interval back to 1800 Ma.

## Reference levels of the distance tests

Mean raw score (evidence-weighted) of the distance tests for Cao2024:

| Criterion | 0-20 Ma | 0-40 Ma | 0-60 Ma | Adopted |
|---|---|---|---|---|
| Arc magmatism | 0.832 (n = 356) | 0.836 (n = 500) | 0.826 (n = 603) | 0.83 |
| Igneous zircon | 0.746 (n = 336) | 0.717 (n = 623) | 0.737 (n = 878) | 0.75 |
| Metamorphism | 0.997 (n = 9) | 0.998 (n = 12) | 0.998 (n = 16) | 1.0 |

The levels are stable over the Cenozoic. Muller2025 gives 0.833 for arc
magmatism, 0.746 for igneous zircon and 0.997 for metamorphism over 0-20 Ma,
and 0.989 for the lithology belts over 0-34 Ma; Muller2022 gives 0.834, 0.745,
0.997 and 0.989. The three models share their Cenozoic plate boundaries, so
this confirms the numbers and their independence of the reference frame; a
model with independently drawn boundaries remains to be measured.

## Net rotation and trench migration in a mantle frame

Muller2025 is the mantle-frame counterpart of Cao2024: its relative rotations
are identical to those of Cao2024 for ten plate pairs at fourteen times
between 5 and 1790 Ma, its static and continental polygons are the same files,
and Africa's absolute rotation differs by up to 225°. Its plate boundaries
were revised in places, so criteria that use boundaries differ slightly
between the two for reasons other than the frame. The Cao2024 rotation
files supply its paleomagnetic frame, so the paleolatitude test uses the same
6,454 poles and returns the same score (0.825) for both.

| Quantity, 0-1800 Ma | Cao2024 (paleomagnetic frame) | Muller2025 (mantle frame) |
|---|---|---|
| Net rotation, median | 0.24°/Myr | 0.09°/Myr |
| Net rotation, 90th percentile | 0.63°/Myr | 0.15°/Myr |
| Net rotation, largest (Ma) | 1.37°/Myr (1105) | 0.50°/Myr (1235) |
| Times above 0.25°/Myr | 48% | 2% |
| Net-rotation score | 0.700 (not scored) | 0.994 |
| Trench-normal trench velocity, median | -0.6 cm/yr | -0.5 cm/yr |
| 5th to 95th percentile along trenches (median over time) | -6.3 to 4.1 cm/yr | -5.9 to 3.2 cm/yr |
| Trench-migration score | 0.852 (not scored) | 0.895 |
| Plate-speed score | 0.988 | 0.999 |

The limits adopted for net rotation (0.25 and 0.6°/Myr) separate the two
frames: the mantle frame stays below the tolerated value at 98% of the times,
the paleomagnetic frame at half of them. Muller2022, evaluated over
0-1000 Ma, has a median net rotation of 0.09°/Myr, a maximum of 0.41°/Myr and
a trench-migration score of 0.88.

## Hot-spot tracks

511 polygons of the volcanic provinces of Johansson et al. (2018) are older
than 1 Ma and attributed to one of 14 hot spots. They give 82 observations (one
per hot spot, class and 5 Myr step) between 0 and 135 Ma.

Median distance between a province at its eruption age and the present
position of its hot spot, the median tolerated distance (500 or 1000 km plus
0.5 cm/yr of hot-spot motion), and the mean score, in Muller2025 and in
Cao2024. The two models have the same relative plate motions; Muller2025 is
in a mantle frame, Cao2024 in a paleomagnetic frame.

| Class | Age (Ma) | Polygons | Hot spots | Tolerated (km) | Muller2025 (km) | Score | Cao2024 (km) | Score |
|---|---|---|---|---|---|---|---|---|
| Chains | 1-10 | 113 | 7 | 515 | 219 | 1.00 | 249 | 0.99 |
| Chains | 10-30 | 89 | 7 | 594 | 358 | 0.99 | 577 | 0.94 |
| Chains | 30-50 | 66 | 5 | 700 | 443 | 0.97 | 1034 | 0.65 |
| Chains | 50-80 | 60 | 4 | 850 | 415 | 0.99 | 1351 | 0.54 |
| Chains | 80-135 | 30 | 2 | 919 | 442 | 1.00 | 1159 | 0.71 |
| Flood basalts, plateaus | 10-30 | 20 | 3 | 1075 | 351 | 1.00 | 886 | 1.00 |
| Flood basalts, plateaus | 30-50 | 13 | 2 | 1155 | 664 | 1.00 | 638 | 1.00 |
| Flood basalts, plateaus | 50-80 | 60 | 2 | 1310 | 441 | 1.00 | 1578 | 0.75 |
| Flood basalts, plateaus | 80-135 | 60 | 4 | 1455 | 1038 | 1.00 | 848 | 0.97 |

In the mantle frame the chains stay within 450 km of their hot spot in the
median at all ages, inside the 500 km that a chain is allowed before any
hot-spot motion is counted. In the paleomagnetic frame they are 1000 to
1350 km away before 30 Ma. The mean score is 0.991 for Muller2025, 0.992 for
Muller2022 and 0.816 for Cao2024, where it is reported and not scored.

The allowance for hot-spot motion trades tolerance of real plume motion
against the power to recognise a wrong frame. Measured for three rates:

| Allowance (cm/yr) | Muller2025 | Cao2024 | Chains older than 30 Ma: Muller2025 | Cao2024 |
|---|---|---|---|---|
| 0 | 0.955 | 0.671 | 0.95 | 0.35 |
| 0.5 | 0.991 | 0.816 | 0.99 | 0.62 |
| 1.0 | 0.998 | 0.926 | 1.00 | 0.84 |

Without an allowance a mantle frame is charged for plume motion; at 1 cm/yr
the paleomagnetic frame passes nearly as well as the mantle frame. The
adopted 0.5 cm/yr keeps the two apart by 0.18 overall and by 0.37 on the
chains older than 30 Ma.

Response to a frame that is wrong by a known amount, measured by turning the
hot spots about the spin axis before the comparison (Muller2025; positive is
east):

| Shift (deg) | -30 | -20 | -10 | -5 | 0 | 5 | 10 | 20 | 30 |
|---|---|---|---|---|---|---|---|---|---|
| Mean score | 0.11 | 0.30 | 0.84 | 0.97 | 0.99 | 0.91 | 0.65 | 0.13 | 0.04 |

An error of 10° in longitude costs between 0.15 and 0.34 of the score and one
of 20° most of it. An error of 5° costs 0.02 to 0.08, which is the resolution
of the test.

By hot spot, Muller2025 against Cao2024 (median distance in km, mean score):

| Hot spot | Class | Polygons | Ages (Ma) | Muller2025 | Score | Cao2024 | Score |
|---|---|---|---|---|---|---|---|
| Hawaii | chain | 37 | 47-1 | 722 | 0.94 | 846 | 0.76 |
| Louisville | chain | 40 | 79-1 | 431 | 1.00 | 1288 | 0.56 |
| Tristan da Cunha | chain | 61 | 115-8 | 297 | 1.00 | 877 | 0.78 |
| Great Meteor | chain | 62 | 100-16 | 428 | 1.00 | 1265 | 0.61 |
| Easter | chain | 119 | 22-1 | 278 | 1.00 | 336 | 0.99 |
| Samoa | chain | 11 | 23-1 | 262 | 0.99 | 329 | 0.96 |
| Galápagos | chain | 17 | 17-3 | 173 | 1.00 | 120 | 1.00 |
| Réunion | chain | 8 | 65-32 | 526 | 0.91 | 596 | 0.88 |
| Marquesas | chain | 3 | 5-1 | 0 | 1.00 | 46 | 1.00 |
| Iceland | flood basalts | 68 | 62-15 | 378 | 1.00 | 1565 | 0.79 |
| Kerguelen | plateau, flood basalts | 10 | 117-40 | 916 | 1.00 | 470 | 1.00 |
| Marion | flood basalts | 42 | 91-90 | 1100 | 1.00 | 1016 | 0.98 |
| Tristan da Cunha | flood basalts | 8 | 135-132 | 920 | 1.00 | 856 | 1.00 |
| Réunion | flood basalts | 8 | 65 | 707 | 1.00 | 908 | 0.89 |
| Afar | flood basalts | 14 | 31-30 | 695 | 1.00 | 655 | 1.00 |
| Yellowstone | flood basalts | 2 | 17 | 579 | 1.00 | 364 | 1.00 |
| Galápagos | flood basalts | 1 | 88 | 1140 | 1.00 | 2348 | 0.09 |

The four long chains (Louisville, Tristan da Cunha, Great Meteor with the New
England and Corner seamounts, and Hawaii after the bend) carry the test. The
largest remaining misfit of the mantle frame is the Hawaiian ridge of 20 to
47 Ma, 540 to 890 km from Hawaii.

Two dated chains are not in the table, and the measurement shows why they
would mislead. The Emperor seamounts (76 to 47 Ma) reconstruct 650 to 1240 km
from Hawaii in Muller2025, which is the southward motion of the Hawaiian
plume before the bend and not a fault of the frame. The Ninetyeast Ridge (91
to 50 Ma) reconstructs 870 to 1120 km from Kerguelen in the mantle frame and
only 90 to 520 km in the paleomagnetic frame; it follows a fracture zone and
is not a pure hot-spot track.

For the rotation-only models only the provinces on polygons of the model can
be reconstructed, which are mostly flood basalts on continents: 8
observations for TorsvikCocks2017 (mean score 0.999) and 19 for
ScoteseWright2018 (0.990, not scored, the frame being paleomagnetic). With
flood basalts and their wide tolerance alone a paleomagnetic frame passes as
well as a mantle frame; the criterion separates frames only where oceanic
chains can be reconstructed.

Attribution matters. With every province compared to the nearest of the 68 hot
spots of Whittaker et al. (2015) instead of its own, 40% of the provinces of
that compilation lie within 500 km of a hot spot in Muller2025 and 27% in
Cao2024, against 10 ± 6% for the model turned about the spin axis: the nearest
hot spot is often the wrong one, and the difference between the frames
shrinks.

## Subduction zones against mantle tomography

Mean S-velocity anomaly of REVEAL beneath the trenches, in units of the RMS
anomaly of each depth, nine depths from 650 to 2500 km, trenches of 250 to
45 Ma, against the same trenches turned about the spin axis in steps of 10°:

| Model | Frame | Model | Turned copies | z | Copies that fit better | Best shift |
|---|---|---|---|---|---|---|
| Muller2025 | mantle | +0.29 | +0.07 ± 0.09 | 2.4 | 0 of 35 | 0° |
| Muller2022 | mantle | +0.29 | +0.07 ± 0.09 | 2.4 | 0 of 35 | 0° |
| Cao2024 | paleomagnetic | +0.20 | +0.08 ± 0.09 | 1.3 | 3 of 35 | 10° west |

The two mantle frames fit better than every turned copy of themselves; the
paleomagnetic frame of the same plate motions does not (the trenches of
Cao2024 and Muller2025 differ slightly, their total length by about 1%). The separation is
modest. A single depth slice gives z between -0.1 and 2.6 for Muller2025, so
only the mean over the depths is interpreted, and the neighbouring shifts of
±10° reach 0.16 to 0.21 against 0.29 for the model: the test recognises a
frame that is tens of degrees off in longitude and no less.

The two settings of the test were measured on this pair of models. Sampling at
the trench itself gives z = 1.8 for both frames and does not separate them;
sampling 300 km towards the overriding plate gives 2.4 for the mantle frame
and 1.3 for the paleomagnetic frame, and 400 and 600 km give the same within
0.3. A single sinking rate of 1.2 cm/yr in place of the range gives 2.5 to 2.7
and 1.1 to 1.2 for offsets of 200 and 400 km.

## A frame that changes with age

The PALEOMAP models (Scotese & Wright 2018; Scotese 2016) share the absolute
motion of Africa: tied to hot spots for 0-95 Ma (the rotation file cites
O'Connor & Duncan 1990 for 0-20 Ma) and to paleomagnetic poles before. Four
points on Africa, reconstructed with the PALEOMAP rotations, lie this far from
their positions in the mantle frame of Muller2025 and in the paleomagnetic
frame of Cao2024:

| Age (Ma) | to Muller2025 | to Cao2024 |
|---|---|---|
| 10-40 | 1.6-2.5° | 4.7-9.8° |
| 50-70 | 3.4-4.7° | 7.5-8.7° |
| 80-100 | 5.0-6.1° | 5.7-8.4° |
| 110-140 | 6.7-14.4° | 8.4-10.0° |

The frame stays within about 6° of the mantle frame through the hot-spot interval
and leaves it afterwards. The model files declare a mantle frame for
0-95 Ma, and hot-spot tracks scored on that interval give:

| Model | Frame at 0-95 Ma | Observations | Score |
|---|---|---|---|
| Muller2025, Muller2022 | mantle (optimised) | 134 | 0.991, 0.992 |
| Scotese2016 | hot spots | 134 | 0.953 |
| Cao2024, Merdith2021 | paleomagnetic | 134 | 0.789 |
| ScoteseWright2018 (continental polygons only) | hot spots | 17 | 0.989 |

The hot-spot interval of Scotese2016 scores like a mantle frame and unlike a
paleomagnetic one. Its latitudes do not suffer: over 0-95 Ma the paleolatitude
score is 0.93 in every model, and the global mean pole lies 0.6-5.2° from the
spin axis (median 2.7-2.8°) in the PALEOMAP models against 0.6-5.1° (median
2.8°) in the paleomagnetic frame of Cao2024.

## A test that was measured and left out

Large igneous provinces are said to erupt above the margins of the two large
low-velocity provinces at the base of the mantle (Torsvik et al., 2006). The
402 dated provinces of 15 to 300 Ma were reconstructed to their eruption age
and the anomaly of REVEAL at 2500 km, its deepest slice in the tutorial data,
was sampled beneath them. Muller2025 gives a mean of -0.29 RMS against
-0.14 ± 0.19 for its turned copies (z = -0.8, six copies slower); Cao2024
gives -0.44 against -0.18 ± 0.20 (z = -1.3). The provinces do lie above slow
mantle more often than chance, but the paleomagnetic frame scores better than
the mantle frame, so this statistic cannot tell a correct mantle frame from an
incorrect one and is not part of plateqc.

Torsvik, T.H., Smethurst, M.A., Burke, K. & Steinberger, B. (2006). Large
igneous provinces generated from the margins of the large low-velocity
provinces in the deep mantle. *Geophysical Journal International* 167,
1447-1460.

## Seafloor spreading

The isochron set holds 3,109 isochrons of 200 Ma or younger that are not named as synthetic. Tested against the
present-day age grid of Zahirovic et al. (2022), 1,179 of them lie on ocean floor of their own age (at least half of
their points on floor, median age difference within 10 Myr); the others were drawn for plates and basins since
subducted. A pair of conjugate isochrons (one pair per age and pair of plates) is tested if at least one of the two
is observed: 382 pairs with 44,546 points between 5 and 154 Ma. In Cao2024, Muller2025, Muller2022 and
Merdith2021, which share their ocean-basin rotations, the median distance between the two isochrons of a pair at
their age is 0.0 km and the 90th percentile 27 km; 98% of the pairs lie within 100 km, the tolerated
distance, and the mean score of the pairs is 0.988 for all four. The pairs that do not close are few and specific: the
Pacific-Phoenix isochrons of 121 Ma (6090 km) and the Algerian Basin of 13 to 15 Ma (500 to 700 km). They are listed
in the report of each run. With a tolerance of 5 or 20 Myr instead of 10, 372 or 386 pairs are tested and the score
is the same to the third decimal.

Two choices rest on measurements. Plate IDs: assigning the isochron points to
plates with the static polygons of Cao2024 reproduces the stored plate ID for
only 53% of them, because isochrons are the edges of those polygons; the
stored IDs are therefore used. Reference: the distance from an isochron to
the nearest ridge of the model at its age has a median of 24 to 70 km for
Cao2024, but it needs plate boundaries and depends on how close an evaluated
time lies to the age of the isochron; conjugate isochrons are compared at
their exact age and need no boundaries.

For ScoteseWright2018 and TorsvikCocks2017 the same computation gives a median
of 99 and 38 km and a 90th percentile above 3000 km. Whether their oceanic
plate IDs mean what the isochron file assumes has not been established, so
the criterion is switched off in their model files.

## Climate-sensitive lithologies

Absolute paleolatitude in Cao2024 of the occurrences of the atlas, at the
middle of the age interval of their map (5th and 95th percentile, in degrees):

| Lithology | 0-34 Ma | 34-66 Ma | 66-252 Ma | 252-539 Ma | Occurrences |
|---|---|---|---|---|---|
| Evaporites | 8-45 | 5-43 | 4-44 | 2-46 | 2,144 |
| Calcretes | 5-47 | 18-48 | 8-55 | 1-38 | 516 |
| Tillites | 58-73 | 56-63 | none | 31-78 | 133 |
| Dropstones | 37-63 | 51-65 | 64-84 | 40-77 | 40 |
| Glendonites | 40-61 | none | 66-81 | 24-70 | 33 |
| Bauxites | 2-49 | 2-51 | 4-58 | 1-38 | 687 |
| Laterites | 13-41 | 0-54 | 1-39 | 7-41 | 52 |
| Kaolinites (not scored) | 4-54 | 3-57 | 2-67 | 1-67 | 663 |
| Crocodilians (not scored) | 33-50 | 41-70 | 27-68 | none | 73 |
| Palms (not scored) | 31-45 | 37-73 | 39-56 | none | 39 |
| Coals (not scored) | 4-65 | 2-73 | 11-78 | 1-58 | 4,236 |

Evaporites keep the same poleward limit of 45° through four very different
climate states, and at most 1% of them lie beyond 60° in any interval; this
sets the belt of the arid class. Glacial deposits stay poleward of 37° in the
Cenozoic and Mesozoic and reach 31° (tillites) in the late Paleozoic ice age.
Bauxites and laterites stay within 50° except for a few percent in the
Mesozoic and Paleogene. Kaolinites, crocodilians, palms and coals have no
limit that holds through time and are left unscored.

With the adopted belts 3,608 occurrences are scored (2,662 arid, 206 cold, 740
warm and humid); 4.1%, 9.2% and 3.6% of them lie outside their belt at every
time within their age interval. The evidence-weighted mean raw score is 0.991
for 0-34 Ma, 0.989 for 34-66 Ma, 0.980 for 66-252 Ma and 0.976 for 252-539 Ma;
the reference level is 0.99. The losses of the issues add up to 1 - score at
every time to within rounding. The largest misfits are Early Cambrian
evaporites of Iberia, Morocco and Sardinia at 65-77° and Permian calcretes of
southern Africa at 61°.

The belts were measured with the model under test. They rest on its Cenozoic
part, where the latitudes of the continents differ little between published
models, and on the constancy of the evaporite limit through time.

## Carbonate platforms

Absolute paleolatitude in Cao2024 of the 730 platform polygons at the middle
of their growth span: median 9 to 30° depending on the era, 95th percentile
32 to 51°, largest value 58°. 3.6% lie poleward of 45° and none poleward of
60°, which sets the belt (45° tolerated, no credit from 60°); for 0-34 Ma the
95th percentile is 42°. The class scores 0.989. With the platforms the
criterion scores 0.989 against 0.987 without them, and its reference level
(mean raw score for 0-34 Ma) stays at 0.99.

## Detrital zircon

The sample table holds 27,003 samples: 17,177 from OneDZ (of 74,529 samples with
kept grains, those with a depositional age; 14,575 dated by numbers, 2,602 by
the names of stratigraphic units) and 9,826 from the workbooks of Puetz et al.
(2024) that OneDZ does not hold (9,738 of their 19,564 samples are in OneDZ).
11,921 have at least 60 grains, a depositional age above zero and a
depositional interval of at most 100 Myr: 4,028 convergent, 5,034 collisional
and 2,859 extensional. Distance to the nearest subduction zone of Cao2024 at
the best-fitting time within the depositional interval (± 5 Myr), for the
10,189 of them younger than 1000 Ma with a plate
(`notes/calibration/detrital_zircon/table.py` on the runs of
`notes/calibration/detrital_zircon/Cao2024_dz_all.yaml`):

| Age (Ma) | Category | Samples | Median (km) | Within 500 km | Within 1000 km | Beyond 2000 km |
|---|---|---|---|---|---|---|
| 0-100 | convergent | 1130 | 303 | 68% | 88% | 1% |
| 0-100 | collisional | 978 | 730 | 38% | 68% | 3% |
| 0-100 | extensional | 805 | 994 | 20% | 52% | 15% |
| 100-200 | convergent | 536 | 651 | 43% | 71% | 11% |
| 200-300 | convergent | 714 | 933 | 27% | 61% | 16% |
| 300-410 | convergent | 270 | 645 | 39% | 78% | 5% |
| 410-600 | convergent | 469 | 537 | 46% | 80% | 6% |
| 600-1000 | convergent | 262 | 795 | 34% | 68% | 7% |

For 0-100 Ma the convergent category behaves as Jian et al. (2022) found with
another database and another plate model (69% within 500 km, 82% within 1000
km), and the three categories are well apart. This sets the tolerance: 1000 km
holds nearly nine tenths of the convergent samples where the plate boundaries
are known best, and beyond 2000 km there are almost none. With the
best-fitting time in the stratigraphic range and declustering, the mean raw
score over 0-100 Ma at 1 Myr steps is 0.966 (1,211 convergent samples;
`notes/calibration/detrital_zircon/Cao2024_dz_ref.yaml`), the reference level 0.97.

## Ophiolites

The catalogue holds the 119 entries of Table 1 of Furnes et al. (2014); 77 are
subduction-related by their suggested setting. The eight ophiolites that also
appear in the table of the tutorial suite lie 14 to 116 km (median 35 km) from
the positions given there, and their ages agree within 8 Myr. In Cao2024, 74
ophiolites can be scored: the median distance to the nearest convergent
boundary is 439 km, 62% lie within 500 km and 3% beyond 1500 km. The raw score
is 0.96 for 0-100 Ma, 0.85 for 100-250 Ma and 0.82 before, 0.865 overall. The
largest misfits are Luobusa at 175 Ma (4550 km), Changning-Menglian at 267 Ma
(2300 km), and Saga and the Norwegian ophiolites of 484-498 Ma (1000 to
1100 km).

## Paleolatitude

6,454 results of the Global Paleomagnetic Database pass the selection for
0-1800 Ma. For Cao2024, whose reference frame is paleomagnetic, the test gives
for 0-100 Ma a median paleolatitude misfit of 5.5° against a median A95 of
6.0°, with 53% of the poles matched within their A95. This is the level of
agreement expected from the dispersion of study-mean poles and sets the
tolerance of the criterion (misfit beyond A95 tolerated up to 5°). The fit by
time interval and by plate is part of every report.

## Paleolatitude: sensitivity to the selection of poles

The selection of poles was varied one setting at a time (Cao2024; scores
weighted by the number of independent poles per time step, which gives 0.872
where the unweighted mean over the time steps is 0.825):

| Selection | Poles | Score | 0-540 Ma | Before 540 Ma | Median misfit |
|---|---|---|---|---|---|
| Q ≥ 3, A95 ≤ 16° (default) | 6,454 | 0.872 | 0.884 | 0.790 | 7.3° |
| Q ≥ 4 | 4,820 | 0.876 | 0.889 | 0.786 | 6.7° |
| Q ≥ 5 | 2,587 | 0.882 | 0.891 | 0.820 | 6.5° |
| no limit on Q | 6,988 | 0.870 | 0.882 | 0.790 | 7.4° |
| A95 ≤ 10° | 5,287 | 0.863 | 0.875 | 0.773 | 7.0° |
| age range ≤ 20 Myr or 5% of the age | 5,008 | 0.885 | 0.894 | 0.815 | 7.0° |
| sedimentary rocks left out | 2,864 | 0.882 | 0.908 | 0.772 | 6.1° |

The score moves by no more than 0.013 in either direction, so the verdict on
a model does not hinge on the selection. Sedimentary rocks are 48% of the
poles. Leaving them out raises the Phanerozoic score from 0.884 to 0.908 and
lowers the median misfit by 1.2°, the size of effect expected from
inclination shallowing; before 540 Ma it removes half of an already thin
record and the score falls. The default keeps the sediments, and
`exclude_rocktype_keywords: [sediments]` gives the stricter test.

## Declination

The criterion uses the poles of the paleolatitude criterion. A plate turned
about its own site by a known angle returns that angle as its declination
misfit, with the paleolatitude unchanged and for either polarity of the pole
(`test_declination_misfit_of_a_turned_plate`). Over the runs at 1 Myr steps it
scores 0.882 for Cao2024 and Muller2025, 0.922 for Muller2022, 0.957 for
Corcho2026, 0.929 for Domeier2014, 0.860 for the two Scotese models, 0.899 for
TorsvikCocks2017, 0.912 for Wu2024 and 0.648 for Li2008. What fails in Cao2024
between 10 and 250 Ma are blocks of orogens that the model carries without
their rotation (Pelso, Honshu and Kyushu, the Purcell Mountains, central
Hokkaido) and a few cratonic entries of three site cells.

The criterion separates reconstructions that the paleolatitude does not. A
reconstruction of East Asia that takes the place of each age from an older
age of its path against Siberia, and with it the orientation of that older
age, scores 0.919 in declination over 130-250 Ma; with the orientation of its
own age it scores 0.944, while the paleolatitude scores are 0.882 and 0.886.

A plate is judged at a time step only if it has three site cells there. A
plate whose few results are spread over neighbouring time steps or over
several plate IDs is not scored, so the criterion is silent where poles are
sparse.

## Driving forces

Present-day plates of Muller2025 larger than 1 million km2 with more than
1,000 km of trench at which they subduct, and the angle θ between the pull of
their slabs and the torque their motion needs:

| Plate | Trench (km) | θ | Misfit sin θ |
|---|---|---|---|
| Pacific | 14,950 | 15° | 0.25 |
| Nazca | 7,150 | 5° | 0.09 |
| Australia | 5,740 | 14° | 0.24 |
| South Philippine Sea | 4,190 | 28° | 0.47 |
| Owen Basin | 3,410 | 31° | 0.52 |
| Central Indian Basin | 2,490 | 6° | 0.11 |
| Cocos | 2,390 | 18° | 0.30 |
| South America | 1,920 | 37° | 0.60 |
| Northwest Caroline Sea | 1,710 | 95° | 1 |
| Eurasia | 1,120 | 29° | 0.48 |
| Caribbean | 1,100 | 59° | 0.86 |

The large slab-bearing plates move within 15° of the pull of their slabs.
With the parameters of Clennett et al. (2023) (slab 700 km long and 100 km
thick, density contrast 119 kg/m3, drag coefficient 6.4 x 10^14 Pa s/m) the
slab-pull reduction factor that balances a plate is 0.15 for the Pacific and
Australian plates, 0.05 for Nazca and 0.02 for Cocos, against 0.2-0.25 found
by Clennett et al. with slab thickness from seafloor age and the lithospheric
thickening force included. One strength does not fit all plates, which is why
the criterion scores the smallest residual, sin θ.

Scored with 0.5 and 1 as limits and weighted by trench length, Muller2025
reaches 0.827 over 0-20 Ma at 1 Myr steps (0.77-0.89); this is the reference
level. Through time at 10 Myr steps (50 Myr before 400 Ma), before division by
the reference level:

| Interval (Ma) | Score | Trench length on plates moving against their slabs |
|---|---|---|
| 0 | 0.83 | 6% |
| 10-100 | 0.82 | 9% |
| 110-250 | 0.84 | 5% |
| 260-400 | 0.73 | 7% |
| 450-1000 | 0.55 | 16% |
| 1050-1800 | 0.78 | 10% |

The Mesozoic and Cenozoic plates obey slab pull as well as the present-day
ones, with one exception that reproduces the main result of Clennett et al.:
between 85 and 58 Ma the Pacific plate moves at 101-133° to the pull of its
slabs, 4,500-8,900 km of trench (run at 1 Myr steps). The Neoproterozoic and early Paleozoic
plates of the model obey it least.

The test depends on the reference frame. Merdith2021 and Muller2022 have the
same plates and relative motions in a paleomagnetic and in a mantle frame;
the mantle frame scores higher throughout: 0.82 against 0.75 (0-100 Ma), 0.83
against 0.77 (110-250 Ma), 0.73 against 0.68 (260-400 Ma), 0.57 against 0.53
(450-1000 Ma). The criterion is therefore scored in a mantle frame and
reported as a diagnostic otherwise.

## Subducting plates and slab pull

Share of the trench length whose subducting plate moves towards the trench,
median over all times with the 10th and 90th percentile: Muller2025 87%
(69-97%), Muller2022 81% (65-93%), Cao2024 85% (67-98%). The mantle frame and
the paleomagnetic frame of the same plate motions differ by 2 points, so the
quantity describes a model and does not test its frame.

## Plates that move against their slabs

Measured with the records behind `slab_pull.csv`: Muller2025 and Cao2024 at
0-250 Ma every 1 Myr, Muller2025 at 255-1000 Ma every 5 Myr, Corcho2026 at
0-250 Ma every 5 Myr.

The angle without net rotation does not depend on the frame. Cao2024 and
Muller2025 have the same plates and relative motions in a paleomagnetic and
in a mantle frame. Over the 3,076 plate-times the two share at 0-250 Ma, the
angle between slab pull and plate motion differs by a median of 14° in the
frames of the two models (90th percentile 61°) and by a median of 0.1° once
the net rotation is removed; 94% of the plate-times agree within 1°. The
remainder are places in which the two models differ in content: in 106
plate-times the plate does not subduct along the same length of trench.

In Muller2025 at 0-250 Ma the plates that move at more than 90° to the pull
of their slabs hold 5.9% of the trench length in the frame of the model (mean
over time), 7.4% without net rotation and 5.5% in both. At 255-1000 Ma the
three numbers are 14.3%, 14.1% and 12.9%.

Entries of the list for Muller2025 at 0-250 Ma, by threshold:

| Trench of at least | 5 Myr | 10 Myr | 20 Myr |
|---|---|---|---|
| 1,000 km | 15 | 12 | 2 |
| 2,000 km | 9 | 8 | 2 |
| 3,000 km | 6 | 6 | 1 |

With 2,000 km and 10 Myr the list of Muller2025 at 0-250 Ma has eight
entries, ordered by trench length x duration:

| Time (Ma) | Plate | Against its slabs for | Trench (km) | Plate area (million km2) | θ | θ without net rotation |
|---|---|---|---|---|---|---|
| 85-57 | Pacific | 29 Myr | 6,070 | 104 | 114° | 117° |
| 219-210 | Cache Creek/Mezcalera Ocean (131) | 10 Myr | 14,060 | 14 | 96° | 103° |
| 163-135 | Eurasia | 24 Myr | 2,210 | 39 | 155° | 148° |
| 169-150 | Mongol-Okhotsk Ocean (380) | 16 Myr | 2,930 | 30 | 101° | 99° |
| 54-45 | South Philippine Sea | 10 Myr | 3,640 | 5 | 154° | 152° |
| 100-90 | Woyla back-arc (787) | 11 Myr | 3,050 | 4 | 99° | 106° |
| 200-190 | Mongol-Okhotsk Ocean (380) | 11 Myr | 3,000 | 22 | 110° | 151° |
| 110-101 | North Woyla (789) | 10 Myr | 3,140 | 2 | 149° | 153° |

Cao2024 yields the same eight plates and intervals from the angle without net
rotation alone; the Cache Creek entry begins at 229 Ma there and lasts 19
Myr, because Muller2025 has that plate within 90° of its slabs in its own
frame before 219 Ma. Corcho2026 has 14 entries at 0-250 Ma, the Pacific plate
at 85-65 Ma first among them (25 Myr, 7,950 km of trench, 120° and 110°).
Muller2025 at 255-1000 Ma has 48 entries.

What an entry holds, for the first of them. At 85-64 Ma the Pacific plate of
Muller2025 subducts only east of Australia, along 5,560-6,180 km of the
subduction zones that open the South Loyalty Basin and of the Melanesian
(Vityaz) trench. The plate moves away from these trenches at 0.2-3.4 cm/yr
and the trenches retreat at 2.1-4.8 cm/yr, which leaves 0.6-2.8 cm/yr of
convergence. From 63 Ma the plate also subducts beneath north-east Siberia
and from 57 Ma beneath Japan, and at 56 Ma its motion is back within 90° of
the pull of its slabs (76°). The entry does not hang on the frame, since the
angle is the same without net rotation; it points at the subduction zones of
the south-west Pacific between 85 and 57 Ma.

## Global mean pole and hemispheres

A global mean pole could be determined for 130 of the 181 windows of 0-1800 Ma
in Cao2024; in 57 of them it lies further from the spin axis than its A95.

| Interval (Ma) | Windows | Offset beyond A95 | Median poles | Median offset | Median A95 |
|---|---|---|---|---|---|
| 0-100 | 11 | 6 | 228 | 2.8° | 2.9° |
| 110-250 | 15 | 8 | 136 | 4.6° | 4.1° |
| 260-540 | 29 | 18 | 89 | 7.2° | 8.2° |
| 550-1000 | 28 | 10 | 12 | 20.0° | 21.4° |
| 1010-1800 | 47 | 15 | 13 | 11.8° | 16.2° |

The offsets of 2-5° at 10-60 Ma and of 12-17° in the Devonian (360-420 Ma) are
resolved by many poles; the largest offsets, about 40° at 580-590 and at
960 Ma, rest on 9 to 24 poles. Taking the global mean pole as the spin axis
changes the median misfit of a window by about a degree or less, and not always
downwards: most of the paleolatitude misfit of the model belongs to single
plates. 76 plates depart
from their poles by more than the combined A95 in at least one window after
the common offset is removed. The model moves a plate from one hemisphere to
the other between successive data windows in 19 cases, 9 of them older than
540 Ma.

## Runs

At 1 Myr steps with eight processes on a workstation; all times resolved and
the lettering checks of all figures pass in every run.

| Model | Range (Ma) | Times | Criteria scored | Run time | Mean Q |
|---|---|---|---|---|---|
| Cao2024 | 0-1800 | 1801 | 16 | 377 s | 0.956 |
| Muller2025 | 0-1800 | 1801 | 20 | 353 s | 0.955 |
| Zahirovic2022 | 0-410 | 411 | 20 | 163 s | 0.960 |
| Domeier2014 | 250-410 | 161 | 19 | 114 s | 0.778 |
| Corcho2026 | 0-410 | 411 | 20 | 351 s | 0.961 |
| Tomopac2 | 0-250 | 251 | 20 | 155 s | 0.937 |
| Li2023 | 541-2000 | 1460 | 15 | 220 s | 0.934 |
| ScoteseWright2018, rotation only | 0-540 | 541 | 7 | 53 s | 0.970 |
| Scotese2016, rotation only | 0-750 | 751 | 7 | 57 s | 0.964 |
| TorsvikCocks2017, rotation only | 0-540 | 541 | 7 | 136 s | 0.955 |
| Wu2024, rotation only | 0-540 | 541 | 6 | 80 s | 0.961 |

The models in a mantle frame are scored on four criteria more than the
others, driving forces among them, so their mean Q is not comparable with
that of the paleomagnetic-frame models; `compare` puts them on one basis.
Runs at 5 Myr steps return a mean Q within 0.004 of the values at 1 Myr steps
and the same order, so a pilot at 5 Myr steps is a fair preview of a full
run. Two runs of one model differ in a few of its tens of thousands of
boundary-kinematics issues and in nothing else, far below the third decimal
of Q.

Five full-plate models evaluated with `--continents-only` (five to seven
criteria): Cao2024 0.971, Muller2025 0.973, Zahirovic2022 0.974, Li2023 0.956,
Domeier2014 0.946; they take 40 to 136 s. Merdith2021 and Muller2022 are not
part of the set: Cao2024 and Muller2025 contain them.

The subduction zones distributed with Domeier2014 carry no polarity, so its
topology criterion scores 0 and trench migration cannot be evaluated; on
boundary kinematics (0.979), arc magmatism (0.879) and igneous zircon (0.951)
it scores above the other full-plate models over 250-410 Ma (0.854-0.875,
0.523-0.565 and 0.758-0.776).

Mean scores of the criteria shared by seven of the models:

| Criterion | Cao2024 | Muller2025 | Zahirovic2022 | Li2023 | ScoteseWright2018 | TorsvikCocks2017 | Wu2024 |
|---|---|---|---|---|---|---|---|
| Continental overlap | 1.000 | 1.000 | 1.000 | 0.990 | 1.000 | 1.000 | 1.000 |
| Kinematic continuity | 0.997 | 0.997 | 0.998 | 0.993 | 0.999 | 0.992 | 0.997 |
| Paleolatitude | 0.822 | 0.822 | 0.881 | 0.768 | 0.876 | 0.866 | 0.873 |
| Declination | 0.882 | 0.882 | 0.962 | 0.835 | 0.860 | 0.899 | 0.912 |
| Plate speed | 0.988 | 0.999 | 0.999 | 0.965 | 0.990 | 0.863 | 0.881 |
| Climate lithologies | 0.985 | 0.985 | 0.992 | not scored | 0.993 | 0.994 | 0.994 |

Cao2024 and Muller2025 are a like-for-like pair. Where they differ beyond the
frame, the plate boundaries differ: topology scores 0.975 and 0.998, arc
magmatism 0.646 and 0.611, igneous zircon 0.680 and 0.652, and the lowest
quality factor on the criteria the two share is 0.75 at 1368 Ma in Cao2024
against 0.90 at 571 Ma in Muller2025. The low in Cao2024 is one defect: between 1380 and 1341 Ma two
plate polygons (plates 911001 and 201) cover the same 10% of the surface.

`python -m plateqc compare` puts runs on a common basis. For Muller2025 and
Cao2024 that basis is 16 criteria and 1801 times: the quality factor is 0.960
against 0.956, with the lowest window at 0.904 (571 Ma) against 0.755
(1368 Ma). On the 16 criteria and 411 times shared by Cao2024, Muller2025,
Zahirovic2022 and Corcho2026 the four lie between 0.957 and 0.963; on the
14 criteria and 1260 times shared by Cao2024, Muller2025 and Li2023 they
score 0.958, 0.963 and 0.933.

The models cover different time ranges, so the columns are not a ranking.
In Cao2024 545 igneous zircons (3.6% of that compilation) could not be
reconstructed because their plate has no rotation at their age.

The plate boundaries distributed with Scotese & Wright (2018) carry no
subduction polarity, so with `topologies: true` the topology criterion scores 0
and trench migration cannot be evaluated; the model is evaluated as a
rotation-only model.

In Cao2024 and Muller2022 the crust produced at ridges exceeds the crust
consumed at trenches by 5-7% in the median (10th to 90th percentile of the
ratio: 0.93 to 1.21), the part taken up by boundaries of other types.

## Models that revise the subduction history: Tomopac2 and Corcho2026

Tomopac2 (Chen et al., 2025) is Muller2022 with the subduction history in and
around the Pacific rebuilt since 200 Ma from slabs unfolded from mantle
tomography; the frame and the motions of the large plates are the same. Both
were evaluated at 26 times, 0-250 Ma in steps of 10 Myr, with the present-day
polygons of Muller2022 assigning the data, so every difference below comes
from the revised plates and plate boundaries.

| Criterion | Muller2022 | Tomopac2 |
|---|---|---|
| Arc magmatism | 0.851 | 0.867 |
| Igneous zircon | 0.719 | 0.744 |
| Detrital zircon | 0.903 | 0.916 |
| Metamorphism | 0.829 | 0.841 |
| Ophiolites | 0.887 | 0.898 |
| Trench migration | 0.921 | 0.943 |
| Driving forces | 0.951 | 0.945 |
| Seafloor spreading | 0.962 | 0.952 |
| Boundary kinematics | 0.949 | 0.946 |
| Net rotation | 1.000 | 0.967 |
| Topology | 0.953 | 0.803 |
| Q | 0.960 | 0.935 |

The five criteria that hold a model against the geological record of
subduction all rise, and the trenches migrate less. Q falls nevertheless, and
the topology criterion accounts for it: 89 of the 754 subduction zones in the
published file carry no polarity, among them the Mariana, Izu-Bonin, Kronotsky
and Philippine Sea trenches, which amounts to 20-47% of the trench length at
every evaluated time from 0 to 90 Ma. A trench without polarity cannot be
tested for the side its arc lies on or for the plate it pulls. The remaining criteria differ by 0.003 or
less.

Corcho2026 (Rodriguez Corcho & Zahirovic, 2026) rebuilds the western margin
of North America for 410-0 Ma, with intra-oceanic arcs and back-arc basins
outboard of the continent, inside the global model of Zahirovic et al. (2022).
It carries more trench than Muller2022 at every time from 100 to 400 Ma,
16,000 km in the median and up to 31,000 km, all of it with polarity.
Evaluated at 1 Myr steps, with its own present-day polygons assigning the
data, against Muller2022 at the same times:

| Criterion | Muller2022, 0-250 Ma | Corcho2026, 0-250 Ma | Muller2022, 260-410 Ma | Corcho2026, 260-410 Ma |
|---|---|---|---|---|
| Boundary kinematics | 0.951 | 0.945 | 0.852 | 0.939 |
| Topology | 0.974 | 0.986 | 0.988 | 0.976 |
| Arc magmatism | 0.856 | 0.863 | 0.550 | 0.539 |
| Igneous zircon | 0.791 | 0.761 | 0.766 | 0.822 |
| Detrital zircon | 0.900 | 0.906 | 0.833 | 0.841 |
| Metamorphism | 0.902 | 0.877 | 0.618 | 0.509 |
| Ophiolites | 0.914 | 0.884 | 0.731 | 0.726 |
| Driving forces | 0.946 | 0.939 | 0.854 | 0.922 |
| Trench migration | 0.928 | 0.908 | 0.844 | 0.857 |
| Seafloor spreading | 0.990 | 0.993 | | |
| Quality factor Q | 0.965 | 0.965 | 0.926 | 0.943 |

The two models are level at 0-250 Ma. At 260-410 Ma Corcho2026 has the higher
quality factor: the kinematics of its plate boundaries, the driving forces and
trench migration score higher, and so do the two zircon criteria; arc
magmatism and ophiolites are level, metamorphism and topology score lower. The
global models beneath the two differ as well, so the table compares two
models, not one margin.

Chen, Y.-W., Wu, J., Bunge, H.-P., Stotz, I., Robl, G. & Schuberth, B.S.A.
(2025). Tomopac2: an unfolded-slab plate reconstruction validated via mantle
circulation models in a closed-loop experiment. *Proceedings of the Royal
Society A* 481, 20240726. https://doi.org/10.1098/rspa.2024.0726

Rodriguez Corcho, A.F. & Zahirovic, S. (2026). A GPlates tectonic
reconstruction of the western North American margin since the Devonian
(version 2.0.0). Zenodo. https://doi.org/10.5281/zenodo.21809464

## Videos and summary figures

The frames of the videos were drawn with PyGMT 0.19 and GMT 6.5 from frame
data of Muller2025 (plate polygons) and TorsvikCocks2017 (continental polygons
only), and encoded with ffmpeg: drawing a frame takes 0.7 to 0.9 s per
criterion. The complete command was run on a workstation (macOS) for
Muller2025, 0-1800 Ma at 5 Myr steps: the paleolatitude and arc-magmatism
videos, 361 frames each at 8 frames per second, took about eight minutes on
four processes, resolving the model included. The images of the two criteria
differ by a few pixels in width (872 and 876 x 516, from the annotation of
the colour bar); the encoder places every image on a canvas of 888 x 526
pixels, and a test feeds it images of three sizes and checks the size and
the number of frames of the result. The signed latitude offset behind the
paleolatitude videos and figures has a median size of 7° in Muller2025 over
2,936 plate-times.

## Scope

Net rotation, trench migration and hot-spot tracks are scored for models in a
mantle frame and reported as diagnostics otherwise. The hot-spot record ends
at 135 Ma and the tomography test at 250 Ma; before that a mantle frame is
judged by net rotation and trench migration alone. Thresholds are taken from the literature
cited in `METHODS.md` and from the benchmarks above; they are set in
`config/default.yaml`. The lithology atlas covers the Phanerozoic, so the
climate criterion is silent before 539 Ma. The ophiolite criterion rests on 77
Phanerozoic ophiolites. The three topological models belong to one family of relative plate
motions, and the reference levels of the distance tests have not yet been
measured with independently drawn plate boundaries.
