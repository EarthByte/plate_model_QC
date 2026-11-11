# Validation

How the workflow was benchmarked. Numbers refer to plateqc 0.1.0 with
pyGPlates 1.0.0 and GPlately 2.0.0.

## Inputs

The Cao et al. (2024) model delivered by the plate model manager (`Cao2024`)
is byte-identical, for both rotation files and all five topology files, to the
Zenodo deposit of the paper (https://doi.org/10.5281/zenodo.13628813).

Partitioning the 43,364 samples of the geochemistry compilation with the static
polygons of the model reproduces the plate IDs stored in the file for 99.7% of
the samples. All data of all datasets fall inside a static polygon.

## Conventions

The boundary normal returned by pyGPlates points to the left plate: a point
displaced along the normal lies in the left plate for 99.75% of sampled
boundary points, the remainder being at plate junctions. With polarity `Left`
meaning that the overriding plate is on the left, the present-day snapshot
gives the Pacific plate subducting beneath Japan, Kamchatka, the Aleutians,
the Marianas and Tonga-Kermadec, the Cocos plate beneath North America and
the Caribbean, and Australia beneath Java.

## Scoring machinery

`tests/test_core.py` (7 tests, a few seconds, no plate model needed) checks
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
  is the integrated loss.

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

The levels are stable over the Cenozoic. They were measured with one model;
plate boundaries of the last 20 Myr differ little between published models.

## Paleolatitude

6,454 results of the Global Paleomagnetic Database pass the selection for
0-1800 Ma. For Cao2024, whose reference frame is paleomagnetic, the test gives
for 0-100 Ma a median paleolatitude misfit of 5.5° against a median A95 of
6.0°, with 53% of the poles matched within their A95. This is the level of
agreement expected from the dispersion of study-mean poles and sets the
tolerance of the criterion (misfit beyond A95 tolerated up to 5°). The fit by
time interval and by plate is part of every report.

## Run on Cao2024, 0-1800 Ma

361 reconstruction times at 5 Myr steps took 495 s on one core (about 1.3 s
per time, plus 35 s to load and partition the datasets). All times resolved.
545 igneous zircons (3.6% of that compilation) could not be reconstructed
because their plate has no rotation at their age. The lettering checks of all
five figures pass.

## Scope

The workflow has been run on one model in a paleomagnetic frame. Net rotation
and trench migration are computed and reported for it but become scored
criteria only for a mantle-frame model. Thresholds are taken from the
literature cited in `METHODS.md` and from the benchmarks above; they are set in
`config/default.yaml`.
