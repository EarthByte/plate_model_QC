# Methods

`plateqc` evaluates a topological plate model at a sequence of reconstruction
times. Each criterion returns a score between 0 and 1 at each time, where 1
means that no shortcoming was detected, together with the list of issues that
account for the missing part. The scores are combined into a quality factor in
a moving time window.

## Sampling of the model

At each time t the topologies are resolved with pyGPlates and sampled in two
ways.

*Boundary points.* Points every 0.5° along all plate boundaries
(`TopologicalSnapshot.calculate_plate_boundary_statistics`). Each point carries
the boundary feature type and name, the plates to its left and right, the
relative velocity of those plates resolved into a boundary-normal component
(positive for convergence) and a boundary-parallel component, the velocity of
the boundary itself, and the length of boundary it represents. For subduction
zones the polarity gives the overriding and the subducting side.

*Global grid.* 20,000 nodes of a Fibonacci lattice, each representing the same
area (about 25,500 km²). Each node carries the plate that contains it, its
velocity, the number of plate polygons covering it, and whether it lies inside
a continental polygon reconstructed to t.

Velocities are stage velocities over [t + 1 Myr, t]; at the oldest time of the
model the stage [t, t - 1 Myr] is used.

## Criteria computed from the model alone

**Topology (rank 1).** Three properties are multiplied. (i) Coverage: the
fraction f of the Earth's surface that lies in no plate polygon (gap) or in
more than one (overlap) scores 1 for f ≤ 0.05% and falls linearly to 0 at
f = 2%. (ii) The fraction of subduction-zone length with a Left or Right
polarity. (iii) The fraction of boundary length with a plate on both sides.

**Boundary kinematics (rank 1).** Each boundary point is tested against its
feature type. Mid-ocean ridges and continental rifts must not converge and
subduction zones must not diverge: a boundary-normal velocity of the wrong sign
scores 1 up to 0.5 cm/yr and 0 from 2 cm/yr. A transform must slip along
strike: the boundary-normal speed in excess of what a 30° oblique transform
would have is scored with the same 0.5-2 cm/yr ramp. The criterion score is the
length-weighted mean over all ridge, rift, subduction and transform points.

**Kinematic continuity (rank 2).** A rotation model is a table of finite
rotations, and plate velocities change in steps at the times of the table. A
step that is too large marks a faulty rotation sequence, a wrong fixed plate at
a crossover, or the junction of two models that were built separately. At a
stage boundary t' the stage ending there, [t' + 1 Myr, t'], and the stage
starting there, [t', t' - 1 Myr], give two angular velocities of every plate
and therefore two velocities at each grid node of a rigid plate. Their
difference Δv contains a part common to all plates, the change of net rotation
ΔΩ = 3/2 ⟨r × Δv⟩, which is a property of the reference frame; it is removed
and reported as the frame jump. The remaining change |Δv - ΔΩ × r| scores 1 up
to 5 cm/yr and 0 from 15 cm/yr. All stage boundaries within half a time step of
the evaluated time are tested and averaged, so the score does not depend on
the time step of the run, and the criterion score is the mean over the nodes,
that is over plate area. Plates that have no rotation on one side of the stage
boundary begin or end there and are left out. Because the common part is
removed, the criterion applies in every reference frame.

**Plate speed (rank 3).** The RMS speed of each plate is computed from the grid
nodes it contains. Following the tectonic speed limits of Zahirovic et al.
(2015), a plate that is at least half continental scores 1 up to 10 cm/yr and 0
from 15 cm/yr; a plate that is less than half continental scores 1 up to
20 cm/yr and 0 from 30 cm/yr. The criterion score is the area-weighted mean
over plates.

**Boundary rates (rank 3).** Full spreading rate at diverging mid-ocean ridges
and boundary-normal convergence rate at converging subduction zones score 1 up
to 20 cm/yr and 0 from 30 cm/yr, weighted by boundary length.

**Net rotation (rank 4, mantle frames).** The net rotation of the lithosphere
is ω = 3/2 ⟨r × v⟩ over the grid. Its magnitude scores 1 up to 0.25°/Myr and 0
from 0.6°/Myr.

**Trench migration (rank 4, mantle frames).** The velocity of each trench point
normal to the trench, positive towards the overriding plate, scores 1 for
speeds up to 3 cm/yr and 0 from 10 cm/yr, weighted by trench length.

Net rotation and trench migration describe motion relative to the mantle. They
enter the quality factor only for models whose reference frame is declared as
`mantle`; for other models they are computed and reported as diagnostics.

## Criteria that use observations

Observations are assigned to plates by partitioning their present-day position
with the static polygons of the model under test, and reconstructed with the
rotation model. A datum whose plate has no rotation at its age is left out and
counted. Data are declustered: all data of one criterion that share a time
step, a plate and an equal-area cell count once, with the mean score of the
cluster. The evidence count n of a criterion at a time is its number of
clusters.

**Paleolatitude (rank 2).** Source: the Global Paleomagnetic Database
(https://gpmdb.net), in the snapshot distributed with the GPlately-pyGMT
tutorials. Poles are selected by Van der Voo quality (Q ≥ 3), A95 ≤ 16° and an
age range no wider than the larger of 40 Myr and 10% of the age. A pole and
its sampling site give the paleolatitude of the site, λ_obs = 90° - p, where p
is the angular distance between site and pole. The model gives λ_mod, the
latitude of the site reconstructed at the age of the pole in the paleomagnetic
frame of the model. The misfit is the smaller of |λ_mod - λ_obs| and
|λ_mod + λ_obs|, so that either polarity is accepted. The part of the misfit
beyond A95 scores 1 up to 5° and 0 from 25°. Clusters use 2° cells.

Paleolatitude, unlike the pole position itself, does not change when a block
rotates about a local vertical axis, so the test also applies to poles from
deformed belts. It requires the plate ID that anchors the paleomagnetic frame
of the model (`paleomag_anchor_plate_id`).

**Arc magmatism (rank 3).** Source: the whole-rock geochemistry compilation
distributed with Cao et al. (2024), restricted to rocks of arc affinity:
SiO2 ≥ 56 wt% and a measured Nb anomaly Nb/Nb* ≤ 0.5. Each sample is
reconstructed at every evaluated time within its age range (± 5 Myr) and its
distance to the nearest trench is measured, together with the side of the
trench it lies on. On the overriding plate the distance scores 1 up to 600 km
and 0 from 1500 km; on the subducting plate 1 up to 150 km and 0 from 600 km.
The best-fitting time within the age range counts. Clusters use 1° cells.

**Climate-sensitive lithologies (rank 4).** Source: the atlas of lithologic
indicators of climate of Boucot et al. (2013), 28 maps from the Lower Cambrian
to the Miocene, in the digital tables distributed with the GPlately-pyGMT
tutorials. Three classes carry a latitude constraint that holds in icehouse
and hothouse climates alike. Evaporites and calcretes form in the arid belts
and should not lie poleward of 45° (score 1 up to 45°, 0 from 60°). Tillites,
dropstones and glendonites record cold conditions and should not lie
equatorward of 40° (score 1 from 40°, 0 below 20°). Bauxites and laterites
form by intense weathering in warm, humid climates and should not lie poleward
of 50° (score 1 up to 50°, 0 from 70°). The other lithologies of the atlas are
not scored: coals occur from the equator to the polar regions, and kaolinites,
palms, mangroves and crocodilians reach beyond 60° in the Mesozoic and
Paleogene. Each occurrence carries the age interval of its map (International
Chronostratigraphic Chart 2023/09). It is reconstructed in the paleomagnetic
frame at every evaluated time within that interval and judged at the time that
fits best; it then counts at each of these times with the weight 1/(number of
times), so that its evidence is spread over the interval instead of being
attached to one arbitrary time. Clusters use 2° cells. The test is independent
of the paleomagnetic data: it reads latitude from the rock record.

**Igneous zircon (rank 5).** Source: igneous zircon U-Pb ages of Wu et al.
(2023), tested like arc magmatism.

**Metamorphism (rank 5).** Source: the thermobaric-gradient compilation
distributed with Cao et al. (2024). Low T/P rocks (< 375 °C/GPa) should lie
near a trench (score 1 up to 400 km, 0 from 1200 km); intermediate T/P rocks
(375-775 °C/GPa) near a convergent boundary, that is a subduction zone or any
boundary converging faster than 0.5 cm/yr (1 up to 500 km, 0 from 1500 km).
The age tolerance is ± 10 Myr.

**Ophiolites (rank 5).** Source: the table of 40 ophiolites distributed with
the GPlately-pyGMT tutorials, selected from Furnes et al. (2014). An ophiolite
forms above a subduction zone or is carried to one, and is emplaced where an
ocean or a back-arc basin closes. At its age (± 15 Myr) it should therefore lie
near a convergent boundary: score 1 up to 500 km, 0 from 1500 km, the same
reach as for intermediate T/P metamorphism. With 40 data the criterion rarely
has more than one or two in a window, and the evidence factor keeps its
influence on Q small; any larger catalogue with position and age can replace
the table through the `csv_points` dataset type.

**Reference level of the distance tests.** The rock record never samples one
tectonic setting only: even for a correct reconstruction a share of arc-type
rocks lies far from any trench (flat-slab and post-collisional magmatism). The
mean raw score of a distance test over 0-20 Ma, where plate boundaries are
known best, is therefore taken as the reference level r (0.83 for arc
magmatism, 0.75 for igneous zircon, 1.0 for metamorphism and ophiolites), and
the score of a time step is min(1, raw / r). The raw score is kept in
`metrics.csv`. The latitude belts of the lithologies are treated in the same
way, with the reference level 0.99 measured for 0-34 Ma.

## Diagnostics outside the quality factor

**Unsupported subduction.** Trench points whose overriding side is continental
150 km behind the trench are tested for arc-type rocks or igneous zircons of
the right age (± 15 Myr) within 800 km.

**Collisions.** Two situations are listed: continental crust 100 km outboard of
a converging trench, on the subducting side; and convergence faster than
0.5 cm/yr across a boundary that is not a subduction zone with continental
crust on both sides. Each is tested for low or intermediate T/P metamorphic
rocks or metamorphic zircons within 600 km and ± 20 Myr.

**Global mean pole.** The paleolatitude criterion judges one pole at a time and
cannot tell a misfit shared by all plates from a misfit of one plate. The poles
of a 20 Myr window, rotated with their plates into the paleomagnetic frame of
the model, should scatter about the spin axis. Their mean is computed every
10 Myr from the independent poles of the window (one per plate, 2° cell and
time step; at least 8 poles from 3 plates). Polarity is left free: the poles
are folded onto the hemisphere of their principal axis before the Fisher (1953)
mean and its A95 are taken. An offset of this global mean pole from the spin
axis beyond its A95 is common to all plates and points to the reference frame,
to true polar wander or to a non-dipole field. Two numbers quantify how much of
the misfit it explains: the median paleolatitude misfit of the window as
modelled, and with the global mean pole taken as the spin axis. For every
plate with at least two poles in the window the median difference between
modelled and observed absolute paleolatitude is given in both versions; what
remains after the correction, where it exceeds the A95 of the plate's poles
plus that of the global mean pole, belongs to the plate itself.

**Hemisphere of each plate.** Poles of unknown polarity constrain the absolute
paleolatitude only, so a model chooses the hemisphere of every block, and this
choice is where published deep-time models differ most. The signed latitude of
a reference point of each plate (the mean of its sampling sites) is tabulated
for every window with poles, together with the absolute paleolatitude that
these poles give for the same point. Where the model has the point in opposite
hemispheres in two successive data windows, both more than 10° from the
equator, the switch is listed with the latitudinal speed that the crossing
requires according to the poles and with the latitudinal travel that the same
hemisphere would have saved.

The lists of unsupported subduction and of collisions show where the model
implies a rock record and none is found in the compilations. They do not enter
the quality factor because an unpreserved or unsampled record is weak evidence
against a reconstruction. The global mean pole and the hemispheres do not
enter it because the paleolatitude criterion already scores the same poles.

## Quality factor

Criteria are ranked; rank 1 matters most. With K scored criteria in rank
order, the k-th receives the rank-order-centroid weight
w_k = (1/K) Σ_{j=k..K} 1/j, and criteria of equal rank share the mean of
their weights. An explicit weight in the configuration replaces the rank
weight.

For a window of width W (10 Myr) centred on t, S_c(t) is the mean score of
criterion c over the evaluated times in the window, weighted by the evidence
counts for the data criteria. The quality factor is

    Q(t) = Σ_c w_c e_c(t) S_c(t) / Σ_c w_c e_c(t)

where the evidence factor e_c is 1 for model-only criteria and
N / (N + N_half) for data criteria, with N the number of clusters in the
window and N_half = 5. A data criterion without observations in a window drops
out of Q there. `coverage` is Σ w_c e_c / Σ w_c, the share of the total weight
in use. Q_internal and Q_data are the same mean over the model-only and the
data criteria.

## Issues and episodes

Every criterion attributes its lost score to issues, such that the losses of
all its issues at one time add up to 1 - score. Boundary issues are grouped by
boundary feature and plate pair, speed issues by plate, data issues by cluster.
Multiplying by w_c e_c / Σ w e gives `qloss`, the share of 1 - Q that the issue
accounts for.

Issues of one criterion that share a plate pair and region and follow each
other within one window width are merged into an episode. Episodes are ranked
by `qloss` integrated over time; the report gives each episode's share of all
quality lost by the model.

## References

Boucot, A.J., Chen, X. & Scotese, C.R. (2013). *Phanerozoic Paleoclimate: An Atlas of Lithologic Indicators of Climate*. SEPM Concepts in Sedimentology and Paleontology 11.

Cao, X., Collins, A.S., Pisarevsky, S., Flament, N., Li, S., Hasterok, D. & Müller, R.D. (2024). Earth's tectonic and plate boundary evolution over 1.8 billion years. *Geoscience Frontiers* 15, 101922. https://doi.org/10.1016/j.gsf.2024.101922

Cohen, K.M., Finney, S.C., Gibbard, P.L. & Fan, J.-X. (2013, updated). The ICS International Chronostratigraphic Chart. *Episodes* 36, 199-204.

Fisher, R.A. (1953). Dispersion on a sphere. *Proceedings of the Royal Society of London A* 217, 295-305. https://doi.org/10.1098/rspa.1953.0064

Furnes, H., de Wit, M. & Dilek, Y. (2014). Four billion years of ophiolites reveal secular trends in oceanic crust formation. *Geoscience Frontiers* 5, 571-603.

Van der Voo, R. (1990). The reliability of paleomagnetic data. *Tectonophysics* 184, 1-9.

Wu, Y., Fang, X. & Ji, J. (2023). A global zircon U-Th-Pb geochronological database. *Earth System Science Data* 15, 5171-5181. https://doi.org/10.5194/essd-15-5171-2023

Zahirovic, S., Müller, R.D., Seton, M. & Flament, N. (2015). Tectonic speed limits from plate kinematic reconstructions. *Earth and Planetary Science Letters* 418, 40-52. https://doi.org/10.1016/j.epsl.2015.02.037
