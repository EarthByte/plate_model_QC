# Methods

`plateqc` evaluates a plate model at a sequence of reconstruction times: a
topological model with plate boundaries, or a model that consists of rotations
and continental polygons only. Each criterion returns a score between 0 and 1 at each time, where 1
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
A boundary can be drawn as a topological line, a line strung through points
or line pieces that ride on different plates. Its type, name and polarity are
then those of the line, not of the piece a point happens to lie on, and for a
trench the overriding plate is the one pyGPlates finds on either side of the
point (a piece of a topological line can run against the direction the line
is stored in).

*Global grid.* 20,000 nodes of a Fibonacci lattice, each representing the same
area (about 25,500 km²). Each node carries the plate that contains it, its
velocity, the number of plate polygons covering it, and whether it lies inside
a continental polygon reconstructed to t.

Velocities are stage velocities over [t + 1 Myr, t]; at the oldest time of the
model the stage [t, t - 1 Myr] is used. A boundary line or plate polygon whose
life begins at t (it does not exist at t + 1 Myr) is read over the stage that
begins there, [t, t - 1 Myr], the stage it was drawn for
(`sampling.stage_at_slice_start: own`, the default). With `before` every feature
is read over the stage that ends at t, the convention of pygplates; with `after`
every feature is read over [t, t - 1 Myr] at every time but the present.

*Models without plate boundaries.* For a rotation-only model the grid nodes
inside the reconstructed continental polygons carry the plate ID of their
polygon and the velocity of that plate; there are no boundary points. The
criteria that need plate boundaries (topology, boundary kinematics, crust on
its plate, boundary rates, arc magmatism, igneous zircon, detrital zircon, metamorphism,
ophiolites, net rotation, trench migration) are left out, and the quality factor is the weighted mean of
the remaining ones: continental overlap, kinematic continuity, paleolatitude, declination,
plate speed, climate-sensitive lithologies and, in a mantle frame, hot-spot
tracks. Seafloor spreading needs no plate boundaries either, but it needs the
oceanic plates of the model to carry the plate IDs of the isochron set, and
is switched on per model. A model that has plate
boundaries can be evaluated without them (`topologies: false`), which puts it
on the same footing as a rotation-only model.

*Paleomagnetic frame.* Paleolatitude and the lithology belts need latitudes
relative to the spin axis. A model in a paleomagnetic frame provides them
through an anchor plate of its own rotation file. A model in a mantle frame
names either such an anchor plate or the rotation file of the companion model
that shares its relative plate motions (`paleomag_rotation`); the plate IDs of
the data always come from the model under test. Where the two files do not
hold the same plates, `via_plate_id` names one plate (Africa, 701, in the
models of the EarthByte lineage) whose motion alone is taken from the
companion file, and every other plate keeps the motion relative to that plate
which the model under test gives it. The two ways agree to within 0.0001° for
Muller2022 and its companion Merdith2021.

## Criteria computed from the model alone

**Continental overlap (rank 1).** Rigid blocks of different plates cannot
occupy the same place. Present-day continental polygons include the stretched
crust of rifted margins, so conjugate margins overlap by design when an ocean
is closed, and such overlaps are shallow. Every grid node that lies inside the
continental polygons of more than one plate is therefore judged by its depth in
the overlap, the distance to the nearer edge: it scores 1 up to 150 km and 0
from 300 km. The criterion score is the share of the continental area free of
deep overlap. It applies to every model and is the internal-consistency test
of a model without plate boundaries.

Polygon files also contain overlaps of their own: a terrane drawn inside the
outline of its continent, or one block outlined twice under two plate IDs.
Two plates whose polygons overlap at the present day are therefore charged
only at the times at which they have moved relative to each other (by more
than 0.1°); while they lie as they lie today, their overlap is the one of the
file and says nothing about the reconstruction.

**Crust on its plate (rank 2).** A continental block that follows a rotation
of its own while it lies inside the polygon of another rigid plate moves
through that plate with no boundary between them. At every continental grid
node that lies inside exactly one rigid plate polygon (nodes in deforming
networks are left out) the speed of its continental block relative to that
plate is computed from the stage rotations of the two plates. It is read over
the stage before and the stage after the time, and the smaller of the two
counts: a topology slice that begins at that time assigns the block to a
plate whose motion it shares only from then on, and that is not motion of
the block through the plate. Where several blocks cover a node, the slowest
counts. Nodes within 100 km of the plate's outline are left out, because a
margin hanging over a boundary belongs to the polygon file. A node scores 1
up to 2 cm/yr and 0 from 10 cm/yr; the criterion score is the share of the
continental area that moves with its plate.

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
difference Δv contains a part common to all plates, the rotation ΔΩ that fits
Δv best in the least-squares sense (for nodes covering the whole sphere this is
the change of net rotation, 3/2 ⟨r × Δv⟩). It is a property of the reference
frame; it is removed and reported as the frame jump. The remaining change |Δv - ΔΩ × r| scores 1 up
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

A continental plate that stays above 15 cm/yr for more than 10 Myr is listed
in the report; Zahirovic et al. (2015) found such speeds only in short bursts.

**Boundary rates (rank 3).** Full spreading rate at diverging mid-ocean ridges
and boundary-normal convergence rate at converging subduction zones score 1 up
to 20 cm/yr and 0 from 30 cm/yr, weighted by boundary length.

**Net rotation (rank 4, mantle frames).** The net rotation of the lithosphere
is ω = 3/2 ⟨r × v⟩ over the grid. Its magnitude scores 1 up to 0.25°/Myr and 0
from 0.6°/Myr.

**Trench migration (rank 4, mantle frames).** The velocity of each trench point
normal to the trench, positive towards the overriding plate, scores 1 for
speeds up to 3 cm/yr and 0 from 10 cm/yr, weighted by trench length.

**Driving forces (rank 3, mantle frames).** Plate motions are prescribed in a
reconstruction; nothing makes them obey the forces that move plates. The
plate driving force consistency test of Clennett et al. (2023) balances, for
each plate, the torque of slab pull against the torque of mantle drag and
takes the residual as the measure of how implausible the motion is. The
criterion uses that balance in the form that needs no uncertain parameter.
The slab-pull torque of a plate is τ_SP = Σ r × n l over the trench points at
which the plate subducts, n being the horizontal normal of the trench towards
the overriding plate and l the length the point stands for; the pull per unit
length is taken as uniform. The mantle-drag torque is τ_MD = -Σ r × v over the
area of the plate, a resistance proportional and opposite to the motion
relative to the mantle. The residual of the balance, as a fraction of the
slab-pull torque, depends on the strength of the pull relative to the drag
(slab length and thickness, the share of the pull that reaches the plate, the
viscosity and thickness of the asthenosphere). At the strength that suits the
plate best it equals sin θ, where θ is the angle between τ_SP and -τ_MD, and
it cannot fall below 1 once θ exceeds 90°: the plate then moves against its
slabs, and no choice of parameters balances it. This smallest residual is the
misfit of the plate. It scores 1 up to 0.5 (θ = 30°) and 0 from 1 (θ ≥ 90°);
plates are weighted by the length of trench at which they subduct, and the
result is divided by the level of the last 20 Myr (0.83), because slab pull is
not the only force on a plate. The forces left out are the ones Clennett et
al. found to matter less or to be poorly known in the past: the lithospheric
thickening force needs seafloor age grids, and active mantle flow is not
known. A continent that approaches a trench and then turns away from it while
its plate is still attached to the slab is the case this criterion exists
for.

Net rotation, trench migration and driving forces describe motion relative to
the mantle. They enter the quality factor only for models whose reference
frame is declared as `mantle`; for other models they are computed and reported
as diagnostics. The same holds for the hot-spot tracks described below. These
four criteria are what a mantle frame is judged by in addition to everything
else: the first three ask whether the plate motions are geodynamically
plausible, the fourth whether the frame agrees with the volcanic record of
the mantle beneath.

A model may change its frame with age: several published models tie Africa to
hot spots for the Late Cretaceous and Cenozoic and to paleomagnetic poles
before. The model file states this with `frame_intervals`, and the three
criteria are then scored at the times at which the model is in a mantle frame
and at no other. Paleolatitude and the lithology belts are tested throughout
in the frame the model offers for latitudes; within a hot-spot interval the
global mean pole shows how far that frame departs from the spin axis.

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

**Declination (rank 3).** Source and selection: the poles of the paleolatitude
criterion. A pole also gives the direction of north at its sampling site. With
site and pole reconstructed at the age of the pole in the paleomagnetic frame
of the model, the declination misfit is the bearing of the model's spin axis
seen from the site, counted from the direction of the pole (the polarity that
fits the paleolatitude better): positive where the model predicts a
declination east of the observed one, which is a plate reconstructed
anticlockwise of where its sites put it. The uncertainty of a declination is
asin(sin A95 / cos λ_obs). Sites within 15° of the pole, in the model or by
their own pole, are left out, because a declination is not defined there. A
declination, unlike a paleolatitude, changes when a block rotates about a
local vertical axis, so single sites are not judged: sites are gathered in 2°
cells, and a plate is scored at a time step only if it has at least three
cells whose misfits agree (mean unit vector of the misfits at least 0.8 long).
Its mean misfit beyond the median uncertainty of its sites scores 1 up to 10°
and 0 from 40°. Scattered declinations are the mark of local rotations and
say nothing about the plate; a plate that fails is turned as a whole against
the north its sites record.

**Arc magmatism (rank 3).** Source: the whole-rock geochemistry compilation
distributed with Cao et al. (2024), restricted to rocks of arc affinity:
SiO2 ≥ 56 wt% and a measured Nb anomaly Nb/Nb* ≤ 0.5. Each sample is
reconstructed at every evaluated time within its age range (± 5 Myr) and its
distance to the nearest trench is measured, together with the side of the
trench it lies on. On the overriding plate the distance scores 1 up to 600 km
and 0 from 1500 km; on the subducting plate 1 up to 150 km and 0 from 600 km.
The best-fitting time within the age range counts. Clusters use 1° cells.

**Seafloor spreading (rank 3).** Source: the seafloor isochrons of the
EarthByte global model (Seton et al., 2020, in the release of Zahirovic et
al., 2022), each stored with the plate it lies on and with its conjugate
plate. An isochron marks seafloor of one age on one plate; its conjugate
formed at the same ridge at the same time on the plate across it. The two,
reconstructed to that age, must therefore coincide, in any reference frame
and whether or not the model has plate boundaries. For every age and pair of
plates that carry isochrons of each other, both lines are sampled every 0.5°
and reconstructed to their age, and the median distance from a point to the
nearest point of the other line is taken, measured both ways. A pair scores 1
up to 100 km and 0 from 500 km, and is assigned to the evaluated time nearest
to its age; the evidence count is the number of pairs. Isochrons older than
180 Ma and those constructed for subducted seafloor (named as synthetic in
the file) are not observations and are left out, and an isochron whose
conjugate has been subducted has no partner and is not tested. The file also
holds lines drawn for plates and basins since subducted that are not named
so. Every isochron is therefore tested against a present-day grid of
seafloor age (that of Zahirovic et al., 2022): it counts as observed where at
least half of its points lie on ocean floor and the median difference
between the age of that floor and its own age is within 10 Myr. A pair is an
observation if at least one of its two isochrons is observed; with one side
observed it tests the published spreading on the preserved flank, and with
neither it would only test the rotations the lines were drawn with. The plate IDs
stored with the isochrons are used, because the lines themselves are the
edges of the static polygons and cannot be assigned by position. The
criterion therefore applies to models that use these IDs for the oceanic
plates; it is switched off in the model files of the rotation-only models
provided here, where this has not been established. A model built from these
isochrons passes by construction, and the test then confirms that every
rotation of the spreading record was carried through.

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

Carbonate platforms are a fourth class of the same criterion. Source: the
active carbonate platforms of Zahirovic et al. (2022), 730 polygons from the
Cambrian to the Miocene, each with the time span in which the platform grew.
Platform carbonates accumulate in warm, shallow seas and should not lie
poleward of 45° (score 1 up to 45°, 0 from 60°). A platform is represented
by a point inside its polygon and treated like an occurrence of the atlas,
with its growth span in place of the stratigraphic interval.

**Hot-spot tracks (rank 4, mantle frames).** Source: the volcanic provinces of
Johansson et al. (2018), polygons of large igneous provinces and volcanic
chains with their eruption ages, as distributed with the GPlately-pyGMT
tutorials. A plume that rises from the deep mantle builds a flood basalt
province or an oceanic plateau where its head arrives, and an age-progressive
chain where a plate moves over its tail. In a frame fixed to the mantle a
province reconstructed to the age at which it erupted therefore lies near its
hot spot. The table `config/hotspot_provinces.csv` attributes the polygons to
14 hot spots through 34 keywords that occur in their names: Hawaii,
Louisville, Easter, Tristan da Cunha, Great Meteor, Samoa, Kerguelen, Réunion,
Galápagos, Marquesas, Iceland, Afar, Yellowstone and Marion, at the present
positions given by Whittaker et al. (2015). The table holds chains whose ages
rest on radiometric dates and provinces whose hot spot is not in dispute. It
leaves out chains with extrapolated or unsourced ages, provinces with a
disputed source, and polygons without an age, which the dataset stores with
age 0. It also leaves out volcanism whose position was not set by a plate
moving over a plume alone. The Ninetyeast Ridge follows a fracture zone, so
the plate boundary decided where its volcanism reached the surface. The
Emperor seamounts, the part of the Hawaiian-Emperor chain older than the bend
at 47 Ma, record the southward motion of the Hawaiian plume as much as the
motion of the Pacific plate (Tarduno et al., 2003); the column `max_age` of
the table ends the Hawaiian record at the bend.

Each polygon older than 1 Ma is reconstructed to its age in the frame of the
model, and the distance from the present position of its hot spot to the
polygon is measured; it is zero where the hot spot lies inside. Plumes are
not stationary, so a model in a correct mantle frame does not return every
province exactly to the present position of its hot spot. The distance that a
hot spot may have moved since the eruption, 0.5 cm/yr times the age, is
therefore taken off before the rest is judged. This rate is of the size of
the motion documented for the Louisville plume, which stayed within 3 to 5°
of its present latitude over 70 Myr (Koppers et al., 2012), and of the
motions computed for the Indo-Atlantic plumes (Doubrovine et al., 2012). For
what remains, a chain scores 1 up to 500 km and 0 from 1500 km, and a flood
basalt province or plateau scores 1 up to 1000 km and 0 from 2000 km, because
a plume head spreads to a radius of about 1000 km beneath the lithosphere
(Campbell & Griffiths, 1990). A chain segment of 60 Ma is thus tolerated up to
800 km from its hot spot and receives no credit from 1800 km. All polygons of
one hot spot, class and time step form one observation, so the evidence count
of a time step is the number of hot spots with dated volcanism of that age;
the record ends at 135 Ma. In a rotation-only model only the provinces on
continental crust can be reconstructed. That leaves flood basalts with their
wide tolerance, and the criterion then detects gross errors only.

**Igneous zircon (rank 5).** Source: igneous zircon U-Pb ages of Wu et al.
(2023), tested like arc magmatism.

**Metamorphism (rank 5).** Source: the thermobaric-gradient compilation
distributed with Cao et al. (2024). Low T/P rocks (< 375 °C/GPa) should lie
near a trench (score 1 up to 400 km, 0 from 1200 km); intermediate T/P rocks
(375-775 °C/GPa) near a convergent boundary, that is a subduction zone or any
boundary converging faster than 0.5 cm/yr (1 up to 500 km, 0 from 1500 km).
The age tolerance is ± 10 Myr.

**Detrital zircon (rank 5).** Source: OneDZ, the global detrital zircon
U-Pb database of Li et al. (2026; 2.55 million analyses), condensed to one row
per sample by `tools/build_detrital_zircon_samples_onedz.py`, together with the
samples of the databases of Puetz et al. (2024; accepted non-metamorphic cores,
`tools/build_detrital_zircon_samples.py`) that OneDZ does not hold, a sample
being held when an OneDZ sample lies within 5 km and its depositional age
within 10 Myr. From OneDZ a grain counts when it is a detrital core of a
sedimentary or metasedimentary rock, at most 20% discordant and at most 10%
reversely discordant; where the compilation gives the depositional age only by
the names of stratigraphic units, the interval of the International
Chronostratigraphic Chart (v2023/09) is used. A sediment deposited next
to an active arc contains many zircons that are little older than the
sediment itself; one deposited far from any arc does not. For every sample the
lag of a grain is its crystallisation age minus the estimated stratigraphic
age of the sample. Following Cawood et al. (2012) as applied by Jian et al.
(2022), a sample is extensional where the youngest 5% of its grains have a lag
above 150 Myr, convergent where it is not extensional and more than 30% of its
grains have a lag below 100 Myr, and collisional otherwise. The criterion uses
the convergent samples with at least 60 grains, the number from which the
category is stable, and a depositional interval of at most 100 Myr, and leaves
out modern sediments, which sample a whole
drainage basin. Each sample is reconstructed at the evaluated times within
its stratigraphic age range (± 5 Myr) and judged at the time that fits best.
It scores 1 up to 1000 km from the nearest subduction zone, which includes
retro-arc basins, and 0 from 2000 km. The extensional and collisional
categories are not scored: they do not single out one kind of plate boundary.

**Ophiolites (rank 5).** Source: `config/ophiolites.csv`, the Phanerozoic
ophiolites of Table 1 of Furnes et al. (2014) with their ages and suggested
tectonic settings, at the positions of the localities they are named after.
An ophiolite that formed above a subduction zone, in an arc, a forearc or a
backarc basin, lay close to a convergent boundary when it formed. The
criterion uses the 77 ophiolites whose suggested setting is of this kind and
leaves out those attributed to mid-ocean ridges, plumes, oceanic plateaus and
rifts, which formed away from trenches. At an evaluated time within its age
range (± 15 Myr) an ophiolite should lie near a convergent boundary: score 1
up to 500 km, 0 from 1500 km, the same reach as for intermediate T/P
metamorphism. With one or two ophiolites in a window the evidence factor
keeps the influence of the criterion on Q small.

**Reference level of the distance tests.** The rock record never samples one
tectonic setting only: even for a correct reconstruction a share of arc-type
rocks lies far from any trench (flat-slab and post-collisional magmatism). The
mean raw score of a distance test over 0-20 Ma, where plate boundaries are
known best, is therefore taken as the reference level r (0.83 for arc
magmatism, 0.75 for igneous zircon, 1.0 for metamorphism and ophiolites; for
detrital zircon 0.97, measured over 0-100 Ma), and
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

**Plate mosaic as a whole.** At every time the number of plates, the number
larger than 1% of the surface, the size of the largest plate, the continental
area, the lengths of ridges, trenches and transforms, and the area of crust
produced at ridges and consumed at trenches per year are recorded
(`global_budget` in `metrics.csv`) and summarised against their values at the
youngest time.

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

**Subducting plates and slab pull.** Slab pull is the largest force acting on
a plate, so in a frame fixed to the mantle a subducting plate should move
towards its trench. At every trench point the velocity of the subducting
plate towards the trench is the convergence rate plus the rate at which the
trench advances. The share of the trench length where this velocity is
positive is recorded at every time (`subducting_trenchward_pct`) and
summarised in the report. Where it is not positive, subduction takes place
because the overriding plate advances over a plate that stands still or
retreats. This is a kinematic statement about driving forces, not a torque
balance, and the values in a mantle frame and in a paleomagnetic frame of the
same plate motions are too close for it to be scored.

**Plates that move against their slabs.** The criterion Driving forces grades
how closely every plate follows the pull of its slabs. It is not a target to
be driven to 1: slab pull is one force among several, and a moderate angle
between pull and motion says little about a reconstruction. A plate that
moves away from the trenches at which it subducts is a different matter. Its
misfit is 1 whatever the strength of the pull, and one of five things holds:
the motion of the plate is wrong, a trench has the wrong polarity, a trench
is assigned to the wrong plate, the plate is in fact two plates with a
boundary the model lacks, or a force other than slab pull moves the plate,
which is plausible for a small plate caught between large ones and hard to
defend for a large one. These cases are listed. For every subducting plate
and time the angle θ of the criterion is formed twice: in the frame of the
model, and after the net rotation of the lithosphere has been subtracted from
all plate velocities. The second angle depends on the relative plate motions
and the plate boundaries alone. It is the same for a model in a mantle frame
and for its paleomagnetic twin, and it needs no decision about the absolute
frame. A plate counts as moving against its slabs at a time when θ exceeds
90° without net rotation and, where the model is in a mantle frame, in the
frame of the model as well, so that an entry does not hang on the choice of
frame. Times no further apart than the window of the quality factor form one
entry. An entry is listed when its times add up to at least 10 Myr and the
plate subducts along at least 2,000 km of trench (median over those times).
The list is ordered by trench length x duration and gives the area of the
plate, which tells how much plate those slabs would have to move. The
thresholds are set in `diagnostics.against_slab_pull`; `docs/VALIDATION.md`
shows what they select.

**Subduction zones against mantle tomography.** Slabs sink through the lower
mantle nearly vertically, at 1 to 1.5 cm/yr on average (van der Meer et al.,
2010; Butterworth et al., 2014), so the seismically fast material at depth z
marks where subduction took place a time z/v ago. The diagnostic uses the
S-velocity anomalies of the tomography model REVEAL (Thrastarson et al., 2024)
at nine depths from 650 to 2500 km, each depth slice divided by its
area-weighted RMS. A slice is compared with the trenches of all evaluated
times between z/(1.5 cm/yr) and z/(1.0 cm/yr). The anomaly is sampled 300 km
from each trench point on the overriding side, where a dipping slab enters the
lower mantle, and averaged with trench length as weight. The mean over the
nine depths is the statistic of the model. On its own it has no scale: fast
anomalies are not all slabs, and not every former trench has a slab left
beneath it. The scale comes from the model itself. The same trenches are
turned about the spin axis in steps of 10°, which keeps their lengths, shapes
and latitudes, and the statistic is computed again for each of the 35 turned
copies. The report gives the statistic of the model, the mean and standard
deviation of the copies, the distance z of the model from that mean in
standard deviations, the number of copies that fit better and the
best-fitting shift. A frame fixed to the mantle should fit better than nearly
all of its turned copies. The test reaches back 250 Myr, the age of the slabs
at 2500 km for the slowest sinking rate, and it recognises a frame displaced
in longitude by some tens of degrees, not by a few degrees. A model in a
paleomagnetic frame is put through the same test for comparison; such a frame
does not fix longitude and is not expected to pass.

The lists of unsupported subduction and of collisions show where the model
implies a rock record and none is found in the compilations. They do not enter
the quality factor because an unpreserved or unsampled record is weak evidence
against a reconstruction. The global mean pole and the hemispheres do not
enter it because the paleolatitude criterion already scores the same poles.
The tomography test does not enter it because it yields one number for the
whole model instead of a score through time, and resolves large errors only.

## Quality factor

Criteria are ranked; rank 1 matters most. With K scored criteria in rank
order, the k-th receives the rank-order-centroid weight
w_k = (1/K) Σ_{j=k..K} 1/j, and criteria of equal rank share the mean of
their weights. An explicit weight in the configuration replaces the rank
weight, and all weights in use are normalised to sum to 1.

The weights are a choice of the user, made with ranks or explicit weights in
the model file, on the command line (`--rank`, `--weight`), or afterwards for a
finished run (`reweight`) or a comparison (`compare --rank/--weight`), which
recompute Q from the stored scores without evaluating anything again. The
default ranks follow the reliability and directness of each test. Rank 1
(topology, continental overlap, boundary kinematics): a model that does not
tile the globe, stacks continents or moves plates against the type of their
boundaries is not self-consistent, and no comparison with data means much until
it is. Rank 2 (crust on its plate, kinematic continuity, paleolatitude): rigid
plates carry their crust and change velocity gradually, and paleolatitude is
the most direct quantitative observation of where a plate was. Rank 3
(declination, plate speed, boundary rates, driving forces, seafloor spreading,
arc magmatism): tests with sound physical or observational grounds whose limits
carry more latitude (speed limits, the force balance) or whose data are
sparser (declinations agreeing on one plate, preserved conjugate isochrons),
and the arc record, the most direct rock record of a subduction zone. Rank 4
(climate-sensitive lithologies, net rotation, trench migration, hot-spot
tracks): indirect or frame-dependent tests, in which latitude belts are broad,
hot spots move and net rotation depends on the oceans a model invents. Rank 5
(igneous zircons, metamorphism, detrital zircons, ophiolites): proxies whose
tectonic setting is inferred rather than observed. With the 16 criteria of a
full-plate model in a paleomagnetic frame, these ranks give rank 1 criteria
0.16 each and rank 5 criteria 0.01 each (table in `criteria.csv` of every run).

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

The quality factors of two models are comparable when they were evaluated
with the same criteria. A model without plate boundaries is scored on five
criteria, and its Q is set against that of a topological model only after the
latter has been evaluated with `topologies: false`; otherwise the scores of the
single criteria are compared.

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

Butterworth, N.P. et al. (2014). Geological, tomographic, kinematic and geodynamic constraints on the dynamics of sinking slabs. *Journal of Geodynamics* 73, 1-13.

Campbell, I.H. & Griffiths, R.W. (1990). Implications of mantle plume structure for the evolution of flood basalts. *Earth and Planetary Science Letters* 99, 79-93.

Doubrovine, P.V., Steinberger, B. & Torsvik, T.H. (2012). Absolute plate motions in a reference frame defined by moving hot spots in the Pacific, Atlantic, and Indian oceans. *Journal of Geophysical Research* 117, B09101.

Koppers, A.A.P. et al. (2012). Limited latitudinal mantle plume motion for the Louisville hotspot. *Nature Geoscience* 5, 911-917.

Jian, D., Williams, S.E., Yu, S. & Zhao, G. (2022). Quantifying the link between the detrital zircon record and tectonic settings. *Journal of Geophysical Research: Solid Earth* 127, e2022JB024606.

Johansson, L., Zahirovic, S. & Müller, R.D. (2018). The interplay between the eruption and weathering of Large Igneous Provinces and the deep-time carbon cycle. *Geophysical Research Letters* 45. https://doi.org/10.1029/2017GL076691

Puetz, S.J., Spencer, C.J., Condie, K.C. & Roberts, N.M.W. (2024). Enhanced U-Pb detrital zircon, Lu-Hf zircon, δ18O zircon, and Sm-Nd whole rock global databases. *Scientific Data* 11, 56.

Seton, M. et al. (2020). A global data set of present-day oceanic crustal age and seafloor spreading parameters. *Geochemistry, Geophysics, Geosystems* 21, e2020GC009214.

Tarduno, J.A. et al. (2003). The Emperor Seamounts: southward motion of the Hawaiian hotspot plume in Earth's mantle. *Science* 301, 1064-1069.

Thrastarson, S. et al. (2024). REVEAL: a global full-waveform inversion model. *Bulletin of the Seismological Society of America* 114, 1392-1406.

van der Meer, D.G., Spakman, W., van Hinsbergen, D.J.J., Amaru, M.L. & Torsvik, T.H. (2010). Towards absolute plate motions constrained by lower-mantle slab remnants. *Nature Geoscience* 3, 36-40.

Whittaker, J.M. et al. (2015). Long-term interaction between mid-ocean ridges and mantle plumes. *Nature Geoscience* 8, 479-483.

Li, K., Hu, X., Chai, R., Yang, J., Xue, W., Pan, Y., et al. (2026). OneDZ: a global detrital zircon database and implications for constructing giant geoscience database. *Earth System Science Data* 18, 3671-3696. https://doi.org/10.5194/essd-18-3671-2026

Li, Z.X. et al. (2008). Assembly, configuration, and break-up history of Rodinia: A synthesis. *Precambrian Research* 160, 179-210.

Merdith, A.S. et al. (2021). Extending full-plate tectonic models into deep time: Linking the Neoproterozoic and the Phanerozoic. *Earth-Science Reviews* 214, 103477. https://doi.org/10.1016/j.earscirev.2020.103477

Müller, R.D. et al. (2025). Plate model in a mantle reference frame based on Cao et al. (2024). https://doi.org/10.5281/zenodo.15233548

Müller, R.D. et al. (2022). A tectonic-rules-based mantle reference frame since 1 billion years ago: implications for supercontinent cycles and plate-mantle system evolution. *Solid Earth* 13, 1127-1159.

Scotese, C.R. & Wright, N. (2018). PALEOMAP Paleodigital Elevation Models (PaleoDEMS) for the Phanerozoic. https://doi.org/10.5281/zenodo.5460860

Torsvik, T.H. & Cocks, L.R.M. (2017). *Earth History and Palaeogeography*. Cambridge University Press.

Cao, X., Collins, A.S., Pisarevsky, S., Flament, N., Li, S., Hasterok, D. & Müller, R.D. (2024). Earth's tectonic and plate boundary evolution over 1.8 billion years. *Geoscience Frontiers* 15, 101922. https://doi.org/10.1016/j.gsf.2024.101922

Cohen, K.M., Finney, S.C., Gibbard, P.L. & Fan, J.-X. (2013, updated). The ICS International Chronostratigraphic Chart. *Episodes* 36, 199-204.

Cawood, P.A., Hawkesworth, C.J. & Dhuime, B. (2012). Detrital zircon record and tectonic setting. *Geology* 40, 875-878.

Clennett, E.J., Holt, A.F., Tetley, M.G., Becker, T.W. & Faccenna, C. (2023). Assessing plate reconstruction models using plate driving force consistency tests. *Scientific Reports* 13, 10191. https://doi.org/10.1038/s41598-023-37117-w

Fisher, R.A. (1953). Dispersion on a sphere. *Proceedings of the Royal Society of London A* 217, 295-305. https://doi.org/10.1098/rspa.1953.0064

Furnes, H., de Wit, M. & Dilek, Y. (2014). Four billion years of ophiolites reveal secular trends in oceanic crust formation. *Geoscience Frontiers* 5, 571-603.

Van der Voo, R. (1990). The reliability of paleomagnetic data. *Tectonophysics* 184, 1-9.

Wu, Y., Fang, X. & Ji, J. (2023). A global zircon U-Th-Pb geochronological database. *Earth System Science Data* 15, 5171-5181. https://doi.org/10.5194/essd-15-5171-2023

Zahirovic, S. et al. (2022). Subduction and carbonate platform interactions. *Geoscience Data Journal* 9, 371-383.

Zahirovic, S., Müller, R.D., Seton, M. & Flament, N. (2015). Tectonic speed limits from plate kinematic reconstructions. *Earth and Planetary Science Letters* 418, 40-52. https://doi.org/10.1016/j.epsl.2015.02.037
