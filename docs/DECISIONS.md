# Design decisions

Decisions that shape the workflow, with the reason for each. A decision is
changed here first and in the code second.

1. **Scores are fractions of what is consistent.** Each criterion reports the
   share of boundary length, plate area or independent data that passes its
   test, with a linear ramp between a tolerated and a failing value. Scores of
   different criteria are then comparable and every threshold has a physical
   unit.

2. **Each issue carries the quality it costs.** The losses of a criterion's
   issues add up to 1 - score, and after weighting to 1 - Q. The ranking of
   shortcomings in the report follows from this and needs no separate
   severity scale.

3. **Ranks, not hand-set weights.** Criteria are ranked and receive
   rank-order-centroid weights. Internal consistency ranks first because a
   model that is not self-consistent cannot be tested meaningfully against
   data; paleolatitude ranks second as the most direct quantitative
   observation of plate position; proxies with ambiguous tectonic meaning
   rank last.

4. **Evidence weighting.** Data criteria are weighted by N / (N + 5), N being
   the number of independent data in the window. Sparse deep-time data
   therefore neither inflate nor depress Q, and `coverage` shows how well a
   window is constrained.

5. **Absence of a record is not scored.** Subduction zones without arc rocks
   and collisions without metamorphic rocks are listed as diagnostics. The
   compilations are too uneven in space and time for a missing record to count
   against a model.

6. **Frame-dependent criteria are gated.** Net rotation and trench migration
   are scored only for models in a mantle reference frame; in a paleomagnetic
   frame they contain true polar wander and arbitrary longitude.

7. **Paleolatitude, not pole position.** Paleolatitude is unaffected by local
   vertical-axis rotations, so poles from mobile belts can be used. Either
   polarity is accepted because the hemisphere is ambiguous in deep time.

8. **Plate IDs come from the model under test.** Data are partitioned with the
   model's own static polygons; plate IDs stored in a data file belong to the
   model the file was built for. Whether a datum can be reconstructed is
   decided by the rotation model, not by the appearance age of its polygon,
   because several models start their continental polygons at the oldest time
   of an earlier model version. Where static polygons of different plates
   overlap, a fixed rule chooses the plate (one with a rotation at the age of
   the datum, then the smallest polygon, then the lowest plate ID), so that a
   run gives the same result on every machine.

9. **Arc affinity is selected geochemically.** The I-type, magnesian
   compilation contains large-igneous-province and rift rocks. Intermediate to
   felsic composition with a pronounced negative Nb anomaly isolates arc
   magmatism; samples without Nb data are left out.

10. **Distance tests are expressed relative to a reference level** measured
    for 0-20 Ma, because part of the rock record lies far from trenches even
    for a correct reconstruction.

11. **Data are judged at their best-fitting time within their age range**, so
    that age uncertainty is never counted against the model.

12. **Declustering by equal-area cell, plate and time step**, so that densely
    sampled regions do not dominate a score.

13. **Figures are made with matplotlib.** The lettering of every figure can
    then be checked by the script itself for overlap, clipping and minimum
    size. Maps are point renderings of the boundary samples and of the
    continental grid nodes on a Mollweide projection, which avoids polygon
    wrapping at the dateline.

14. **Few output files.** A run writes about three dozen files into one folder,
    staged and moved into place when complete; an earlier run of the same
    name is moved to `results/to_delete/`.

15. **Continuity is judged on what changes between plates.** The change of
    plate velocity between successive stages contains a part shared by all
    plates, the change of net rotation. It belongs to the reference frame and
    is removed before scoring, so the criterion is the same in every frame and
    is not gated; the frame jump is reported next to it. A change between two
    plates of similar size cannot be attributed to either and is shared.

16. **Step-wise quantities are sampled completely.** Velocity jumps occur at
    the times of the rotation table, which a coarse run would hit or miss
    depending on its step. Every stage boundary within half a step of an
    evaluated time is tested and the deficits are averaged, so the score of a
    5 Myr run equals that of a 1 Myr run.

17. **Latitude belts are one-sided and hold in every climate state.** Only
    lithologies whose latitudinal limit is the same in icehouse and hothouse
    intervals are scored, each against the one limit that is stable:
    evaporites, calcretes, bauxites and laterites against a poleward limit,
    glacial deposits against an equatorward limit. Lithologies whose range
    moves with climate (coals, kaolinites, thermophilic biota) are left out.

18. **Data dated by an interval are spread over it.** A datum that carries a
    stratigraphic interval is judged at its best-fitting time (decision 11)
    and counted at every evaluated time of the interval with the weight
    1/(number of times). Its evidence then neither piles up at the middle of
    the interval nor leaves the rest of it empty.

19. **Poles are scored once.** The global mean pole, the plate-specific
    residuals and the hemisphere table are built from the poles that the
    paleolatitude criterion already scores; they explain its result and stay
    outside the quality factor. The share of a single plate is expressed in
    paleolatitude, in keeping with decision 7; the offset of a plate's mean
    pole is given as well but includes local rotations.

20. **Polarity is never assumed.** Poles enter the global mean pole as axes:
    they are folded onto the hemisphere of their principal axis before
    averaging. The hemisphere a model chooses for a plate cannot be tested with
    poles of unknown polarity; it is tabulated, and changes of hemisphere are
    listed with the motion they imply.

21. **A small dataset may be a criterion, at its own weight.** The ophiolite
    table has 40 entries. The evidence factor (decision 4) keeps a criterion
    with one or two data in a window close to silent, so it can be scored
    without distorting Q, and a fuller catalogue raises its weight without any
    change to the code.

22. **One code path for models with and without plate boundaries.** A
    rotation-only model is sampled on the same grid; its nodes take plate ID
    and velocity from the rigid polygons. A criterion declares whether it needs
    plate boundaries (`needs: topology`) and is left out where there are none,
    instead of being scored as failed or as passed.

23. **Q is compared between like evaluations only.** The quality factor of a
    model is a mean over the criteria that could be evaluated. Comparing a
    rotation-only model with a topological one requires evaluating both with
    the same set (`topologies: false`), or comparing criterion by criterion.

24. **Overlap of rigid blocks is judged by depth, not by area.** Closing an
    ocean between present-day polygons makes their stretched margins overlap
    by up to 8% of the continental area in models that fit the continents
    correctly. What separates a fit from an error is how deep one block
    reaches into the other, so the tolerance is a distance (150 km) and the
    score is the share of continental area free of deep overlap.

25. **The paleomagnetic frame of a mantle-frame model is supplied, not
    derived.** Latitudes relative to the spin axis come from an anchor plate
    in the model's rotation file or from the rotation file of the companion
    model with the same relative motions. plateqc does not estimate true polar
    wander itself; the global mean pole shows what is left.

26. **The mosaic as a whole is described, not scored.** Plate count, plate
    sizes, boundary lengths and the balance of crust produced and consumed
    have no agreed limits in deep time. They are tabulated against their
    present-day values so that a departure is seen, and they stay outside Q.

27. **Provinces are compared with their own hot spot.** A test against the
    nearest hot spot needs no attribution, but with 68 hot spots on the globe
    the nearest one is often the wrong one and a displaced frame still finds a
    neighbour. The attribution is a short table in the repository
    (`config/hotspot_provinces.csv`), restricted to chains with radiometric
    ages and provinces with an undisputed source, so that a misfit points at
    the model and not at the table. For the same reason volcanism whose
    position was not set by a plate moving over a plume alone stays out: the
    Ninetyeast Ridge, which follows a fracture zone, and the Emperor
    seamounts, which record the motion of the Hawaiian plume.

28. **Hot spots stand at their present position, with an allowance for their
    motion.** Plumes are not stationary, and a correct mantle frame does not
    put every province back on the present position of its hot spot. A
    moving-hot-spot frame would account for this, but it needs a mantle-flow
    model that is itself computed from a plate model, and the test would lose
    its independence. Instead the distance a hot spot may have moved
    (0.5 cm/yr times the age) is taken off before a misfit is judged. The
    rate was fixed by measurement: it is the largest allowance at which a
    mantle frame and a paleomagnetic frame of the same plate motions remain
    clearly apart (docs/VALIDATION.md).

29. **The tomography test takes its yardstick from the model.** The anomaly
    beneath the trenches means nothing by itself. Turning the model about the
    spin axis yields copies with the same trenches at the wrong longitude, and
    the model is placed among them. No threshold has to be chosen, and a
    different tomography model can be used without recalibration.

30. **The tomography test is a diagnostic.** It gives one number for a model,
    separates a mantle frame from a paleomagnetic one by about one standard
    deviation, and is blind to errors of a few degrees. That is enough to
    expose a frame that is far off, and too little to carry weight in Q.

31. **A test that cannot tell a right frame from a wrong one is left out.**
    Each candidate was measured on Muller2025 and Cao2024, the same plate
    motions in a mantle and in a paleomagnetic frame. Large igneous provinces
    against slow lowermost mantle scored the paleomagnetic frame higher, so
    that test was not built (docs/VALIDATION.md).

32. **The spreading record is tested with conjugate isochrons.** Two isochrons
    of one age from the two flanks of a ridge must meet when reconstructed to
    that age. The test needs no plate boundaries and no reference frame, and
    it is made at the exact age of the isochron instead of the nearest
    evaluated time. It uses the plate IDs stored with the isochrons, so it is
    switched on only for models known to use those IDs.

33. **Carbonate platforms join the lithology criterion as a class.** They are
    one more rock type with a latitude belt, so they share the treatment of
    age intervals, the declustering and the reference level of that criterion
    instead of forming a criterion of their own.

34. **Slab pull is described, not scored.** The share of trench length whose
    subducting plate moves towards the trench is nearly the same in a mantle
    frame and in a paleomagnetic frame of the same plate motions, and a torque
    balance would need slab ages and mantle properties that a plate model does
    not carry.

35. **Runs are compared on what they share.** A comparison keeps the criteria
    scored in every run and the times evaluated in every run, derives the
    weights of that set from the ranks, and recomputes the quality factor from
    the stored scores. It never mixes a quality factor that rests on 16
    criteria with one that rests on 5.

36. **Detrital zircons are not used yet.** Linking a detrital age spectrum to
    a tectonic setting needs the depositional age of each sample. The zircon
    compilation at hand gives one age per grain and no depositional age, so no
    test was built on it.

37. **Detrital zircons are used through the category that points to a plate
    boundary.** Sediments rich in zircons of their own age were deposited near
    an arc, and that category is 66% within 500 km of a trench for the last
    100 Myr against 15% for the extensional one. Only this category is scored,
    against the nearest subduction zone; the other two do not single out a
    boundary type. This replaces decision 36: the databases of Puetz et al.
    (2024) carry the stratigraphic ages that the test needs.

38. **The ophiolite catalogue is kept in the repository.** It is built from one
    published table, with positions and the reading of the tectonic setting
    added here and explained in the header of the file, so that every entry
    can be checked and corrected. Ophiolites that did not form above a
    subduction zone are listed and not used.

39. **Latitude misfits are shown with their sign.** A paleomagnetic pole or a
    lithology constrains the distance from the equator, so the criteria score
    an unsigned misfit. A person correcting a model needs the direction, which
    follows from the hemisphere in which the model has the plate: too far
    north or too far south. The summary figures, the videos and the
    recommendations of the two latitude criteria use this signed offset; the
    scores are unchanged.

40. **Recommendations are the episodes, turned into instructions.** One line
    per episode in the order of its cost, with the evidence stated, and a few
    lines from the diagnostics of the model as a whole. No second scoring
    scheme decides what is recommended, so the list cannot disagree with the
    report it opens.

41. **A video run writes one file per criterion.** Frames are drawn into one
    temporary file per worker and streamed into the encoder; they are not kept.
    Thousands of image files would be slow to handle and are mistaken for
    malicious activity by some endpoint protection software. The encoder
    places every image on a canvas of fixed size, derived from the map width:
    the size of a drawn image depends on its labels, and a video cannot change
    size between frames.

42. **The frame of a model is a function of age.** A hybrid model, tied to hot
    spots for its youngest part and to paleomagnetic poles before, is neither
    a mantle-frame nor a paleomagnetic model, and declaring it as either
    judges half of it by the wrong standard. `frame_intervals` in the model
    file gives the frame by age; a criterion bound to a frame is scored at the
    times of that frame, and its scores and issues at other times are dropped
    (its other metrics are kept). The latitude criteria are not restricted:
    such a model presents its hot-spot interval as paleogeography too, so its
    latitudes are tested there, and the global mean pole reports the offset
    of the frame from the spin axis.

43. **An overlap of the polygon file is not an error of the model.** Several
    polygon sets hold blocks that overlap at the present day, where nothing
    has been reconstructed. A pair of plates that overlaps today is charged
    for overlap only once the two have moved relative to each other; as long
    as their relative position is that of today the overlap is the same
    geometry as in the file. The test is made per pair and per time, so a
    block that sits inside another today and collides with it elsewhere in
    the past is still found.

44. **Driving forces are tested by direction, not by magnitude.** The torque
    balance of Clennett et al. (2023) has two free scales, the strength of
    slab pull and the drag coefficient, and with one value for all plates the
    present-day plates themselves do not balance: the pull that suits the
    Pacific plate is six times the one that suits the Cocos plate. The
    smallest residual over all strengths, sin θ, keeps what the balance says
    about a reconstruction (where the trenches are, which plate goes down,
    which way the plate moves) and drops what nobody knows for the past.
    Plates are weighted by trench length, the amount of slab whose pull is or
    is not honoured. The criterion is bound to a mantle frame, because drag
    is motion relative to the mantle, and has rank 3 beside the speed limits:
    both are rules that plate motions obey, not observations.

45. **Driving forces are not tested in models without plate boundaries.** The
    test needs trenches and their polarity. A kinematic substitute, flagging
    continental blocks that nearly collide and then separate, was measured
    and set aside: it cannot tell whether a subduction zone lay between the
    blocks, and it is not worth its calibration.

46. **The driving forces find contradictions; they are not a target.** A
    paleomagnetic pole is an observation that a good model matches within
    its uncertainty. The torque balance is not: slab pull is one force among
    several, its strength differs from plate to plate, and a model that was
    tuned until every plate followed its slabs would be fitted to an
    assumption. What the balance can show beyond doubt is a plate that moves
    away from the trenches at which it subducts for millions of years. The
    report therefore lists these plates, and a model is improved by looking
    at the entries, not by raising the score of the criterion. The criterion
    itself keeps its grading and its place in Q: it describes how a model
    stands against the forces as a whole, the list says where to look.

47. **A plate is listed only if it moves against its slabs with and without
    net rotation.** A mantle frame is the result of an optimisation over the
    plate boundaries of the model and has an uncertainty of its own; a
    contradiction that appeared in one frame and vanished in another would
    say more about the frame than about the plate. The angle after removal
    of the net rotation depends on relative plate motions and plate
    boundaries alone, so it is the same for every absolute frame of one
    model, and it is available for a model in a paleomagnetic frame. The
    list requires it everywhere and requires the angle in the frame of the
    model in addition where that frame is a mantle frame. The thresholds,
    2,000 km of trench and 10 Myr, were set after measuring what they select
    (docs/VALIDATION.md).

48. **One tomography model.** The slab tests read REVEAL (Thrastarson et al.,
    2024) and nothing else. No other global model resolves slabs in the lower
    mantle as well, so a second one would not be a check of equal standing:
    where the two differed, the difference would be the coarser model. The
    code reads any model given as depth slices (decision 29), which is for a
    successor of REVEAL, not for a vote.

49. **A boundary has the kind of the section its plate polygon is built from.**
    Type, name, feature ID and polarity of a boundary point are read from the
    section of the polygon. Where that section is a topological line, pyGPlates
    reports the piece of the line the point lies on as the boundary feature,
    often an unclassified point; read from the piece, a trench or a ridge drawn
    as a topological line through points would count as no trench and no
    ridge, and the criteria that need trenches (arc magmatism, arc zircon,
    trench migration, driving forces, slabs) would not see it. For a trench
    that is a topological line the overriding plate is taken from pyGPlates
    (`get_overriding_and_subducting_plates`) and looked up on either side of
    the point, because a piece of such a line can run against the direction the
    line is stored in. What is at stake, measured: read from the pieces,
    Muller2025 would lack 10,042 of its 70,598 km of trench at 80 Ma and 6,129
    of 71,030 km at 20 Ma, Corcho2026 1,908 of 70,212 km at 80 Ma and 9,577 of
    79,438 km at 20 Ma (at 150 Ma neither would lack any), and a model whose
    arcs are drawn as topological lines would be scored as if it had no
    subduction there.

50. **A pair of isochrons is an observation only if one of them lies on floor
    of its own age today.** The isochron set is the input of an age-grid
    workflow and holds lines for plates and basins since subducted (the
    Farallon, Izanagi and Phoenix flanks, the back-arc basins of the Tethys,
    the Proto South China Sea); only some are named synthetic. A pair made
    of two such lines is met at 0 km by the models of the family it was
    drawn in and missed by a model that moves those plates otherwise, so it
    rewarded agreement with one reconstruction and not with the seafloor:
    nine such pairs (western Tethys back-arc basin, 110-90 Ma; western
    Meso-Tethys, 180-150 Ma) lowered a model with a revised Tethys from 0.980
    to 0.907 in this criterion. A name cannot sort them ('Conjugate of ...'
    is also the name of preserved conjugates). Each isochron is tested
    against the present-day age grid of Zahirovic et al. (2022): observed if
    at least half of its points lie on ocean floor and the median age
    difference is within 10 Myr; a tolerance of 5, 10 or 20 Myr keeps 372,
    382 or 386 of the 444 pairs of the Muller2025 family. With one side
    observed a pair is kept: it tests the spreading recorded on the preserved
    flank. Measured on the benchmark runs of 0.9.4: Cao2024, Merdith2021,
    Muller2022 and Muller2025 keep 382 of 444 pairs, mean score of the pairs
    0.976 -> 0.988; Corcho2026 412 of 511, 0.976 -> 0.992; the pairs left out
    scored 0.90-0.91. The order of the models in this criterion does not
    change.

51. **Continental crust is tested against the plate it lies in.** Plate IDs
    of continental polygons and of plate polygons are separate in every
    model, and nothing else in the criteria ties them together: a block can
    ride through another plate's polygon at any speed. The speed is read
    over the stages before and after each time and the smaller one counts,
    because a topology slice that begins at a time hands blocks to the plate
    they move with from then on; read over the older stage alone, Cao2024
    scored 0.985 at 300 Ma (Mongolian blocks inside plate 701) and 1.000 with
    both stages. Measured on the benchmark models with 20-Myr steps: Cao2024
    0.9978, Muller2025 0.9978, Zahirovic2022 0.9975, Corcho2026 0.9973
    (0-400 Ma), Tomopac2 0.9959 (0-240 Ma), Domeier2014 0.9994 (260-400 Ma),
    Li2023 1.0000 (560-1960 Ma); a typical case is India inside the polygon of
    plate 801 at 40 Ma (2.6 cm/yr). A model whose Cimmerian
    blocks ride inside a fast Tethyan plate scores 0.972 at 250 Ma.

52. **The overlap of narrow blocks is left to the depth rule.** A block
    narrower than twice the tolerated depth (300 km) can lie wholly on
    another continent without a deep overlap. Measured as the share of each
    block lying on another plate's continental crust, after removing overlaps
    the polygon file already has today: the benchmark models hold 14-17
    blocks per age with half or more of their area on another continent at
    shallow depth, about six per age in the Cenozoic, nearly all small blocks
    of closed rifts and back-arc basins drawn with their stretched crust.
    A block lying on another continent where it should not is not set apart
    from these by geometry; it is found by the motion of the block against
    the plate it lies in (decision 51).

53. **A boundary that begins at the time scored is read over its own
    stage.** Velocities are stage velocities over
    [t + 1 Myr, t]. A model built in time slices draws the boundary lines and
    plate polygons of a slice for the motion from its oldest time onward, so
    at that time the lines of the new slice are scored with the last stage
    of the slice before: a transform that is still through its whole life
    can show the full motion of the earlier regime there. Measured on a
    Carboniferous slice boundary at 320 Ma: two transforms at 12-13 cm/yr
    across at 320 Ma and below 1 cm/yr at 315 Ma. With
    `sampling.stage_at_slice_start: own` a boundary line or plate polygon
    that does not exist one stage before the time scored is read over the
    stage that begins there, [t, t - 1 Myr]; every other feature keeps the
    stage that ends there, so a model with one topology through time is not
    changed at all. `own` is the default from 0.9.8; `before` reads every
    feature over the stage that ends at the time scored, the convention of
    pygplates and of plateqc up to 0.9.7.

54. **Every boundary can be read over the stage that begins at the time
    scored (option `after`); the default is `own`.** The plate boundaries resolved
    at t are those whose lives hold t. A feature's life runs from its oldest
    time onward, so every one of them exists through the stage that begins
    at t, [t, t - 1 Myr], while those new at t do not exist in the stage that
    ends there. `own` (decision 53) mends that for a line or polygon whose
    own life begins at t. It does not reach a line that lives through t and
    becomes a plate boundary there because the plate polygons that list it
    begin at t, and it reads the plates of one snapshot over two different
    stages. With `sampling.stage_at_slice_start: after` every feature is read
    over [t, t - 1 Myr] at every time but the present, where the stage that
    ends there is the only one. Between the times at which a model's
    rotations change, the two stages carry the same motion and the choice
    changes nothing; at those times it decides whether the configuration is
    scored with the motion it was drawn for, provided the model makes its
    changes at whole ages.
    Measured on two models at steps of 1 Myr, the settings run alike
    (`results/pilot_stage/`): Corcho2026 at 300-340 Ma, whose lines and
    rotations change at whole ages, scores 0.94541 with `before`, 0.94593
    with `own` and 0.94614 with `after`; Muller2025 at 40-80 Ma, whose lines
    change at chron ages just below a whole age and which carries plate
    polygons that live one million years, scores 0.97707, 0.97735 and
    0.97689. `after` pairs the stage that holds such a change with the
    configuration before it and is the wrong reading there; `own` gains in
    both and is the default. Resolving the boundaries in the middle of each stage would serve
    both ways of building a model, but published models tile the globe at
    whole ages only (Muller2025 leaves 12.7 % of the globe in no plate at
    55.5 Ma).

55. **The weights are the user's.** The default ranks and their
    rank-order-centroid weights (decision 3) are one defensible weighting, not
    the only one: a study of subduction may care more for the arc record than
    for paleolatitude, a study of climate the reverse. Ranks and weights can
    be set in the model file and on the command line (`--rank`, `--weight`),
    and `reweight` and `compare` recompute the quality factor of finished runs
    under another weighting from their stored scores, so that no run has to be
    made again to see how a conclusion depends on the weights. Under the
    default weights `reweight` reproduces the quality factor of a run exactly
    (Li2023, full_v0.9.8: largest difference 0).

56. **Detrital zircons from OneDZ, with Puetz et al. where OneDZ is silent.**
    OneDZ (Li et al., 2026) holds 2.55 million detrital zircon U-Pb analyses,
    against about one million in the workbooks of Puetz et al. (2024), but only
    about half of the samples of the latter lie within 5 km and 10 Myr of an
    OneDZ sample. The table of samples is therefore OneDZ plus the samples of
    Puetz et al. that it lacks: 4,028 samples enter the criterion against 1,696
    before, three times as many older than 541 Ma. OneDZ gives most ages only
    as best ages or isotope ages and many depositional ages only as unit names,
    so grains are dated and screened for discordance by fixed rules and unit
    names are read against the International Chronostratigraphic Chart
    (v2023/09); samples whose depositional interval exceeds 100 Myr are left
    out, since the lag of their grains is undefined. The tolerances of the
    criterion stand (88% of the convergent samples of 0-100 Ma lie within 1000
    km of a trench of Cao2024, 1% beyond 2000 km); the reference level, measured
    again as the mean raw score over 0-100 Ma, is 0.97.
