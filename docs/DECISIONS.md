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
   of an earlier model version.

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

14. **Few output files.** A run writes about two dozen files into one folder,
    staged and moved into place when complete; an earlier run of the same
    name is moved to `results/to_delete/`.
