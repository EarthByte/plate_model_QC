"""plateqc - quality control of GPlates plate models.

Scores a topological plate model against ranked, time-dependent criteria
(internal topological and kinematic consistency, continuity of plate motion,
tectonic speed limits, paleomagnetic paleolatitudes, the magmatic-arc record,
metamorphic thermobaric gradients, climate-sensitive lithologies, ophiolites
and, for a mantle reference frame, hot-spot tracks), combines them into a
moving-window quality factor and writes a
report that lists the largest shortcomings by time, plate and region.
"""
__version__ = "0.10.0"
