"""plateqc - quality control of GPlates plate models.

Scores a topological plate model against ranked, time-dependent criteria
(internal topological and kinematic consistency, tectonic speed limits,
paleomagnetic paleolatitudes, the magmatic-arc record and metamorphic thermobaric
gradients), combines them into a moving-window quality factor and writes a
report that lists the largest shortcomings by time, plate and region.
"""
__version__ = "0.1.0"
