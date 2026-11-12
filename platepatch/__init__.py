"""platepatch: changes to a plate model as patches that can be checked.

A plate model of the EarthByte lineage is a tree of relative rotations and a
set of plate boundaries. A patch takes a named group of plates, with their
rotations and boundaries, from a donor model into a base model, and refuses to
do so if anything outside that group would move.
"""
__version__ = "0.1.0"
