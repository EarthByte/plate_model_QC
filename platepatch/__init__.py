"""platepatch: changes to a plate model as patches that can be checked.

A plate model of the EarthByte lineage is a tree of relative rotations and a
set of plate boundaries. A patch takes a group of plates, with their rotations
and boundaries, from a donor model into a base model and leaves everything else
in the base as it is.

rotations   the plates that have to travel together, their sequences placed in
            the base, and the check that no other plate has moved; the frame
            turned; a plate made to ride with another; a motion run earlier
insert      the plates laid into the plate boundaries of the base at one age
patch       the same over a span of ages, written as time slices
merge       a boundary retired: one plate takes in another over a span of ages
reverse     a subduction zone reversed: the other plate goes down
splice      two models joined in time: the young one up to an age, the old one
            before it, with no plate jumping at the join
kinematics  boundary type and subduction polarity from the motion of the plates
topology    the section lists of two models compared
"""
__version__ = "0.4.0"
