"""Plate boundaries as lists of sections, and the differences between two models.

A topological plate polygon is an ordered, closed list of sections, each a
reference to a line feature by its feature ID. Models that descend from one
another share feature IDs, so the two lists of a plate can be aligned like two
versions of a text. Every stretch in which they differ is a hunk: the sections
the base has there and the sections the donor has there.

This is a way of seeing how two models differ. It is not how a package is
transplanted (see `insert`): the hunks of a donor that was built on another
release of the base, or edited elsewhere, are tied to one another through the
sections they share, and following those ties takes in most of the globe.
"""
from __future__ import annotations

import collections
import difflib

import pygplates

_POLYGON = pygplates.FeatureType.gpml_topological_closed_plate_boundary
FAR_PAST = 1.0e9


def _begin_end(feature):
    begin, end = feature.get_valid_time()
    return (FAR_PAST if begin > 1e8 else float(begin)), (-FAR_PAST if end < -1e8 else float(end))


class Polygon(collections.namedtuple("Polygon", "feature plate begin end sections")):
    """A topological polygon: `sections` is a tuple of feature IDs in boundary order."""

    def valid_at(self, t):
        return self.begin >= t >= self.end


class Topology:
    """The features of a topological model, indexed by feature ID, with its plate polygons."""

    def __init__(self, paths):
        self.features = [f for p in paths for f in pygplates.FeatureCollection(str(p))]
        self.by_id = {f.get_feature_id().get_string(): f for f in self.features}
        self.polygons = []
        for f in self.features:
            if f.get_feature_type() != _POLYGON:
                continue
            geom = f.get_topological_geometry()
            if geom is None:
                continue
            begin, end = _begin_end(f)
            ids = tuple(s.get_property_delegate().get_feature_id().get_string() for s in geom.get_boundary_sections())
            self.polygons.append(Polygon(f, f.get_reconstruction_plate_id(), begin, end, ids))

    def at(self, t):
        """{plate ID: [Polygon, ...]} of the polygons valid at `t` (more than one where a plate is in pieces)."""
        out = collections.defaultdict(list)
        for p in self.polygons:
            if p.valid_at(t):
                out[p.plate].append(p)
        return out

    def label(self, fid):
        f = self.by_id.get(fid)
        if f is None:
            return "?"
        return f"{f.get_feature_type().get_name()[:10]}:{(f.get_name() or '-')[:30]}:{f.get_reconstruction_plate_id()}"


Hunk = collections.namedtuple("Hunk", "plate out into before after")
Hunk.__doc__ = """A stretch of a plate boundary that differs: `out` are the base sections, `into` the donor sections,
`before` and `after` the sections both lists share on either side (None where the whole boundary differs)."""


def _rotate(seq, start):
    i = seq.index(start)
    return seq[i:] + seq[:i]


def hunks(plate, base_sections, donor_sections):
    """The hunks between two closed section lists of one plate."""
    b, d = list(base_sections), list(donor_sections)
    shared = set(d)
    common = [s for s in b if s in shared]
    if not common:
        return [Hunk(plate, tuple(b), tuple(d), None, None)]
    b, d = _rotate(b, common[0]), _rotate(d, common[0])          # both lists now start at a shared section
    out = []
    for tag, i1, i2, j1, j2 in difflib.SequenceMatcher(None, b, d, autojunk=False).get_opcodes():
        if tag != "equal":
            out.append(Hunk(plate, tuple(b[i1:i2]), tuple(d[j1:j2]), b[i1 - 1], b[i2 % len(b)]))
    return out


def differences(base, donor, t):
    """Compare two topologies at time `t`.

    Returns (hunks, only_base, only_donor, pieces): the hunks of the plates that have one polygon in each
    model, the plates that only one of them has, and the plates that are in several pieces in either."""
    b, d = base.at(t), donor.at(t)
    found, pieces = [], []
    for plate in sorted(set(b) & set(d)):
        if len(b[plate]) != 1 or len(d[plate]) != 1:
            pieces.append(plate)
            continue
        found.extend(hunks(plate, b[plate][0].sections, d[plate][0].sections))
    return found, sorted(set(b) - set(d)), sorted(set(d) - set(b)), pieces
