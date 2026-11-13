"""Retire a plate boundary: one plate takes in another over a span of time.

Where a model has two plates and should have one, the boundary between them
is retired. The polygon of the plate that stays (the keeper) is given the
outline of both and the polygon of the other is given up, at every whole age
of the span. No line is touched: the lines that were the boundary between the
two drop out of the section list, and whatever else the two plates border
stays as it is written. The motion of the plate that is taken in is a
separate matter (`rotations.ride`).
"""
from __future__ import annotations

import collections

import numpy as np
import pygplates
from shapely.geometry import LineString, Polygon
from shapely.ops import unary_union

from .insert import (AFRICA, MISFIT, MKM2, R_KM, Projection, _parts, _sections, _splice, _xyz, polygon_feature,
                     resolve, tolerance)
from .patch import slices

_POLYGON = pygplates.FeatureType.gpml_topological_closed_plate_boundary


def absorb(keeper, absorbed, seam_km=5.0, sliver_km2=2000.0, tol_km=8.0, min_run_km=20.0):
    """One time: the resolved polygon `keeper` takes in the resolved polygons `absorbed`.

    Returns (section list of the keeper, area of the new polygon in million km2, notes). The outline of
    the union is worked out in an equal-area map centred on the plates taken in and read back as boundary
    sections; the keeper's own entries stay as they are written wherever its outline has not changed. A
    seam narrower than `seam_km` between the plates is closed; pieces below `sliver_km2` do not count."""
    km = 1.0 / R_KM
    proj = Projection(np.mean([b.ring().mean(axis=0) for b in absorbed], axis=0))
    shapes = [proj.polygon(r) for r in [keeper] + list(absorbed)]
    if any(s is None for s in shapes):
        raise ValueError("a plate holds the point opposite the plates that are taken in: no map shows both")
    # the two outlines do not share their vertices along the old boundary: growing and shrinking the union
    # closes the slit that is left there
    parts = _parts(unary_union(shapes).buffer(seam_km * km).buffer(-seam_km * km), sliver_km2 / R_KM ** 2)
    notes = []
    if len(parts) != 1:
        raise ValueError(f"plates {[b.plate for b in absorbed]} do not all touch plate {keeper.plate}")
    outline = Polygon(parts[0].exterior)                     # a sliver left inside along the old boundary goes
    lines = []
    for owner, r in [("base", keeper)] + [("package", b) for b in absorbed]:
        for fid, _, geom, _ in r.pieces:
            xy = proj.xy(_xyz(geom))
            if len(xy) >= 2:
                lines.append((owner, id(r), fid, LineString(xy)))
    own = [s.get_property_delegate().get_feature_id().get_string()
           for s in keeper.feature.get_topological_geometry().get_boundary_sections()]
    runs = _sections(outline, lines, id(keeper), tol_km * km, min_run_km * km, notes)
    way = {fid: rev for fid, _, _, rev in reversed(keeper.pieces)}
    return _splice(own, runs, notes, way), outline.area * MKM2, notes


def retire(base_features, keeper, absorbed, oldest, youngest, rotation_model, anchor=AFRICA, log=print, **settings):
    """The base with plate `absorbed` taken into plate `keeper` from `oldest` to `youngest` (whole ages, Ma).

    Returns (features, report). At every age the polygons of the plate taken in go to the polygon of the
    keeper that shares most boundary with them; the new section list is resolved and its area compared
    with the sum of the two (`insert.tolerance`). `report` is a list of (age, plate, text)."""
    by_plate = collections.defaultdict(list)
    lists, report = collections.defaultdict(dict), []
    for t in range(int(oldest), int(youngest) - 1, -1):
        resolved = resolve(base_features, rotation_model, t, anchor)
        gone = [r for r in resolved if r.plate == absorbed]
        if not gone:
            report.append((t, absorbed, "has no polygon at this age"))
            continue
        theirs = {fid for b in gone for fid, _, _, _ in b.pieces}
        candidates = [r for r in resolved if r.plate == keeper]
        if not candidates:
            report.append((t, keeper, "has no polygon at this age"))
            continue
        target = max(candidates, key=lambda r: sum(g.get_arc_length() for fid, _, g, _ in r.pieces if fid in theirs))
        sections, area, notes = absorb(target, gone, **settings)
        expected = target.area() + sum(b.area() for b in gone)
        trial = polygon_feature(target.feature, sections, [b.feature for b in gone], t + 0.4, t - 0.4)
        out = resolve(list(base_features) + [trial], rotation_model, t, anchor)
        got = [r.area() for r in out if r.feature.get_feature_id() == trial.get_feature_id()]
        miss = abs((got[0] if got else 0.0) - expected)
        if miss > tolerance(expected):
            notes.append(f"{MISFIT} by {miss:.2f} million km2")
        lists[target.feature.get_feature_id().get_string()][t] = [sections]
        for b in gone:
            lists[b.feature.get_feature_id().get_string()][t] = []
        left = sorted({fid for fid, _, _, _ in target.pieces if fid in theirs})
        by_plate[t] = left
        report.extend((t, keeper, n) for n in notes)
        log(f"  {t} Ma: plate {keeper} {target.area():.2f} + plate {absorbed} {sum(b.area() for b in gone):.2f} "
            f"-> {got[0] if got else 0.0:.2f} million km2; {len(left)} boundary lines retired")
    sources = [f for f in base_features if f.get_feature_type() == _POLYGON]
    return slices(base_features, lists, int(oldest), int(youngest), sources), report
