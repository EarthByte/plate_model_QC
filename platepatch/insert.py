"""Lay plates into the plate boundaries of a base model.

The plates of a package (new plates with their boundaries, taken from a donor
model or drawn) are laid over the base at one time. Every base plate gives up
the ground the package covers. A part of a base plate that the package cuts off
from the rest goes to the base plate next to it, or stays a second polygon of
its own plate if it is large. Nothing else in the base is touched, so the
result is the base model with the package in it, whatever else the donor does
differently.

The shapes are worked out as polygons in an equal-area map centred on the
package; the new outline of each plate is then read back as a list of boundary
sections by finding, for every stretch of it, the line feature it runs along.
All geometry is done in the frame of one plate (Africa by default), in which
base and donor agree wherever their relative motions do.
"""
from __future__ import annotations

import collections

import numpy as np
import pygplates
import shapely
from shapely.geometry import LineString, Point, Polygon
from shapely.ops import unary_union

R_KM = 6371.0
AFRICA = 701
MKM2 = R_KM ** 2 / 1e6                                      # area on the unit sphere to million km2


def _xyz(geometry, reverse=False):
    pts = np.array([p.to_xyz() for p in geometry.to_tessellated(np.radians(0.25)).get_points()])
    return pts[::-1] if reverse else pts


class Resolved:
    """One resolved plate polygon: the feature, its polygon and its boundary pieces in order.

    A piece is (feature ID, feature, geometry in the direction of the feature, reversed in the polygon)."""

    def __init__(self, resolved):
        self.feature = resolved.get_feature()
        self.plate = self.feature.get_reconstruction_plate_id()
        self.polygon = resolved.get_resolved_boundary()
        self.pieces = []
        for s in resolved.get_boundary_sub_segments():
            f = s.get_feature()
            self.pieces.append((f.get_feature_id().get_string(), f, s.get_resolved_geometry(),
                                bool(s.was_geometry_reversed_in_topology())))

    def contains(self, point):
        return self.polygon.is_point_in_polygon(point)

    def area(self):
        return self.polygon.get_area() * MKM2

    def ring(self):
        """Unit vectors along the outline, piece after piece (the vertices the pieces themselves have)."""
        return np.vstack([_xyz(g, rev) for _, _, g, rev in self.pieces])


def resolve(features, rotation_model, t, anchor=AFRICA):
    out = []
    pygplates.resolve_topologies(features, rotation_model, out, float(t), anchor_plate_id=anchor)
    return [Resolved(r) for r in out if isinstance(r, pygplates.ResolvedTopologicalBoundary)]


class Projection:
    """Lambert azimuthal equal-area map of the unit sphere centred on a point."""

    def __init__(self, centre):
        self.c = np.asarray(centre, float) / np.linalg.norm(centre)
        pole = np.array([0.0, 0.0, 1.0]) if abs(self.c[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
        self.e = np.cross(pole, self.c)
        self.e /= np.linalg.norm(self.e)
        self.n = np.cross(self.c, self.e)

    def xy(self, xyz):
        d = np.clip(xyz @ self.c, -1 + 1e-9, 1.0)
        k = np.sqrt(2.0 / (1.0 + d))
        return np.c_[k * (xyz @ self.e), k * (xyz @ self.n)]

    def antipode(self):
        return pygplates.PointOnSphere(*(-self.c))

    def polygon(self, resolved):
        """The plate as a planar polygon, or None for a plate that holds the antipode of the map centre."""
        if resolved.contains(self.antipode()):
            return None
        poly = Polygon(self.xy(resolved.ring()))
        return poly if poly.is_valid else poly.buffer(0)


def _parts(shape, min_area):
    geoms = [shape] if isinstance(shape, Polygon) else [g for g in getattr(shape, "geoms", []) if isinstance(g, Polygon)]
    return sorted((g for g in geoms if g.area >= min_area), key=lambda g: -g.area)


Section = collections.namedtuple("Section", "fid reverse km index")
Section.__doc__ = """One entry of a new section list: `index` is the position of the entry in the plate's own
list when it is kept as it was, None for a boundary the plate did not have (then `reverse` applies)."""

Change = collections.namedtuple("Change", "plate feature_id parts given_up area_before areas_after notes")
Change.__doc__ = """What the package does to one base polygon at one time: `parts` holds one list of Section
for every polygon the plate has afterwards (none when it is given up); areas in million km2; `notes` lists
what was decided on the way."""


def insert(base, package, min_overlap_km2=5000.0, hairline_km=25.0, sliver_km2=2000.0, orphan_max_mkm2=2.0,
           reach_km=1500.0, tol_km=8.0, min_run_km=20.0):
    """Lay the resolved `package` polygons over the resolved `base` polygons.

    Returns the list of Change for the base polygons that are affected. A base plate is affected when
    the package covers more of it than a hairline along its edge (`min_overlap_km2` after shrinking the
    overlap by `hairline_km`), or when it receives ground cut off from another plate. Pieces smaller than
    `sliver_km2` are dropped; a cut-off part below `orphan_max_mkm2` goes to the neighbouring base plate
    it shares most boundary with, a larger one stays with its plate as a second polygon."""
    centre = np.mean([k.ring().mean(axis=0) for k in package], axis=0)
    proj = Projection(centre)
    km = 1.0 / R_KM
    union = unary_union([proj.polygon(k) for k in package])
    near, notes = {}, collections.defaultdict(list)
    for i, P in enumerate(base):
        if any(pygplates.GeometryOnSphere.distance(P.polygon, k.polygon, reach_km * km, geometry1_is_solid=True,
                                                   geometry2_is_solid=True) is not None for k in package):
            shape = proj.polygon(P)
            if shape is None:
                notes[i].append("holds the antipode of the package: left as it is")
                continue
            near[i] = shape
    shapes, changed, orphans = dict(near), set(), []
    for i, shape in near.items():
        cover = shape.intersection(union)
        if cover.buffer(-hairline_km * km).area * R_KM ** 2 < min_overlap_km2:
            continue
        rest = shape.difference(union)
        rest = rest.buffer(-3 * km).buffer(3 * km)                      # hairs along shared edges go
        parts = _parts(rest, sliver_km2 / R_KM ** 2)
        changed.add(i)
        if not parts:
            shapes[i] = []
            continue
        keep = [parts[0]]
        for part in parts[1:]:
            if part.area * MKM2 > orphan_max_mkm2:
                keep.append(part)
                notes[i].append(f"cut in two by the package: a second polygon of {part.area * MKM2:.2f} million km2 stays with the plate")
            else:
                orphans.append((i, part))
        shapes[i] = keep
    for origin, part in orphans:
        best, contact = None, 0.0
        for j, shape in shapes.items():
            if j == origin:
                continue
            for target in (shape if isinstance(shape, list) else [shape]):
                c = part.buffer(5 * km).intersection(target).area
                if c > contact:
                    best, contact = j, c
        if best is None:
            notes[origin].append(f"{part.area * MKM2:.2f} million km2 cut off by the package has no neighbour: left as a gap")
            continue
        target = shapes[best] if isinstance(shapes[best], list) else [shapes[best]]
        merged = unary_union([target[0], part]).buffer(2 * km).buffer(-2 * km)
        shapes[best] = [_parts(merged, 0)[0]] + target[1:]
        changed.add(best)
        notes[best].append(f"receives {part.area * MKM2:.2f} million km2 cut off from plate {base[origin].plate}")
        notes[origin].append(f"{part.area * MKM2:.2f} million km2 cut off by the package go to plate {base[best].plate}")
    # every line a new outline may run along: the plate's own pieces, the package, then the other base plates
    lines = []
    for owner, group in (("package", package), ("base", [base[i] for i in near])):
        for R in group:
            for fid, f, geom, rev in R.pieces:
                xy = proj.xy(_xyz(geom))
                if len(xy) >= 2:
                    lines.append((owner, id(R), fid, LineString(xy)))
    changes = []
    for i in sorted(changed):
        P, after = base[i], shapes[i]
        if not after:
            changes.append(Change(P.plate, P.feature.get_feature_id().get_string(), [], True, P.area(), [], notes[i]))
            continue
        own = [s.get_property_delegate().get_feature_id().get_string()
               for s in P.feature.get_topological_geometry().get_boundary_sections()]
        parts = []
        for n, poly in enumerate(after):
            runs = _sections(poly, lines, id(P), tol_km * km, min_run_km * km, notes[i])
            parts.append(_splice(own, runs, notes[i]) if n == 0 else [Section(fid, rev, length, None) for fid, rev, length in runs])
        changes.append(Change(P.plate, P.feature.get_feature_id().get_string(), parts, False, P.area(),
                              [poly.area * MKM2 for poly in after], notes[i]))
    return changes


def _sections(poly, lines, own, tol, min_run, notes):
    """Read the outline of a planar polygon back as a list of (feature ID, reverse)."""
    v = np.asarray(poly.exterior.coords)
    mid = (v[:-1] + v[1:]) / 2.0
    seg = np.hypot(*(v[1:] - v[:-1]).T)
    pts = shapely.points(mid)
    dist = np.array([shapely.distance(pts, line) for _, _, _, line in lines]).T          # segments x lines
    rank = np.array([0 if o == own else 1 if owner == "package" else 2 for owner, o, _, _ in lines])
    score = np.where(dist <= tol, rank[None, :] + dist / (tol + 1e-12) * 0.5, 10.0 + dist)
    pick = score.argmin(axis=1)
    loose = float(seg[dist[np.arange(len(pick)), pick] > tol].sum())
    if loose * R_KM > 100.0:
        notes.append(f"{loose * R_KM:.0f} km of the new outline lie on no known boundary")
    fids = [lines[c][2] for c in pick]
    runs = []                                                # [feature ID, first segment, last segment, length]
    for j, fid in enumerate(fids):
        if runs and runs[-1][0] == fid:
            runs[-1][2] = j
            runs[-1][3] += seg[j]
        else:
            runs.append([fid, j, j, seg[j]])
    if len(runs) > 1 and runs[0][0] == runs[-1][0]:          # the outline is closed
        last = runs.pop()
        runs[0][1], runs[0][3] = last[1], runs[0][3] + last[3]
    runs = [r for r in runs if r[3] >= min_run]
    merged = []
    for r in runs:
        if merged and merged[-1][0] == r[0]:
            merged[-1][2], merged[-1][3] = r[2], merged[-1][3] + r[3]
        else:
            merged.append(r)
    if len(merged) > 1 and merged[0][0] == merged[-1][0]:
        last = merged.pop()
        merged[0][1], merged[0][3] = last[1], merged[0][3] + last[3]
    out = []
    for fid, j0, j1, length in merged:
        line = lines[pick[j0]][3]
        a, b = (v[j0], v[j0 + 1]) if j0 == j1 else (mid[j0], mid[j1])
        out.append((fid, bool(line.project(Point(b)) < line.project(Point(a))), float(length * R_KM)))
    return out


def _splice(own, runs, notes, orientation=None):
    """The plate's own section list with the stretches that changed replaced.

    `own` is the list of feature IDs as the polygon feature has it, `runs` the new outline as
    (feature ID, reverse, km) in order. Wherever the outline leaves the plate's own boundaries, the entries
    of the own list between the last boundary before and the first after are replaced by the boundaries it
    follows instead; everything else stays as it is written, including entries that do not show in the
    resolved outline. `orientation` ({feature ID: reversed in the polygon as it stands}) settles which way
    round the outline runs when the order of the own boundaries cannot (fewer than three of them left).
    Returns a list of Section."""
    n = len(own)
    where = {}
    for i, fid in enumerate(own):
        where.setdefault(fid, []).append(i)
    mine = [k for k, r in enumerate(runs) if r[0] in where]
    if not mine or len(mine) == len(runs):
        return [Section(fid, False, 0.0, i) for i, fid in enumerate(own)] if mine else \
            [Section(fid, rev, length, None) for fid, rev, length in runs]
    # does the outline run in the direction of the list? compare the order of the plate's own boundaries
    first = [where[runs[k][0]][0] for k in mine]
    forward = sum(1 for a, b in zip(first, first[1:] + first[:1]) if 0 < (b - a) % n <= n // 2)
    backward = len(first) - forward
    if orientation is not None:                              # by the direction in which the own lines are run
        forward = sum(runs[k][2] for k in mine if runs[k][1] == orientation.get(runs[k][0], runs[k][1]))
        backward = sum(runs[k][2] for k in mine) - forward
    if forward < backward:
        runs = [(fid, not rev, length) for fid, rev, length in reversed(runs)]
        mine = [k for k, r in enumerate(runs) if r[0] in where]
    start = mine[0]
    runs = runs[start:] + runs[:start]                       # begin at one of the plate's own boundaries
    keep = set(range(n))
    inserts = collections.defaultdict(list)                  # own index -> sections that follow it
    k, m = 0, len(runs)
    last = where[runs[0][0]][0]
    while k < m:
        if runs[k][0] in where:
            cands = where[runs[k][0]]
            last = min(cands, key=lambda i: (i - last) % n)   # the next occurrence going round
            k += 1
            continue
        j = k
        while j < m and runs[j][0] not in where:
            j += 1
        nxt = runs[j % m][0]
        after = min(where[nxt], key=lambda i: (i - last) % n)
        chain = [Section(fid, rev, length, None) for fid, rev, length in runs[k:j]]
        if after == last:                                    # the outline returns to the boundary it left
            chain.append(Section(own[last], False, 0.0, last))
        else:
            i = (last + 1) % n
            while i != after:
                keep.discard(i)
                i = (i + 1) % n
        inserts[last].extend(chain)
        k = j
    out = []
    for i in range(n):
        if i in keep:
            out.append(Section(own[i], False, 0.0, i))
        out.extend(inserts.get(i, []))
    return out


def polygon_feature(template, sections, sources, begin, end):
    """A copy of the polygon feature `template` with a new section list and valid time.

    `sections` is a list of Section. An entry the plate keeps is copied from the template as it stands; a
    new one is copied from the polygon features in `sources` (the package and the other base plates) and
    given its direction."""
    feature = template.clone()
    mine = list(template.get_topological_geometry().get_boundary_sections())
    found = {}
    for f in list(sources) + [template]:
        geom = f.get_topological_geometry()
        if geom is None:
            continue
        for s in geom.get_boundary_sections():
            found.setdefault(s.get_property_delegate().get_feature_id().get_string(), s)
    secs = []
    for sec in sections:
        if sec.index is not None:
            secs.append(mine[sec.index].clone())
            continue
        if sec.fid not in found:
            raise ValueError(f"feature {sec.fid} is a section of none of the polygons given")
        s = found[sec.fid].clone()
        if hasattr(s, "set_reverse_orientation"):
            s.set_reverse_orientation(bool(sec.reverse))
        secs.append(s)
    feature.set_topological_geometry(pygplates.GpmlTopologicalPolygon(secs))
    feature.set_valid_time(float(begin), float(end))
    return feature


def coverage(resolved, n=20000):
    """Share of the sphere (per cent) covered by no polygon and by more than one, on an equal-area set of points."""
    i = np.arange(n) + 0.5
    lat = np.degrees(np.arcsin(1 - 2 * i / n))
    lon = np.degrees((np.pi * (1 + 5 ** 0.5) * i) % (2 * np.pi)) - 180
    gaps = overlaps = 0
    for a, b in zip(lat, lon):
        p = pygplates.PointOnSphere(float(a), float(b))
        c = sum(r.contains(p) for r in resolved)
        gaps += c == 0
        overlaps += c > 1
    return 100.0 * gaps / n, 100.0 * overlaps / n


_POLYGON = pygplates.FeatureType.gpml_topological_closed_plate_boundary


def selectors(plates):
    """A package as a list of (plate ID, oldest age, youngest age, name pattern or None).

    Accepts that list, or a dict {plate ID: (oldest, youngest)}. The pattern, a regular expression, picks
    the polygons of a plate ID by their name where a donor uses one plate ID for several plates."""
    if isinstance(plates, dict):
        return [(int(p), v[0], v[1], v[2] if len(v) > 2 else None) for p, v in plates.items()]
    return [(int(s[0]), s[1], s[2], s[3] if len(s) > 3 else None) for s in plates]


def package_features(donor_features, plates, t, known_ids):
    """The polygon features of the package plates valid at `t` and the line features they need.

    `plates` is the package (see `selectors`); `known_ids` are the feature IDs the base has already (its
    version of a shared boundary is the one that is used).
    Returns (polygon features, line features that have to be added to the base)."""
    import re
    wanted = selectors(plates)
    by_id = {f.get_feature_id().get_string(): f for f in donor_features}
    polygons, lines, seen = [], [], set(known_ids)
    for f in donor_features:
        if f.get_feature_type() != _POLYGON or not f.is_valid_at_time(float(t)):
            continue
        pid = f.get_reconstruction_plate_id()
        if not any(pid == p and old >= t >= young and (pattern is None or re.search(pattern, f.get_name() or ""))
                   for p, old, young, pattern in wanted):
            continue
        polygons.append(f)
    # where one polygon of a plate ends at the very age at which the next begins, the next one counts
    ending = [f for f in polygons if abs(f.get_valid_time()[1] - t) < 1e-9]
    for f in ending:
        if any(g is not f and g.get_reconstruction_plate_id() == f.get_reconstruction_plate_id() for g in polygons):
            polygons.remove(f)
    for f in polygons:
        todo = [s.get_property_delegate().get_feature_id().get_string()
                for s in f.get_topological_geometry().get_boundary_sections()]
        while todo:
            fid = todo.pop()
            if fid in seen or fid not in by_id:
                continue
            seen.add(fid)
            lines.append(by_id[fid])
            inner = by_id[fid].get_topological_geometry()       # a boundary that is itself built from sections
            if inner is not None:
                todo.extend(s.get_property_delegate().get_feature_id().get_string() for s in inner.get_sections())
    return polygons, lines


class AgeCopies:
    """Copies of package lines that hold at one age only.

    A line of the package sometimes has to be different at one age: placed where the donor has it, when the
    plate it rides on moves differently in the base, or drawn out to meet its neighbour. The line is then
    copied, the copy is valid from `t` to `t - span`, and every package polygon that uses the line is copied
    with it, so that nothing changes at any other age."""

    def __init__(self, polygons, by_id, rotation_model, t, anchor=AFRICA, span=0.9):
        self.source, self.by_id, self.rotation_model = list(polygons), by_id, rotation_model
        self.t, self.anchor, self.span = float(t), anchor, span
        self.copies, self.delegates, self.entries = {}, {}, []
        for poly in self.source:
            entries = [(s, s.get_property_delegate().get_feature_id().get_string())
                       for s in poly.get_topological_geometry().get_boundary_sections()]
            self.entries.append(entries)
            for s, fid in entries:
                self.delegates.setdefault(fid, s.get_property_delegate())

    def lines(self, entries):
        """Feature IDs of the plain lines among the sections of one polygon that exist at this age."""
        return [fid for _, fid in entries if fid in self.by_id and self.by_id[fid].get_topological_geometry() is None
                and self.by_id[fid].is_valid_at_time(self.t)]

    def geometry(self, fid, rotation_model=None):
        out = []
        pygplates.reconstruct([self.copies.get(fid, self.by_id[fid])], rotation_model or self.rotation_model, out, self.t,
                              anchor_plate_id=self.anchor)
        return out[0].get_reconstructed_geometry() if out else None

    def place(self, fid, geometry):
        """Give the line this geometry at the age of the copies."""
        if fid not in self.copies:
            self.copies[fid] = self.by_id[fid].clone()
            self.copies[fid].set_valid_time(self.t, self.t - self.span)
        self.copies[fid].set_geometry(geometry, self.delegates[fid].get_property_name(),
                                      reverse_reconstruct=(self.rotation_model, self.t, self.anchor),
                                      verify_information_model=pygplates.VerifyInformationModel.no)

    def polygons(self):
        """The package polygons for this age: as they are, or copied where they use a copied line."""
        out = []
        for poly, entries in zip(self.source, self.entries):
            if not any(fid in self.copies for _, fid in entries):
                out.append(poly)
                continue
            secs = []
            for s, fid in entries:
                if fid in self.copies and hasattr(s, "get_reverse_orientation"):
                    d = s.get_property_delegate()
                    secs.append(pygplates.GpmlTopologicalLineSection(
                        pygplates.GpmlPropertyDelegate(self.copies[fid].get_feature_id(), d.get_property_name(), d.get_property_type()),
                        s.get_reverse_orientation()))
                else:
                    secs.append(s.clone())
            copy = poly.clone()
            copy.set_topological_geometry(pygplates.GpmlTopologicalPolygon(secs))
            copy.set_valid_time(self.t, self.t - self.span)
            out.append(copy)
        return out


def pin(copies, donor_rotation, editable, tol_km=5.0):
    """Place every package line where the donor has it at this age.

    A line that rides on a plate which the base moves differently (or does not have) would be carried
    elsewhere. Such a line gets a copy for this age with the geometry it has in the donor. Returns notes."""
    moved = []
    for entries in copies.entries:
        for fid in copies.lines(entries):
            if fid not in editable or fid in copies.copies:
                continue
            here, there = copies.geometry(fid), copies.geometry(fid, donor_rotation)
            if there is None or not isinstance(there, pygplates.PolylineOnSphere):
                continue
            off = np.inf if here is None else max(
                pygplates.GeometryOnSphere.distance(p, q) for p, q in zip(here.get_points(), there.get_points())) * R_KM
            if off > tol_km:
                copies.place(fid, there)
                moved.append(copies.by_id[fid].get_name() or fid[-6:])
    return [f"{len(moved)} package lines placed as in the donor for this age (their plates move differently in the base): "
            + ", ".join(sorted(set(moved))[:6])] if moved else []


def close_gaps(copies, editable, overshoot_km=60.0, touch_km=5.0, limit_km=600.0):
    """Make the boundaries of the package polygons meet at the age of `copies`.

    Two consecutive sections of a polygon ought to cross. Where they stop short of each other the resolved
    outline jumps from the end of one to the other, and where one merely ends on the other a neighbouring
    plate that uses both cannot tell where to leave it. In either case the end of a package line is drawn
    out across the line it should meet: straight on in its own direction if that reaches it within
    `limit_km`, otherwise towards the nearest point of the other line. Only lines in `editable` (those the
    package brings) are treated, in copies for this age; lines of the base are left alone. Returns notes."""
    notes, by_id = [], copies.by_id
    for poly, entries in zip(copies.source, copies.entries):
        ids = copies.lines(entries)
        for a, b in zip(ids, ids[1:] + ids[:1]):
            if a == b:
                continue
            ga, gb = copies.geometry(a), copies.geometry(b)
            if ga is None or gb is None:
                continue
            meet = pygplates.GeometryOnSphere.distance(ga, gb) * R_KM < 0.5
            options = []                                     # (distance, line to draw out, the other, at its first point, ...)
            for mine, other, g, h in ((a, b, ga, gb), (b, a, gb, ga)):
                if mine in editable and isinstance(g, pygplates.PolylineOnSphere):
                    pts = list(g.get_points())
                    for first in (True, False):
                        d = pygplates.GeometryOnSphere.distance(pts[0] if first else pts[-1], h, return_closest_positions=True)
                        options.append((d[0], mine, other, first, d[1], d[2], pts, h))
            if not options:
                continue
            dist, mine, other, first, end, target, pts, h = min(options, key=lambda o: o[0])
            if meet and dist * R_KM > touch_km:
                continue                                     # the two lines cross cleanly
            names = (by_id[mine].get_name() or mine[-6:], by_id[other].get_name() or other[-6:])
            if dist * R_KM > limit_km:
                notes.append(f"plate {poly.get_reconstruction_plate_id()}: '{names[0]}' and '{names[1]}' are "
                             f"{dist * R_KM:.0f} km apart: left as they are")
                continue
            e = np.array(end.to_xyz())
            ahead = e - np.array((pts[1] if first else pts[-2]).to_xyz())
            ahead /= np.linalg.norm(ahead)
            add, how = None, ""
            for reach in np.arange(20.0, limit_km + 1.0, 20.0):
                far = e + ahead * (reach / R_KM)
                probe = pygplates.PolylineOnSphere([end, pygplates.PointOnSphere(*(far / np.linalg.norm(far)))])
                if pygplates.GeometryOnSphere.distance(probe, h) * R_KM < 0.5:
                    far = e + ahead * ((reach + overshoot_km) / R_KM)
                    add, how = [pygplates.PointOnSphere(*(far / np.linalg.norm(far)))], f"{reach:.0f} km straight on"
                    break
            if add is None:                                  # not in its own direction: towards the nearest point
                q = np.array(target.to_xyz())
                step = (q - e) / max(np.linalg.norm(q - e), 1e-12)
                far = q + step * (overshoot_km / R_KM)
                add = [target, pygplates.PointOnSphere(*(far / np.linalg.norm(far)))]
                how = f"{dist * R_KM:.0f} km towards it"
            copies.place(mine, pygplates.PolylineOnSphere(add[::-1] + pts if first else pts + add))
            notes.append(f"plate {poly.get_reconstruction_plate_id()}: '{names[0]}' drawn out {how} to cross '{names[1]}'")
    return notes


def lay_in(base_features, donor_features, plates, rotation_model, t, anchor=AFRICA, mend_limit_km=600.0,
           donor_rotation=None, **settings):
    """One time step: returns (changes, package polygon features, new line features, resolved package, measure).

    `rotation_model` is the patched model, which holds the base plates and the package plates. With
    `donor_rotation`, package lines whose plates move differently in the base are placed as the donor has
    them (`pin`); with `mend_limit_km` above zero, package lines that fail to meet are drawn out
    (`close_gaps`). Both act on copies that are valid at this age only. `measure`
    takes the ID of a base polygon and a list of Section and returns the area in million km2 of the polygon
    that list resolves to at this age; `tolerance(area)` is the difference that still counts as the same."""
    known = {f.get_feature_id().get_string() for f in base_features}
    polygons, lines = package_features(donor_features, plates, t, known)
    if not polygons:
        return [], [], [], [], None
    by_id = {f.get_feature_id().get_string(): f for f in list(base_features) + list(donor_features)}
    by_id.update({f.get_feature_id().get_string(): f for f in base_features})     # the base version of a shared line
    mended = []

    def together():
        wanted = {f.get_feature_id().get_string() for f in polygons}
        out = resolve(list(base_features) + polygons + lines, rotation_model, t, anchor)
        return ([r for r in out if r.feature.get_feature_id().get_string() in wanted],
                [r for r in out if r.feature.get_feature_id().get_string() not in wanted])

    # a donor may hold two polygons of one plate for the same ages: the one that lasts longer is used
    package, base = together()
    proj = Projection(np.mean([k.ring().mean(axis=0) for k in package], axis=0))
    shapes = [proj.polygon(k) for k in package]
    doubles = set()
    for i in range(len(package)):
        for j in range(i + 1, len(package)):
            if package[i].plate == package[j].plate and shapes[i] is not None and shapes[j] is not None and \
                    shapes[i].intersection(shapes[j]).area > 0.5 * min(shapes[i].area, shapes[j].area):
                ends = [package[i].feature.get_valid_time()[1], package[j].feature.get_valid_time()[1]]
                doubles.add(i if ends[0] > ends[1] else j)
                mended.append(f"plate {package[i].plate}: two polygons in the donor at this age; the one that lasts longer is used")
    if doubles:
        gone = {package[i].feature.get_feature_id().get_string() for i in doubles}
        polygons = [f for f in polygons if f.get_feature_id().get_string() not in gone]
    editable = {f.get_feature_id().get_string() for f in donor_features} - known
    copies = AgeCopies(polygons, by_id, rotation_model, t, anchor)
    if donor_rotation is not None:
        mended += pin(copies, donor_rotation, editable)
    if mend_limit_km > 0:
        mended += close_gaps(copies, editable, limit_km=mend_limit_km)
    polygons = copies.polygons()
    lines = lines + list(copies.copies.values())
    package, base = together()
    changes = insert(base, package, **settings)
    # Read every new section list back as a polygon. Where two boundaries cross twice, the outline leaves one
    # for a short stretch along the other and returns; a section list cannot say which crossing is meant, so
    # such a stretch is left out if the polygon then comes closer to the shape it should have.
    everything = list(base_features) + lines
    sources = polygons + [r.feature for r in base]
    templates = {r.feature.get_feature_id().get_string(): r.feature for r in base}
    names = {x.get_feature_id().get_string(): (x.get_name() or x.get_feature_type().get_name()) for x in everything}

    def area_of(template, sections):
        trial = polygon_feature(template, sections, sources, t + 0.4, t - 0.4)
        out = resolve(everything + [trial], rotation_model, t, anchor)
        mine = [r.area() for r in out if r.feature.get_feature_id() == trial.get_feature_id()]
        return mine[0] if mine else 0.0

    def measure(feature_id, sections):
        return area_of(templates[feature_id], sections)

    checked = []
    for c in changes:
        template, parts, notes = templates[c.feature_id], [], list(c.notes)
        for sections, expected in zip(c.parts, c.areas_after):
            sections = list(sections)
            allowed = tolerance(expected)
            miss = abs(area_of(template, sections) - expected)
            improved = True
            while improved and miss > allowed:
                improved = False
                n = len(sections)
                for i in range(n):
                    a, b, a2 = sections[i], sections[(i + 1) % n], sections[(i + 2) % n]
                    if n > 3 and a.fid == a2.fid and b.fid != a.fid:
                        trial = [s for j, s in enumerate(sections) if j not in ((i + 1) % n, (i + 2) % n)]
                        m = abs(area_of(template, trial) - expected)
                        if m < miss - 1e-6:
                            notes.append(f"{b.km:.0f} km along '{names.get(b.fid, b.fid)}' between two crossings of "
                                         f"'{names.get(a.fid, a.fid)}' left out")
                            sections, miss, improved = trial, m, True
                            break
            if miss > allowed:
                notes.append(f"{MISFIT} by {miss:.2f} million km2")
            parts.append(sections)
        checked.append(c._replace(parts=parts, notes=notes))
    if mended and checked:
        checked[0] = checked[0]._replace(notes=checked[0].notes + mended)
    return checked, polygons, lines, package, measure


def tolerance(area):
    """Difference in million km2 between an intended and a resolved polygon that counts as none."""
    return max(0.02, 0.002 * area)


MISFIT = "the polygon differs from its intended shape"
