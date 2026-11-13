"""Build the plate boundaries of a base model with a package laid in over a span of time.

The package is laid in at every whole million years of its span (`insert.lay_in`). A base polygon that
is affected at any of those ages is replaced by time slices: one feature for every run of ages over
which its section list stays the same. All other features of the base are passed on untouched.
"""
from __future__ import annotations

import collections

import pygplates

from .insert import AFRICA, MISFIT, coverage, lay_in, polygon_feature, resolve, selectors, tolerance

_POLYGON = pygplates.FeatureType.gpml_topological_closed_plate_boundary
SLICE = 0.9                                                 # a slice that starts at age t ends at t - 0.9


def _ages(begin, end, oldest, youngest):
    """Whole ages in Ma, oldest first, at which a feature valid from `begin` to `end` exists within a span."""
    hi = int(min(begin, oldest) // 1)
    lo = int(-(-max(end, youngest) // 1))
    return list(range(hi, lo - 1, -1))


def apply(base_features, donor_features, plates, rotation_model, anchor=AFRICA, log=print, **settings):
    """Returns (features of the patched model, report).

    `plates` is the package: a dict {plate ID: (oldest, youngest whole age at which it is laid in)} or a
    list of (plate ID, oldest, youngest, name pattern), see `insert.selectors`;
    `rotation_model` must hold the base plates and the package plates (see `rotations.patch`).
    `report` is a list of (age, plate, text) with everything that was decided on the way."""
    oldest = int(max(s[1] for s in selectors(plates)))
    youngest = int(min(s[2] for s in selectors(plates)))
    by_id = {f.get_feature_id().get_string(): f for f in base_features}
    lists = collections.defaultdict(dict)                    # base polygon ID -> {age: [section lists]}
    package_polygons, new_lines, report = {}, {}, []
    sources = {}
    pending = []                                             # (age, change, measure) still to be settled

    def borrowed(c, parts, measure, whose):
        """The change with the section lists of a neighbouring age, if they give the intended shapes."""
        if parts is None or len(parts) != len(c.areas_after):
            return None
        try:
            fits = all(abs(measure(c.feature_id, part) - area) <= tolerance(area) for part, area in zip(parts, c.areas_after))
        except ValueError:                                   # that list uses a line that exists at its own age only
            return None
        if fits:
            return c._replace(parts=parts, notes=[n for n in c.notes if not n.startswith(MISFIT)] +
                              [f"the section list of {whose} Ma is used: it gives the intended shape"])
        return None

    for t in range(oldest, youngest - 1, -1):
        changes, polygons, lines, package, measure = lay_in(base_features, donor_features, plates, rotation_model, t,
                                                            anchor, **settings)
        settled = []
        for c in changes:
            if any(n.startswith(MISFIT) for n in c.notes):
                again = borrowed(c, lists[c.feature_id].get(t + 1), measure, t + 1)
                if again is None:
                    pending.append((t, c, measure))
                c = again or c
            settled.append(c)
        changes = settled
        for f in polygons:
            fid = f.get_feature_id().get_string()
            package_polygons.setdefault(fid, [f, []])[1].append(t)
            sources[fid] = f
        for f in lines:
            new_lines[f.get_feature_id().get_string()] = f
        for c in changes:
            lists[c.feature_id][t] = c.parts
            for note in c.notes:
                report.append((t, c.plate, note))
        log(f"  {t} Ma: package {[(k.plate, round(k.area(), 2)) for k in package]}; "
            f"changed {[c.plate for c in changes]}")
    for t, c, measure in pending:                            # a second chance: the list of the age after
        again = borrowed(c, lists[c.feature_id].get(t - 1), measure, t - 1)
        if again is not None and not any(p[0] == t - 1 and p[1].feature_id == c.feature_id for p in pending):
            lists[c.feature_id][t] = again.parts
            report[:] = [r for r in report if not (r[0] == t and r[1] == c.plate and r[2].startswith(MISFIT))]
            report.append((t, c.plate, again.notes[-1]))
    out = slices(base_features, lists, oldest, youngest, sources.values())
    for fid, (f, ages) in package_polygons.items():          # one feature for every unbroken run of ages
        begin, end = f.get_valid_time()
        runs = []
        for t in ages:
            if runs and runs[-1][1] == t + 1:
                runs[-1][1] = t
            else:
                runs.append([t, t])
        for t_old, t_young in runs:
            g = f.clone()
            g.set_valid_time(float(t_old), max(t_young - SLICE, end))
            out.append(g)
    out.extend(new_lines.values())
    return out, report


def slices(base_features, lists, oldest, youngest, sources=()):
    """The base features with some of their polygons cut into time slices.

    `lists` maps the feature ID of a base polygon to {whole age: section lists of the polygons the plate has
    at that age}, an empty list for an age at which the polygon is given up; ages that are missing keep the
    list of the feature. Each such polygon is replaced, between `oldest` and `youngest`, by one feature for
    every run of ages over which its section lists stay the same (a slice that starts at age t ends at
    t - 0.9), and keeps its own list before and after. New sections are copied from the polygons of the base
    and of `sources`. All other features are passed on as they are."""
    out = []
    all_polygons = [f for f in base_features if f.get_feature_type() == _POLYGON] + list(sources)
    for f in base_features:
        fid = f.get_feature_id().get_string()
        if fid not in lists:
            out.append(f)
            continue
        begin, end = f.get_valid_time()
        begin = min(begin, 1.0e9)
        if begin > oldest:                                   # the part before the span
            older = f.clone()
            older.set_valid_time(begin if begin < 1.0e9 else pygplates.GeoTimeInstant.create_distant_past(), oldest + (1 - SLICE))
            out.append(older)
        ages = _ages(begin, end, oldest, youngest)
        runs = []                                            # [key, oldest age, youngest age, parts]
        for t in ages:
            parts = lists[fid].get(t)
            key = None if parts is None else tuple(tuple((s.fid, s.reverse, s.index) for s in part) for part in parts)
            if runs and runs[-1][0] == key:
                runs[-1][2] = t
            else:
                runs.append([key, t, t, parts])
        for key, t_old, t_young, parts in runs:
            stop = max(t_young - SLICE, end)
            if key is None:
                same = f.clone()
                same.set_valid_time(float(t_old), stop)
                out.append(same)
            else:
                for part in parts:
                    out.append(polygon_feature(f, part, all_polygons, t_old, stop))
        if end < youngest - 1:                               # the part after the span
            younger = f.clone()
            younger.set_valid_time(float(youngest - 1), end)
            out.append(younger)
    return out


def plate_ids_used(donor_features, plates):
    """Every plate ID the boundaries of a package move with: of the lines themselves and of the plates
    to their left and right (a ridge is placed halfway between those two)."""
    import re
    by_id = {f.get_feature_id().get_string(): f for f in donor_features}
    wanted, used = selectors(plates), set()
    for f in donor_features:
        if f.get_feature_type() != _POLYGON:
            continue
        begin, end = f.get_valid_time()
        pid = f.get_reconstruction_plate_id()
        if not any(pid == p and begin >= young and end <= old and (pattern is None or re.search(pattern, f.get_name() or ""))
                   for p, old, young, pattern in wanted):
            continue
        used.add(pid)
        for s in f.get_topological_geometry().get_boundary_sections():
            line = by_id.get(s.get_property_delegate().get_feature_id().get_string())
            if line is None:
                continue
            used.add(line.get_reconstruction_plate_id())
            for getter in (line.get_left_plate, line.get_right_plate):
                used.add(getter(0))
    used.discard(0)
    return sorted(used)


def check(base_features, patched_features, rotation_model, ages, anchor=AFRICA, n=8000, log=print):
    """Gaps and overlaps (per cent of the surface) of base and patched model at the given ages."""
    rows = []
    for t in ages:
        g0, o0 = coverage(resolve(base_features, rotation_model, t, anchor), n)
        g1, o1 = coverage(resolve(patched_features, rotation_model, t, anchor), n)
        rows.append((t, g0, o0, g1, o1))
        log(f"  {t} Ma: gaps {g0:.2f}% -> {g1:.2f}%, overlaps {o0:.2f}% -> {o1:.2f}%")
    return rows
