"""Two models joined in time: the young model up to an age, the old model before it.

A model that is rebuilt for the younger part of Earth history has to be carried
back in time by an older one. `splice` joins their rotation files at one age.
Every plate keeps the young model's rows up to the join, as they are written
and in the order of the file, and takes the old model's rows before it. A plate
that holds crust on both sides of the join must not jump there: its older path
is hung onto the place the young model gives it at the join, by one constant
rotation applied to all its older rows, so that its motion relative to the
plate it is fixed to stays what the old model has. Which plates those are, and
which old plate holds the crust of a young plate where the two models number
their plates differently, is for the caller to say; every other plate of the
old model keeps its rows untouched.

`cut` does the same for the features: those of the young model live up to the
join, those of the old model before it. The plate boundaries of the old model
stay where the old model has them: `realias` puts them on plate numbers that
keep the old paths untouched.

Everything is worked out from the rows of the files, down the tree to the spin
axis. (pygplates returns total rotations relative to the present day, which is
not what a row holds where a plate has a rotation at 0 Ma.) Rows are never
sorted: a file is read as GPlates reads it, block by block.
"""
from __future__ import annotations

import collections

import numpy as np
import pygplates

from .rotations import RotationFile, Row

_IDENTITY = pygplates.FiniteRotation.create_identity_rotation()


def _rotation(row):
    return pygplates.FiniteRotation((row.lat, row.lon), np.radians(row.angle))


def _blocks(rows):
    """The rows of one plate as blocks, in file order: consecutive rows fixed to the same plate and growing older.
    A row that is not older than the row before it begins a new block even where the fixed plate stays (two rows
    of one age with different rotations are a step in the path, and files are not always in order of age)."""
    out = []
    for r in rows:
        if out and out[-1][0].fixed == r.fixed and r.time > out[-1][-1].time:
            out[-1].append(r)
        else:
            out.append([r])
    return out


def _side(blocks, age, young):
    """Of the blocks of one plate, the one that holds it just younger (or just older) than `age`, or None."""
    for b in blocks:
        times = [r.time for r in b]
        if young and min(times) < age <= max(times):
            return b
        if not young and min(times) <= age < max(times):
            return b
    return None


def _at(block, age):
    """The rotation a block holds for `age`: the row of that age, or between its neighbours."""
    for r in block:
        if r.time == age:
            return _rotation(r), r
    below = max((r for r in block if r.time < age), key=lambda r: r.time)
    above = min((r for r in block if r.time > age), key=lambda r: r.time)
    return pygplates.FiniteRotation.interpolate(_rotation(below), _rotation(above), below.time, above.time, age), None


def _row(pid, time, rotation, fixed, comment):
    lat, lon, angle = (90.0, 0.0, 0.0) if rotation.represents_identity_rotation() else rotation.get_lat_lon_euler_pole_and_angle_degrees()
    # written to eight decimals: a row made at the join stands between two rows of the file, and the usual four
    # decimals would shift everything that hangs from the plate by a hundred metres
    text = f"{pid:>7d} {float(time):9.4f} {lat:13.8f} {lon:14.8f} {angle:14.8f} {fixed:>7d} !{comment}"
    return Row(pid, float(time), lat, lon, angle, fixed, comment, text)


def _renumber(row, pid, fixed):
    """A row as it is written, under another plate number and fixed plate."""
    if row.raw is None:
        return Row(pid, row.time, row.lat, row.lon, row.angle, fixed, row.comment)
    body, _, comment = row.raw.partition("!")
    a = body.split()
    return Row(pid, row.time, row.lat, row.lon, row.angle, fixed, row.comment, f"{pid:>9d} {a[1]} {a[2]} {a[3]} {a[4]} {fixed:>9d} !{comment}")


def _angle(rotation):
    return 0.0 if rotation.represents_identity_rotation() else abs(float(np.degrees(rotation.get_euler_pole_and_angle()[1])))


def splice(young, old, age, hung=(), source=None, host=None):
    """The rotations of `young` up to `age` (Ma) and of `old` before it, as a new RotationFile.

    `hung` lists the plates that hold crust on both sides of the join: their older path is turned by one
    constant rotation so that they stand, just before the join, where the young model has them at the join.
    `source` maps such a plate to the plate of the old model whose path it takes (default: the plate of the
    same number). A plate of both models that is not listed takes the old rows as they are; a plate of the
    old model alone keeps all its rows; a plate of the young model alone ends at the join.
    `host` is for crust that the old model divides more finely than the young one: it maps a plate of the old
    model (a terrane) to the young plate that holds its crust. The terrane's older path is hung onto the place
    the host has at the join, and after the join the terrane rides on its host (if the young file has no rows
    for it), so that static polygons of the terrane can carry data older than the join.

    Returns (file, report). The report holds, by plate: `turned` (the angle in degrees by which the older
    path of a hung plate was turned; 0 where the two models agree at the join), `not_hung` (hung plates
    that could not be hung, with the reason), `tangled` (plates for which the young file holds two blocks
    of rows on one fixed plate for the same ages; they are closed at the join with what the model gives
    there, which is exact where plate and fixed plate have no rotation at the present day) and `alias`
    (old plate number -> new number under which the old model's own path is kept, for every plate whose
    path before the join is no longer the old model's; see `realias`)."""
    age = float(age)
    source = {int(k): int(v) for k, v in (source or {}).items()}
    host = {int(k): int(v) for k, v in (host or {}).items()}
    hung = {int(p) for p in hung}
    ys, os_ = young.sequences, old.sequences
    note = f" joined at {age:g} Ma (platepatch.splice)"
    at_join, before_join, turn, failed, tangled = {0: _IDENTITY}, {0: _IDENTITY}, {}, {}, []
    yb = {p: _blocks(rows) for p, rows in ys.items()}       # read once: a block is found again by being the same list
    ob = {p: _blocks(rows) for p, rows in os_.items()}

    def young_place(p):
        """Plate p at the join as the young rows have it, down the tree."""
        if p not in at_join:
            at_join[p] = None
            block = _side(yb.get(p, []), age, young=True)
            if block is not None and young_place(block[0].fixed) is not None:
                at_join[p] = young_place(block[0].fixed) * _at(block, age)[0]
        return at_join[p]

    def old_block(p):
        q = source.get(p, p) if p in hung else p
        return _side(ob.get(q, []), age, young=False)

    def target(p):
        """Where plate p has to stand just before the join: the young place of its host or its own; None if free."""
        if p in host:
            return young_place(host[p])
        return young_place(p) if p in hung else None

    def old_place(p):
        """Plate p just before the join in the joined file, down the tree; fills `turn` for plates that are hung."""
        if p not in before_join:
            before_join[p] = None
            block = old_block(p)
            if block is not None and old_place(block[0].fixed) is not None:
                as_written = old_place(block[0].fixed) * _at(block, age)[0]
                if target(p) is not None:
                    turn[p] = as_written.get_inverse() * target(p)
                    before_join[p] = target(p)
                else:
                    before_join[p] = as_written
        return before_join[p]

    def older_rows(p):
        """The rows of plate p before the join: the old model's, turned by the constant that hangs the plate on."""
        rows, block = [], old_block(p)
        if (p in hung or p in host) and (block is None or target(p) is None or old_place(p) is None):
            failed[p] = "no rotation at the join in the " + ("old" if block is None else "young" if target(p) is None else "old model down to the spin axis")
        if block is not None:
            old_place(p)
        c = turn.get(p)
        q = source.get(p, p) if p in hung else p
        for b in ob.get(q, []):                             # also the blocks that begin before the join without reaching it:
            if min(r.time for r in b) <= age < max(r.time for r in b):       # a plate the old model has only long before
                rotation, as_is = _at(b, age)
                if c is None and as_is is not None and q == p:
                    rows.append(as_is)
                else:
                    rows.append(_row(p, age, rotation if c is None else rotation * c, b[0].fixed, note))
            for r in b:
                if r.time > age:
                    rows.append(r if (c is None and q == p) else _row(p, r.time, _rotation(r) if c is None else _rotation(r) * c, r.fixed, r.comment + note))
        return rows

    out = collections.OrderedDict()
    for p in list(ys) + [q for q in os_ if q not in ys]:
        if p not in ys:
            if p in host and young_place(host[p]) is not None:       # a terrane of the old model: on its host after the join
                out[p] = [_row(p, 0.0, _IDENTITY, host[p], note + ": rides on its host"), _row(p, age, _IDENTITY, host[p], note + ": rides on its host")] + older_rows(p)
            else:                                           # a plate of the old model alone
                out[p] = list(os_[p])
            continue
        rows = []
        spans = [(b[0].fixed, min(r.time for r in b), max(r.time for r in b)) for b in yb[p]]
        twice = any(f1 == f2 and lo1 < hi2 and lo2 < hi1 for i, (f1, lo1, hi1) in enumerate(spans) for f2, lo2, hi2 in spans[i + 1:])
        if twice:                                           # two blocks on one fixed plate for the same ages: GPlates reads
            tangled.append(p)                               # them as one path, so the row at the join is what the model gives
        head, tail, reached = [], [], False               # rows up to and including the first block that reaches the join; rows after it
        for b in yb[p]:                                     # every block that reaches the join is closed there
            part = [r for r in b if r.time < age]
            if min(r.time for r in b) < age <= max(r.time for r in b):
                rotation, as_is = _at(b, age)
                if twice and as_is is None:
                    given = young.model.get_rotation(age, p, fixed_plate_id=b[0].fixed, use_identity_for_missing_plate_ids=False)
                    rotation = rotation if given is None else given
                part.append(as_is if as_is is not None else _row(p, age, rotation, b[0].fixed, note))
                (tail if reached else head).extend(part)
                reached = True
            else:
                (tail if reached else head).extend(part)
        older = older_rows(p)                               # they follow the block that reaches the join, so that no younger
                                                            # block of the file is read on into them
        rows = head + older + tail
        out[p] = rows
    # The boundary lines of the old model are carried by plate numbers too. Where a number now holds a path that is
    # turned, taken from another plate, or fixed to such a plate before the join, the old model's own path is kept
    # under a new number (an alias), rows as written, so that `realias` can leave the old boundaries where they were.
    changed = {p for p, c in turn.items() if _angle(c) > 1e-7 and p in os_} | {p for p in hung if source.get(p, p) != p and p in os_}
    grew = True
    while grew:
        grew = False
        for m, blocks in ob.items():
            if m not in changed and any(r.fixed in changed for b in blocks for r in b if r.time >= age):
                changed.add(m)
                grew = True
    used = set(ys) | set(os_) | {r.fixed for rows in list(ys.values()) + list(os_.values()) for r in rows}
    alias, k = {}, 99000000
    for m in sorted(changed):
        k += 1
        while k in used:
            k += 1
        alias[m] = k
    for m, a in alias.items():
        out[a] = [_renumber(r, a, alias.get(r.fixed, r.fixed)) for r in os_[m]]
    made = object.__new__(RotationFile)
    made.paths, made.sequences, made.other, made.model = [], out, list(young.other), None
    return made, dict(turned={p: _angle(c) for p, c in turn.items()}, not_hung=failed, tangled=tangled, alias=alias)


def young_side_differs(young, joined_path, age, times, tol_deg=0.001):
    """Plates that the joined file puts elsewhere than the young model at any of `times` (all younger than the
    join): [(plate, time, degrees)]. An empty list is the proof that the young model came through untouched."""
    joined = pygplates.RotationModel(str(joined_path))
    out = []
    for p, rows in young.sequences.items():
        lo, hi = min(r.time for r in rows), max(r.time for r in rows)
        for t in times:
            if not (lo <= t <= hi and t < age):
                continue
            a = young.model.get_rotation(float(t), p, use_identity_for_missing_plate_ids=False)
            b = joined.get_rotation(float(t), p, use_identity_for_missing_plate_ids=False)
            if a is None or b is None:
                if (a is None) != (b is None):
                    out.append((p, t, float("nan")))
                continue
            d = _angle(a * b.get_inverse())
            if d > tol_deg:
                out.append((p, t, d))
    return out


def cut(features, age, young, gap=0.01):
    """The features of one side of a join, each made to live on its side only.

    Of the young model (`young` true) a feature that ends before the join is kept and begins at the join at the
    earliest; of the old model a feature that begins before the join is kept and ends `gap` Myr before it, so
    that at the age of the join itself only the young model is resolved. A feature that lives wholly on the
    other side is left out. The features are changed in place and keep their IDs: plate polygons name their
    boundary lines by ID. Returns the list of those kept."""
    kept = []
    for f in features:
        begin, end = f.get_valid_time()
        if young:
            if end >= age:
                continue
            if begin > age:
                f.set_valid_time(age, end)
        else:
            if begin <= age + gap:
                continue
            if end < age + gap:
                f.set_valid_time(begin, age + gap)
        kept.append(f)
    return kept


def realias(features, alias):
    """The features of the old model put on the numbers that still hold the old model's own paths.

    Hanging a plate onto its young position turns the path of its number, and everything the old model fixes to
    it before the join turns with it. The crust is meant to; the old model's plate boundaries are not: they
    would part from their neighbours. `splice` keeps the old paths under the numbers in `alias`; this gives
    those numbers to the features of the old model (in place). Returns how many features were changed."""
    n = 0
    for f in features:
        hit = False
        # a spreading ridge is placed half-way between its left and right plates, not by its own plate number
        for get, put in ((f.get_reconstruction_plate_id, f.set_reconstruction_plate_id), (f.get_left_plate, f.set_left_plate),
                         (f.get_right_plate, f.set_right_plate), (f.get_conjugate_plate_id, f.set_conjugate_plate_id)):
            pid = get(None)
            if pid in alias:
                put(alias[pid])
                hit = True
        n += hit
    return n
