"""Rotation files as sequences, and patches between them.

A rotation file holds, for every moving plate, a sequence of total rotations
relative to a fixed plate. `RotationFile` keeps the lines of each sequence as
they are written, so that a patched file differs from its base only in the
sequences that were meant to change.
"""
from __future__ import annotations

import collections
from pathlib import Path

import numpy as np
import pygplates

AFRICA = 701


class Row(collections.namedtuple("Row", "pid time lat lon angle fixed comment raw", defaults=(None,))):
    """One line of a rotation file; `raw` is the line as it was read (None for a row made here)."""

    def text(self):
        if self.raw is not None:
            return self.raw
        return (f"{self.pid:>7d} {self.time:9.4f} {self.lat:9.4f} {self.lon:10.4f} {self.angle:10.4f} "
                f"{self.fixed:>7d} !{self.comment}")


class RotationFile:
    """The sequences of one or more rotation files, in file order."""

    def __init__(self, paths):
        self.paths = [str(p) for p in ([paths] if isinstance(paths, (str, Path)) else paths)]
        self.sequences = collections.OrderedDict()          # pid -> [Row]
        self.other = []                                     # lines that are not rotations (kept)
        for p in self.paths:
            for line in Path(p).read_text(encoding="utf-8", errors="replace").splitlines():
                row = self._parse(line)
                if row is None:
                    if line.strip():
                        self.other.append(line)
                else:
                    self.sequences.setdefault(row.pid, []).append(row)
        self.model = pygplates.RotationModel(self.paths)

    @staticmethod
    def _parse(line):
        body, _, comment = line.partition("!")
        a = body.split()
        if len(a) < 6:
            return None
        try:
            return Row(int(a[0]), float(a[1]), float(a[2]), float(a[3]), float(a[4]), int(a[5]), comment.rstrip(),
                       line.rstrip())
        except ValueError:
            return None

    def fixed_plates(self, pid, t_young=None, t_old=None):
        """Fixed plates of the sequence of `pid`, optionally only those in use between two ages."""
        rows = self.sequences.get(pid, [])
        if t_young is not None:
            rows = [r for r in rows if t_young <= r.time <= t_old] or rows
        return sorted({r.fixed for r in rows})

    def span(self, pid):
        rows = self.sequences[pid]
        return min(r.time for r in rows), max(r.time for r in rows)

    def relative(self, t, pid, fixed=AFRICA):
        """Total rotation of `pid` relative to `fixed` at `t`, or None if either has no rotation."""
        return self.model.get_rotation(float(t), int(pid), fixed_plate_id=int(fixed),
                                       use_identity_for_missing_plate_ids=False)

    def write(self, path):
        lines = [r.text() for rows in self.sequences.values() for r in rows]
        Path(path).write_text("\n".join(lines + self.other) + "\n", encoding="utf-8")


def angle_between(a, b):
    """Angle in degrees of the rotation that separates two total rotations (0 when both are None)."""
    if a is None or b is None:
        return 0.0 if a is b else float("inf")
    d = a * b.get_inverse()
    return 0.0 if d.represents_identity_rotation() else float(np.degrees(abs(d.get_euler_pole_and_angle()[1])))


def largest_difference(a, b, pid, times, fixed=AFRICA):
    """Largest angle in degrees between the motions of `pid` relative to `fixed` in two rotation files."""
    return max((angle_between(a.relative(t, pid, fixed), b.relative(t, pid, fixed)) for t in times), default=0.0)


def closure(base, donor, plate_ids, times, tol_deg=0.01):
    """The plates that have to be taken together with `plate_ids`.

    A donor sequence can be placed in the base only if the plate it is fixed to
    moves in the base as it does in the donor. Where it does not (the fixed
    plate is new, or moves differently), that plate joins the group, and so on
    up the tree. Returns (group, reasons): reasons maps each added plate to the
    plate that needed it and to why."""
    group, reasons, todo = set(), {}, list(plate_ids)
    while todo:
        pid = todo.pop()
        if pid in group:
            continue
        if pid not in donor.sequences:
            raise KeyError(f"plate {pid} has no sequence in the donor")
        group.add(pid)
        for fx in donor.fixed_plates(pid):
            if fx in (0, pid) or fx in group:
                continue
            if fx not in base.sequences:
                reasons[fx] = (pid, "not in the base")
                todo.append(fx)
            else:
                diff = largest_difference(base, donor, fx, times)
                if diff > tol_deg:
                    reasons[fx] = (pid, f"moves differently in the base (up to {diff:.2f} deg relative to Africa)")
                    todo.append(fx)
    return sorted(group), reasons


def patch(base, donor, plate_ids, africa=AFRICA, step=1.0):
    """Place the donor sequences of `plate_ids` in the base; returns the patched file, ready to `write`.

    A sequence tied to plate 0 is tied to the frame of its own file. It is
    rewritten relative to Africa with the donor's rotations, so that the plate
    keeps its motion relative to Africa and takes whichever absolute frame the
    base has. The donor is sampled at the ages of the rows and every `step` Myr
    between them, because a path that is smooth in one frame is not the
    interpolation of its end points in another."""
    def tied(pid, time, comment):
        rot = donor.relative(time, pid, africa)
        lat, lon, ang = (90.0, 0.0, 0.0) if rot.represents_identity_rotation() else \
            rot.get_lat_lon_euler_pole_and_angle_degrees()
        return Row(pid, time, lat, lon, ang, africa, comment + " (re-tied to Africa by platepatch)")

    out = collections.OrderedDict((pid, list(rows)) for pid, rows in base.sequences.items())
    for pid in plate_ids:
        rows, previous = [], None
        for r in donor.sequences[pid]:
            if r.fixed != 0:
                rows.append(r)
            else:
                if previous is not None and previous.fixed == 0:
                    t = (np.floor(previous.time / step) + 1) * step
                    while t < r.time - 1e-9:
                        rows.append(tied(pid, float(t), r.comment))
                        t += step
                rows.append(tied(pid, r.time, r.comment))
            previous = r
        out[pid] = rows
    patched = object.__new__(RotationFile)
    patched.paths, patched.sequences, patched.other, patched.model = [], out, list(base.other), None
    return patched


def verify(base, patched_path, plate_ids, times, tol_deg=0.001, africa=AFRICA):
    """Every plate of the base outside `plate_ids` must move as before relative to Africa, and Africa
    as before in the frame of the file. Returns the list of plates that moved (empty when the patch is clean)."""
    new = RotationFile(patched_path)
    moved = []
    for pid in base.sequences:
        if pid in plate_ids:
            continue
        fixed = 0 if pid == africa else africa
        d = max((angle_between(base.model.get_rotation(float(t), pid, fixed_plate_id=fixed, use_identity_for_missing_plate_ids=False),
                               new.model.get_rotation(float(t), pid, fixed_plate_id=fixed, use_identity_for_missing_plate_ids=False))
                 for t in times), default=0.0)
        if d > tol_deg:
            moved.append((pid, d))
    return moved


def frame_rotations(ages, rates):
    """Finite rotations of the frame at whole ages from angular velocities added to it.

    `ages` (Ma, increasing) and `rates` (one vector per age, degrees/Myr, in the coordinates of the model
    as it stands) say how fast the whole lithosphere is to turn, forward in time, in addition to what it
    does. Outside the ages given the rate is zero. Returns {age: FiniteRotation} for every whole age from
    the youngest to the oldest given: the rotation F by which every total rotation of that age is to be
    multiplied, F(t) R(t). Beyond the oldest age F stays what it is there."""
    ages, rates = np.asarray(ages, float), np.radians(np.asarray(rates, float))
    young, old = int(np.floor(ages.min())), int(np.ceil(ages.max()))
    out = {young: pygplates.FiniteRotation.create_identity_rotation()}
    for t in range(young + 1, old + 1):
        w = np.array([np.interp(t - 0.5, ages, rates[:, k], left=0.0, right=0.0) for k in range(3)])
        before = out[t - 1]
        size = float(np.linalg.norm(w))
        if size < 1e-12:
            out[t] = before
            continue
        # the rate is given in the model as it stands; by age t that model has itself been turned by F
        axis = before * pygplates.PointOnSphere(*(w / size))
        out[t] = pygplates.FiniteRotation(axis, -size) * before
    return out


def reframe(base, frame, anchor=0):
    """The base with its absolute frame turned: every plate keeps its motion relative to every other.

    `frame` maps whole ages to the rotation F of that age (see `frame_rotations`); younger than its
    youngest age nothing changes, older than its oldest the last F holds. Only the rows tied to the anchor
    are rewritten, and rows are added at every whole age inside the span, because a path that is turned by
    a changing rotation is not the interpolation of its end points. Returns the new RotationFile."""
    young, old = min(frame), max(frame)
    identity = pygplates.FiniteRotation.create_identity_rotation()

    def turn(t):
        return identity if t <= young else frame[old] if t >= old else frame[int(t)] if float(t).is_integer() else None

    def row(pid, t, comment):
        f = turn(t)
        if f is None:                                        # between two whole ages: half-way in the frame as well
            lo, hi = frame[int(np.floor(t))], frame[int(np.ceil(t))]
            f = pygplates.FiniteRotation.interpolate(lo, hi, np.floor(t), np.ceil(t), t)
        rot = f * base.model.get_rotation(float(t), pid, fixed_plate_id=anchor)
        lat, lon, ang = (90.0, 0.0, 0.0) if rot.represents_identity_rotation() else rot.get_lat_lon_euler_pole_and_angle_degrees()
        return Row(pid, float(t), lat, lon, ang, anchor, comment)

    out = collections.OrderedDict()
    for pid, rows in base.sequences.items():
        new = []
        for i, r in enumerate(rows):
            if r.fixed != anchor or r.time <= young:
                new.append(r)
                continue
            prev = rows[i - 1] if i else None
            if prev is not None and prev.fixed == anchor and prev.time < r.time:
                for t in range(int(np.floor(max(prev.time, young - 1))) + 1, int(np.ceil(min(r.time, old + 1)))):
                    if prev.time < t < r.time:
                        new.append(row(pid, t, r.comment + " (frame turned by platepatch)"))
            new.append(row(pid, r.time, r.comment + " (frame turned by platepatch)"))
        out[pid] = new
    turned = object.__new__(RotationFile)
    turned.paths, turned.sequences, turned.other, turned.model = [], out, list(base.other), None
    return turned


def ride(base, plates, carrier, youngest, africa=AFRICA):
    """The base with `plates` moving with `carrier` from `youngest` back in time.

    Each of the plates keeps, at every older age, the place it has relative to the carrier at `youngest`;
    younger than that nothing changes. A plate that hangs from one of them over those ages keeps its own
    motion: its rows on that plate are rewritten relative to Africa at every whole age. Returns the new
    RotationFile; `verify` with `plates` shows that no other plate has moved."""
    plates = [int(p) for p in plates]

    def row(pid, t, rot, fixed, comment):
        lat, lon, ang = (90.0, 0.0, 0.0) if rot.represents_identity_rotation() else rot.get_lat_lon_euler_pole_and_angle_degrees()
        return Row(pid, float(t), lat, lon, ang, fixed, comment)

    out = collections.OrderedDict()
    for pid, rows in base.sequences.items():
        if pid in plates:
            new = [r for r in rows if r.time < youngest]
            at = [r for r in rows if r.time == youngest]
            fixed = new[-1].fixed if new else (at[0].fixed if at else None)
            if fixed is not None:                            # the last row of the motion that is kept
                same = [r for r in at if r.fixed == fixed]
                new.append(same[0] if same else row(pid, youngest, base.relative(youngest, pid, fixed), fixed,
                                                    " interpolated by platepatch"))
            hold = base.relative(youngest, pid, carrier)
            end = max(max(r.time for r in rows), youngest + 1.0)
            note = f" rides with {carrier} from {youngest:g} Ma back (platepatch)"
            new += [row(pid, youngest, hold, carrier, note), row(pid, end, hold, carrier, note)]
            out[pid] = new
            continue
        new = []
        for i, r in enumerate(rows):
            prev = rows[i - 1] if i else None
            on_rider = r.fixed in plates and r.time > youngest and prev is not None and prev.fixed == r.fixed
            if not on_rider:
                new.append(r)
                continue
            # the stage prev -> r lies on a plate that now moves differently: the same motion through Africa
            start = max(prev.time, youngest)
            note = r.comment + f" (kept as it was while {r.fixed} rides with {carrier}: platepatch)"
            ages = [start] + [float(t) for t in range(int(np.floor(start)) + 1, int(np.ceil(r.time)))] + [r.time]
            kept = [(t, base.relative(t, pid, africa)) for t in ages]
            kept = [(t, rot) for t, rot in kept if rot is not None]   # beyond the reach of its parents there is no motion to keep
            if not kept:
                new.append(r)
                continue
            if start > prev.time:
                new.append(row(pid, start, base.relative(start, pid, r.fixed), r.fixed, r.comment))
            elif new and new[-1] is prev and i >= 2 and rows[i - 2].time == prev.time:
                new.pop()                                    # prev only opened this stage at a cross-over
            new += [row(pid, t, rot, africa, note) for t, rot in kept]
            if kept[-1][0] < r.time:
                new.append(r)
        out[pid] = new
    ridden = object.__new__(RotationFile)
    ridden.paths, ridden.sequences, ridden.other, ridden.model = [], out, list(base.other), None
    return ridden


def retime(base, plates, young, old, new_young):
    """The base with the motion of `plates` between `young` and `old` run between `new_young` and `old`.

    Each of the plates takes, relative to the plate its rows are fixed to, the path it took before, but
    earlier and faster: what it did between `young` and `old` (Ma, `young` < `new_young` < `old`) it now does
    between `new_young` and `old`, and from `new_young` to `young` it holds the place it has at `young`.
    Younger than `young` and older than `old` nothing changes. A plate that hangs from one of them follows
    it; if it is listed too, its own motion on that plate is run early in the same way, so that the two stay
    in step. The rows of a listed plate must be fixed to one plate over the span. Returns the new
    RotationFile; `descendants` names the plates that move with the listed ones."""
    if not young < new_young < old:
        raise ValueError("retime needs young < new_young < old")
    plates = [int(p) for p in plates]
    note = f" motion of {young:g}-{old:g} Ma run at {new_young:g}-{old:g} Ma (platepatch)"

    def row(pid, t, rot, fixed, comment):
        lat, lon, ang = (90.0, 0.0, 0.0) if rot.represents_identity_rotation() else rot.get_lat_lon_euler_pole_and_angle_degrees()
        return Row(pid, float(t), lat, lon, ang, fixed, comment)

    out = collections.OrderedDict()
    for pid, rows in base.sequences.items():
        if pid not in plates:
            out[pid] = list(rows)
            continue
        before, after = [r for r in rows if r.time < young], [r for r in rows if r.time > old]
        span = [r for r in rows if young <= r.time <= old]
        fixed = {r.fixed for r in span + before[-1:] + after[:1]}
        if len(fixed) != 1:
            raise ValueError(f"plate {pid} is fixed to {sorted(fixed)} between {young:g} and {old:g} Ma: retime needs one")
        fixed = fixed.pop()
        at_young, at_old = base.relative(young, pid, fixed), base.relative(old, pid, fixed)
        if at_young is None or at_old is None:
            raise ValueError(f"plate {pid} has no rotation at {young:g} or {old:g} Ma")
        new = before + [row(pid, young, at_young, fixed, note), row(pid, new_young, at_young, fixed, note)]
        for r in span:
            if young < r.time < old:
                t = round(new_young + (r.time - young) * (old - new_young) / (old - young), 2)
                new.append(Row(pid, t, r.lat, r.lon, r.angle, fixed, r.comment + f" (was at {r.time:g} Ma;{note})"))
        out[pid] = new + [row(pid, old, at_old, fixed, note)] + after
    made = object.__new__(RotationFile)
    made.paths, made.sequences, made.other, made.model = [], out, list(base.other), None
    return made


def descendants(base, plates, young, old):
    """The plates that hang, directly or through others, from any of `plates` between two ages."""
    found, grew = set(int(p) for p in plates), True
    while grew:
        grew = False
        for pid, rows in base.sequences.items():
            if pid not in found and any(a.fixed == b.fixed and a.fixed in found and a.time <= old and b.time >= young
                                        for a, b in zip(rows, rows[1:])):          # a stage on one of them meets the span
                found.add(pid)
                grew = True
    return sorted(found - set(int(p) for p in plates))
