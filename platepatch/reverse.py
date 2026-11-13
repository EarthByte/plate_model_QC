"""A subduction zone reversed: the other plate goes down.

The trench of a subduction zone lies at the margin of the upper plate and moves with it; the ocean that is
being consumed belongs to the plate that goes down. When the geological record has the other plate going
down, three things change together: the polarity of the line; the plate that carries it, which is now the
plate that was going down; and with that the place of the line at every age before the ocean has closed,
since the trench now sits at the other margin of that ocean. The ocean floor between the two margins passes
to the other plate by itself, because the polygons of both plates are bounded by the line.

The line is not redrawn. At the age the ocean closes the two margins meet and both plates see the line in
the same place; the line as it lies at that age is handed to the other plate and carried back with it.
Where the ocean is widest, a neighbouring boundary that used to end at the line can stop short of it; such a
neighbour is drawn out at that end along its own trend, by no more than it takes (`meet`).
"""
import numpy as np
import pygplates

AFRICA = 701
_POLARITY = pygplates.PropertyName.gpml_subduction_polarity
_OTHER = {"Left": "Right", "Right": "Left"}


def reverse(features, feature_id, rotation_model, carrier, closed_at, anchor=AFRICA):
    """The subduction zone `feature_id` among `features` reversed over its whole life, in place.

    `carrier` is the plate that takes the line over (the plate that went down so far, or the block of it at
    whose margin the ocean closes); `closed_at` is the age (Ma) at which the ocean has closed, within the life
    of the line or at its end. Returns a line of text that says what was done. The feature keeps its ID, so
    every polygon that refers to it is resolved with the reversed line."""
    found = [f for f in features if f.get_feature_id().get_string() == feature_id]
    if len(found) != 1:
        raise ValueError(f"{len(found)} features carry the ID {feature_id}")
    f = found[0]
    polarity = f.get_enumeration(_POLARITY)
    if f.get_feature_type() != pygplates.FeatureType.gpml_subduction_zone or polarity not in _OTHER:
        raise ValueError(f"{f.get_name()!r} is not a subduction zone with a polarity")
    begin, end = f.get_valid_time()
    if not (end - 0.5 <= closed_at <= begin):
        raise ValueError(f"{closed_at:g} Ma lies outside the life of {f.get_name()!r} ({begin:g}-{end:g} Ma)")
    was = f.get_reconstruction_plate_id()
    old, new = (rotation_model.get_rotation(float(closed_at), int(p), anchor_plate_id=anchor, use_identity_for_missing_plate_ids=False)
                for p in (was, carrier))
    if old is None or new is None:
        raise ValueError(f"plate {was} or {carrier} has no rotation at {closed_at:g} Ma")
    hand_over = new.get_inverse() * old                  # from the present-day frame of the old carrier to that of the new
    f.set_geometry([hand_over * g for g in f.get_geometries()])
    f.set_reconstruction_plate_id(int(carrier))
    f.set_enumeration(_POLARITY, _OTHER[polarity])
    f.set_description((f.get_description() or "") + f" Reversed by platepatch: polarity {polarity} -> {_OTHER[polarity]}, "
                      f"carried by {carrier} instead of {was}, in the same place at {closed_at:g} Ma.")
    return (f"{f.get_name()} ({begin:g}-{end:g} Ma): polarity {polarity} -> {_OTHER[polarity]}; carried by {carrier} "
            f"instead of {was}; in the same place at {closed_at:g} Ma")


def _reconstructed(feature, rotation_model, t, anchor):
    out = []
    pygplates.reconstruct([feature], rotation_model, out, float(t), anchor_plate_id=anchor)
    return out[0].get_reconstructed_geometry() if out else None


def meet(features, feature_id, rotation_model, ages, limit_km=150.0, margin_km=25.0, anchor=AFRICA):
    """Neighbours of the line `feature_id` that stop short of it at any of `ages` are drawn out to meet it.

    A neighbour is a line that comes next to it in the section list of a polygon. Where the two do not cross
    at an age at which both exist, the end of the neighbour that lies nearer the line is drawn out along the
    trend of its last segment, by the largest shortfall found over the ages plus `margin_km`; at ages at which
    they cross already the added piece lies beyond the crossing and is cut off. A shortfall over `limit_km` is
    not mended. Returns lines of text that say what was done or left."""
    by_id = {f.get_feature_id().get_string(): f for f in features}
    line, near = by_id[feature_id], set()
    for f in features:
        tg = f.get_topological_geometry()
        if tg is None or not hasattr(tg, "get_boundary_sections"):
            continue
        ids = [s.get_property_delegate().get_feature_id().get_string() for s in tg.get_boundary_sections()]
        for i, fid in enumerate(ids):
            if fid == feature_id and len(ids) > 2:
                near.update({ids[i - 1], ids[(i + 1) % len(ids)]} - {feature_id})
    said = []
    for fid in sorted(near):
        n = by_id.get(fid)
        if n is None or not isinstance(n.get_geometry(), pygplates.PolylineOnSphere):
            continue
        short = {}                                           # end of the neighbour (0 or -1) -> largest shortfall, km
        for t in ages:
            if not (line.is_valid_at_time(float(t)) and n.is_valid_at_time(float(t))):
                continue
            a, b = _reconstructed(line, rotation_model, t, anchor), _reconstructed(n, rotation_model, t, anchor)
            if a is None or b is None or pygplates.GeometryOnSphere.distance(a, b) * 6371.0 < 1.0:
                continue
            ends = [pygplates.GeometryOnSphere.distance(b.get_points()[k], a) * 6371.0 for k in (0, -1)]
            k = 0 if ends[0] <= ends[1] else -1
            short[k] = max(short.get(k, 0.0), ends[k])
        for k, km in short.items():
            if km > limit_km:
                said.append(f"{n.get_name()} stops {km:.0f} km short of the line: not mended")
                continue
            pts = np.array([q.to_xyz() for q in n.get_geometry().get_points()])
            tip, back = (pts[0], pts[1]) if k == 0 else (pts[-1], pts[-2])
            along = tip - back - tip * float((tip - back) @ tip)       # the trend of the last segment, at the tip
            along /= np.linalg.norm(along)
            angle = (km + margin_km) / 6371.0
            new = np.cos(angle) * tip + np.sin(angle) * along
            pts = np.vstack([new, pts]) if k == 0 else np.vstack([pts, new])
            n.set_geometry(pygplates.PolylineOnSphere([tuple(q) for q in pts]))
            said.append(f"{n.get_name()} drawn out by {km + margin_km:.0f} km at its {'first' if k == 0 else 'last'} point (it stopped {km:.0f} km short)")
    return said
