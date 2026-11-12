"""What the boundaries of a model do, as opposed to what they are called.

A boundary on which the two plates converge is a subduction zone, one on which
they move apart is a ridge, and the plate that subducts is the one that
approaches the boundary line faster: the overriding plate keeps its edge. The
functions here measure this on the resolved boundaries of a model and use it to
name the boundaries a package brings in, whose labels in the donor may be
missing or wrong.
"""
from __future__ import annotations

import collections

import numpy as np
import pygplates

R_KM = 6371.0
_SZ = pygplates.FeatureType.gpml_subduction_zone
_KINDS = {"subduction": pygplates.FeatureType.gpml_subduction_zone,
          "ridge": pygplates.FeatureType.gpml_mid_ocean_ridge,
          "transform": pygplates.FeatureType.gpml_transform}
_NAMES = {"SubductionZone": "subduction", "MidOceanRidge": "ridge", "Transform": "transform"}

Motion = collections.namedtuple("Motion", "km_ages convergence vote")
Motion.__doc__ = """Of one boundary feature over the ages looked at: length times number of ages, mean rate of
convergence across it in cm/yr (negative: divergence), and the vote on its polarity (positive: the
overriding plate is on the left)."""


def boundary_motion(features, rotation_model, ages, ids=None, anchor=0, spacing_deg=0.5, margin_cap=5.0):
    """Motion of every boundary feature (or of those in `ids`) at the given ages. Returns {feature ID: Motion}."""
    acc = collections.defaultdict(lambda: [0.0, 0.0, 0.0])
    for t in ages:
        snap = pygplates.TopologicalSnapshot(features, rotation_model, float(t), anchor_plate_id=anchor)
        for s in snap.calculate_plate_boundary_statistics(np.radians(spacing_deg), velocity_units=pygplates.VelocityUnits.cms_per_yr):
            fid = s.boundary_feature.get_feature_id().get_string()
            if (ids is not None and fid not in ids) or s.left_plate is None or s.right_plate is None:
                continue
            values = (s.convergence_velocity_orthogonal, s.boundary_velocity_orthogonal,
                      s.left_plate_velocity_orthogonal, s.right_plate_velocity_orthogonal)
            if any(v is None or v != v for v in values):
                continue
            conv, b, vl, vr = values
            # the normal points to the left plate: these are the speeds at which each plate approaches the line
            a_left, a_right = -(vl - b), vr - b
            w = s.boundary_length * R_KM
            a = acc[fid]
            a[0] += w
            a[1] += conv * w
            a[2] += np.sign(a_right - a_left) * w * min(abs(a_right - a_left), margin_cap)
    return {fid: Motion(a[0], a[1] / a[0], a[2] / a[0]) for fid, a in acc.items() if a[0] > 0}


def kind_of(motion, min_rate=0.5):
    """'subduction', 'ridge' or 'transform' from the mean rate of convergence in cm/yr."""
    return "subduction" if motion.convergence > min_rate else "ridge" if motion.convergence < -min_rate else "transform"


def name_boundaries(features, ids, motions, min_rate=0.5):
    """Name the boundaries in `ids` after what they do. Returns (features, report).

    A subduction zone without polarity is given the polarity its plates give it. A line without a boundary
    type (an unclassified feature) is replaced in the returned list by a feature of the type of its motion,
    with the same feature ID and properties. A line whose type disagrees with its motion keeps its type and
    is reported."""
    report, out = [], []
    polarity = pygplates.PropertyName.gpml_subduction_polarity
    for f in features:
        fid = f.get_feature_id().get_string()
        m = motions.get(fid)
        if fid not in ids or m is None or f.get_topological_geometry() is not None:
            out.append(f)
            continue
        label = f.get_name() or fid[-6:]
        declared = _NAMES.get(f.get_feature_type().get_name())
        does = kind_of(m, min_rate)
        side = "Left" if m.vote > 0 else "Right"
        if declared is None:
            g = pygplates.Feature(_KINDS[does], f.get_feature_id())
            for p in f:
                g.add(p.get_name(), p.get_value().clone(), verify_information_model=pygplates.VerifyInformationModel.no)
            if does == "subduction":
                g.set_enumeration(polarity, side, verify_information_model=pygplates.VerifyInformationModel.no)
            report.append(f"'{label}' ({f.get_feature_type().get_name()}) is a {does} by its motion "
                          f"({m.convergence:+.1f} cm/yr of convergence)" + (f", polarity {side}" if does == "subduction" else ""))
            out.append(g)
            continue
        if declared == "subduction" and f.get_enumeration(polarity, "Unknown") not in ("Left", "Right"):
            f.set_enumeration(polarity, side)
            report.append(f"'{label}': polarity {side} from the motion of its plates")
        if declared != does and abs(m.convergence) > min_rate:
            report.append(f"'{label}' is called a {declared} but is a {does} by its motion "
                          f"({m.convergence:+.1f} cm/yr of convergence): left as it is called")
        out.append(f)
    return out, report
