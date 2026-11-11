"""Fast checks of the scoring machinery; no plate model needed.

Run from the plate_model_QC folder:  python tests/test_core.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from plateqc import criteria_data, criteria_kinematic, geo, paleomag, scoring  # noqa: E402


class _Model:
    """Stand-in for a plate model: a paleomagnetic frame and nothing else."""
    frame = "paleomag"
    paleomag_anchor = 0


def _cfg():
    """Minimal configuration: two model-only criteria of rank 1, a data criterion of rank 2, a mantle-
    frame criterion of rank 3."""
    return {"window_myr": 10, "time": {"step": 5},
            "scoring": {"evidence_half_count": 5},
            "criteria": {"a": {"rank": 1}, "b": {"rank": 1}, "c": {"rank": 2, "datasets": ["x"]},
                         "d": {"rank": 3, "frames": ["mantle"]}}}


def test_ramp():
    """The linear ramp between the tolerated and the failing value."""
    assert np.allclose(geo.ramp([0, 5, 15, 25, 40], 5, 25), [1, 1, 0.5, 0, 0])


def test_equal_area_grid_and_cells():
    """Grid nodes and declustering cells each cover the same area."""
    xyz = geo.fibonacci_sphere(20000)
    assert np.allclose(np.linalg.norm(xyz, axis=1), 1)
    assert abs(xyz[:, 2].mean()) < 1e-3                      # uniform in z = equal area
    lon, lat = geo.xyz_to_lonlat(xyz)
    counts = np.bincount(geo.cell_id(lon, lat, 10.0))
    assert counts.std() / counts.mean() < 0.15               # cells of equal area


def test_net_rotation_of_rigid_sphere():
    """The grid estimate recovers the rotation rate of a rigidly rotating shell."""
    r = geo.fibonacci_sphere(20000)
    omega = np.radians(0.37) * np.array([0.3, -0.5, 0.81]) / np.linalg.norm([0.3, -0.5, 0.81])
    v = np.cross(omega, r)                                   # rad/Myr
    est = 1.5 * np.cross(r, v).mean(axis=0)
    assert abs(np.degrees(np.linalg.norm(est)) - 0.37) < 1e-3


def test_paleolatitude_invariant_under_rotation():
    """The paleolatitude given by a site and its pole does not change when both are rotated together."""
    site = geo.lonlat_to_xyz([20.0], [35.0])[0]
    pole = geo.lonlat_to_xyz([150.0], [70.0])[0]
    lat_obs = 90 - np.degrees(np.arccos(site @ pole))
    k = np.array([0.2, 0.4, 0.9]) / np.linalg.norm([0.2, 0.4, 0.9])
    K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    R = np.eye(3) + np.sin(1.1) * K + (1 - np.cos(1.1)) * K @ K
    assert abs((90 - np.degrees(np.arccos((R @ site) @ (R @ pole)))) - lat_obs) < 1e-9


def test_rank_weights():
    """Rank weights sum to 1, tied ranks share a weight, frame-gated criteria receive none."""
    tab = scoring.criterion_table(_cfg(), _Model()).set_index("criterion")
    assert abs(tab["weight"].sum() - 1) < 1e-12
    assert tab.loc["a", "weight"] == tab.loc["b", "weight"] > tab.loc["c", "weight"]
    assert tab.loc["d", "weight"] == 0 and not tab.loc["d", "scored"]     # wrong frame


def test_quality_and_loss_bookkeeping():
    """The quality lost to the criteria adds up to 1 - Q, and a data criterion without data leaves Q to
    the others."""
    cfg, times = _cfg(), np.arange(0, 51, 5.0)
    crit = scoring.criterion_table(cfg, _Model())
    rows = []
    for t in times:
        rows += [(t, "a", 0.9, 1), (t, "b", 1.0, 1)]
        if t >= 20:
            rows.append((t, "c", 0.5, 10))                   # data only from 20 Ma back
    series = pd.DataFrame(rows, columns=["time", "criterion", "score", "n"])
    q = scoring.windowed_quality(series, crit, cfg, times).set_index("time")
    assert abs(q.loc[0, "Q"] - 0.95) < 1e-9                  # no data: internal criteria only
    assert q.loc[0, "coverage"] < q.loc[40, "coverage"] <= 1
    assert q.loc[40, "Q"] < q.loc[0, "Q"]
    loss = q[[c for c in q if c.startswith("loss_")]].sum(axis=1)
    assert np.allclose(loss, 1 - q["Q"])                     # losses add up to 1 - Q


def test_episodes_merge_through_time():
    """Issues closer than one window merge into one episode whose score is the integrated loss."""
    cfg = _cfg()
    base = dict(criterion="a", plate_a_id=101, plate_b_id=201, plate_a="A", plate_b="B", region="",
                feature="ridge", value=3.0, unit="cm/yr", extent=100.0, extent_unit="km", lon=0.0,
                lat=0.0, detail="x")
    issues = pd.DataFrame([dict(base, time=t, qloss=0.01) for t in (10, 15, 20, 60, 65)])
    ep = scoring.episodes(issues, cfg)
    assert len(ep) == 2
    assert ep.iloc[0]["t_old"] == 20 and ep.iloc[0]["t_young"] == 10
    assert abs(ep.iloc[0]["score"] - 0.03 * 5) < 1e-12


class _StageModel:
    """Two plates with prescribed angular velocities (rad/Myr) before and after 10 Ma."""

    def __init__(self, old, new):
        """`old` and `new` map plate ID to angular velocity before and after 10 Ma."""
        self.old, self.new = old, new

    def stage_omega(self, pid, t_old, t_young):
        """Angular velocity of the stage: `old` for stages ending at or before 10 Ma, `new` after."""
        return (self.old if t_young >= 10 else self.new)[int(pid)]


class _StageSnap:
    """Stand-in for a snapshot at 10 Ma with a large and a small plate on a 4000-node grid."""
    def __init__(self, model):
        """Build the grid and attach the stage model."""
        xyz = geo.fibonacci_sphere(4000)
        self.grid = pd.DataFrame({"x": xyz[:, 0], "y": xyz[:, 1], "z": xyz[:, 2],
                                  "pid": np.where(xyz[:, 2] >= -0.8, 1.0, 2.0), "network": False})
        self.grid["plate"] = np.where(self.grid["pid"] == 1, "large", "small")   # 90% and 10% of the surface
        self.model, self.t, self.dt = model, 10.0, 1.0
        self.cfg = {"model": {"max_age": 100}, "time": {"step": 1}}


def test_continuity_ignores_a_jump_of_the_reference_frame():
    """A change of rotation shared by all plates costs nothing and is reported as the frame jump."""
    p = {"ok_cm_yr": 5.0, "bad_cm_yr": 15.0}
    w = {1: np.array([0.0, 0.0, 0.004]), 2: np.array([0.003, 0.0, 0.0])}
    shift = np.array([0.0, 0.01, 0.0])                        # the same change for both plates
    row, issues = criteria_kinematic.kinematic_continuity(
        _StageSnap(_StageModel(w, {k: v + shift for k, v in w.items()})), p)
    assert row["score"] > 0.999 and not issues
    assert abs(row["frame_jump_deg_myr"] - np.degrees(0.01)) < 0.02


def test_continuity_finds_the_plate_that_jumps():
    """A change of one small plate is attributed to that plate and the losses add up to 1 - score."""
    p = {"ok_cm_yr": 5.0, "bad_cm_yr": 15.0}
    w = {1: np.array([0.0, 0.0, 0.004]), 2: np.array([0.003, 0.0, 0.0])}
    new = {1: w[1], 2: w[2] + np.array([0.0, 0.03, 0.0])}     # 0.03 rad/Myr: up to 19 cm/yr
    row, issues = criteria_kinematic.kinematic_continuity(_StageSnap(_StageModel(w, new)), p)
    assert row["score"] < 0.97 and row["jump_max"] > 10
    assert abs(sum(i["loss"] for i in issues) - (1 - row["score"])) < 1e-9
    assert max(issues, key=lambda i: i["loss"])["plate_a"] == "small"


def test_common_rotation_from_part_of_the_sphere():
    """The common rotation is exact on part of the sphere and equals the net rotation on all of it."""
    xyz = geo.fibonacci_sphere(3000)
    part = xyz[(xyz[:, 2] > 0.2) & (xyz[:, 0] > 0)]          # one eighth of the sphere, as continents would be
    w = np.array([0.002, -0.004, 0.003])
    assert np.allclose(criteria_kinematic.common_rotation(part, np.cross(w, part)), w, atol=1e-12)
    full = criteria_kinematic.common_rotation(xyz, np.cross(w, xyz))
    assert np.allclose(full, 1.5 * np.cross(xyz, np.cross(w, xyz)).mean(axis=0), atol=1e-5)


class _OverlapSnap:
    """Ten continental nodes, four of them in an overlap of plates 1 and 2 at different depths."""

    def __init__(self):
        """Ten continental nodes; the first four are covered by two plates."""
        xyz = geo.fibonacci_sphere(10)
        self.grid = pd.DataFrame({"x": xyz[:, 0], "y": xyz[:, 1], "z": xyz[:, 2], "cont_cover": 1})
        self.grid.loc[:3, "cont_cover"] = 2
        self.t = 100.0
        self.model = type("M", (), {"plate_name": staticmethod(lambda p: f"plate {p}")})()

    def continental_overlaps(self):
        """The overlap of plates 1 and 2 with depths of 50, 150, 225 and 400 km."""
        depth = np.full(10, np.nan)
        depth[:4] = [50.0, 150.0, 225.0, 400.0]
        return {(1, 2): [0, 1, 2, 3]}, depth


def test_overlap_is_judged_by_depth():
    """Shallow overlap is free; the score falls with the depth of the overlap."""
    row, issues = criteria_kinematic.continental_overlap(_OverlapSnap(), {"ok_km": 150, "bad_km": 300})
    assert abs(row["score"] - (1 - (0 + 0 + 0.5 + 1) / 10)) < 1e-12        # shallow overlap is free
    assert abs(row["overlap_pct"] - 40) < 1e-9 and abs(row["deep_overlap_pct"] - 20) < 1e-9
    assert len(issues) == 1 and abs(issues[0]["loss"] - 0.15) < 1e-12 and issues[0]["value"] == 400


def test_polar_mean_recovers_an_offset_axis_with_mixed_polarity():
    """The global mean pole recovers an axis 15 degrees from the spin axis from poles of mixed polarity."""
    rng = np.random.default_rng(1)
    axis = geo.lonlat_to_xyz([40.0], [75.0])[0]               # 15 deg from the spin axis
    u = axis + 0.08 * rng.standard_normal((300, 3))
    u /= np.linalg.norm(u, axis=1)[:, None]
    u[::2] *= -1                                              # every other pole has the other polarity
    mean, a95 = paleomag.polar_mean(u)
    off = np.degrees(np.arccos(mean @ axis))
    assert off < 1.5 and a95 < 2.0
    assert abs(np.degrees(np.arccos(mean[2])) - 15.0) < 1.5


def test_latitude_belts():
    """Poleward and equatorward limits of the lithology belts ramp as specified."""
    arid = {"max_ok_deg": 45, "max_bad_deg": 60}
    cold = {"min_ok_deg": 40, "min_bad_deg": 20}
    assert np.allclose(criteria_data._belt_score(np.array([10.0, 45.0, 52.5, 60.0, 80.0]), arid),
                       [1, 1, 0.5, 0, 0])
    assert np.allclose(criteria_data._belt_score(np.array([80.0, 40.0, 30.0, 20.0, 5.0]), cold),
                       [1, 1, 0.5, 0, 0])


if __name__ == "__main__":
    tests = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    for t in tests:
        t()
        print("ok  ", t.__name__)
    print(f"{len(tests)} tests passed")
