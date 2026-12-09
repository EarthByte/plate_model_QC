"""Fast checks of the scoring machinery; no plate model needed.

Run from the plate_model_QC folder:  python tests/test_core.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from plateqc import compare, criteria_data, criteria_kinematic, geo, mantle, paleomag, scoring  # noqa: E402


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


def test_declination_misfit_of_a_turned_plate():
    """A plate turned about its own site keeps its paleolatitude; the declination misfit is the angle of the turn,
    negative for a plate turned clockwise of where its pole puts it, whichever polarity the pole has. The tolerance
    is asin(sin A95 / cos latitude) and is not defined for a site within A95 of its pole."""
    import numpy as np
    from plateqc import geo
    from plateqc.criteria_data import declination_misfit

    def rodrigues(k, th):
        k = k / np.linalg.norm(k)
        K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
        return np.eye(3) + np.sin(th) * K + (1 - np.cos(th)) * K @ K
    site = geo.lonlat_to_xyz(np.array([110.0]), np.array([40.0]))
    north = np.array([[0.0, 0.0, 1.0]])
    for turn in (30.0, -50.0, 0.0):                           # degrees clockwise, seen from above
        R = rodrigues(site[0], np.radians(-turn))
        for sign in (1.0, -1.0):
            d, tol = declination_misfit((R @ site.T).T, sign * (R @ north.T).T, np.array([40.0]), np.array([sign * 40.0]), np.array([5.0]))
            assert abs(d[0] + turn) < 1e-6, (turn, sign, d)
            assert abs(tol[0] - np.degrees(np.arcsin(np.sin(np.radians(5.0)) / np.cos(np.radians(40.0))))) < 1e-9
    d, tol = declination_misfit(site, north, np.array([40.0]), np.array([87.0]), np.array([5.0]))
    assert np.isnan(tol[0])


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


class _CrustSnap(_OverlapSnap):
    """Ten continental nodes; nodes 0-3 belong to block 5 moving inside plate 7."""

    def crust_against_plate(self, min_cm_yr=0.0):
        t = pd.DataFrame({"node": [0, 1, 2, 3], "block": 5, "plate": 7,
                          "speed": [1.0, 6.0, 12.0, 20.0], "inner_km": [300.0, 300.0, 300.0, 50.0]})
        return t[t["speed"] > min_cm_yr]


def test_crust_on_plate_scores_blocks_moving_through_their_plate():
    """Speed above the tolerance counts by continental area; a margin near the outline is free."""
    snap = _CrustSnap()
    snap.grid["cont_cover"] = 1
    row, issues = criteria_kinematic.crust_on_plate(snap, {"ok_cm_yr": 2.0, "bad_cm_yr": 10.0, "edge_km": 100})
    assert abs(row["score"] - (1 - (0.5 + 1.0) / 10)) < 1e-12
    assert abs(row["moving_pct"] - 20) < 1e-9
    assert len(issues) == 1 and issues[0]["plate_a_id"] == 5 and issues[0]["plate_b_id"] == 7
    assert abs(issues[0]["loss"] - 0.15) < 1e-12 and issues[0]["value"] == 9.0


class _SlitSnap:
    """Two plates and a slit: plate 1 runs along a line there and back to reach a plate (3) that lies inside it, so
    the line has plate 1 on both sides. A slit is not a plate boundary."""
    def __init__(self, slit_left=1.0, slit_right=1.0):
        n = 100
        self.grid = pd.DataFrame({"located": np.ones(n, bool), "cover": np.ones(n, int)})
        self.boundaries = pd.DataFrame({
            "length_km": [500.0, 500.0, 200.0],
            "left_pid": [1.0, 1.0, slit_left], "right_pid": [2.0, 3.0, slit_right],
            "ftype": ["MidOceanRidge", "Transform", "UnclassifiedFeature"],
            "fname": ["ridge", "ring of plate 3", "bridge"], "fid": ["a", "b", "c"],
            "left_name": ["", "", ""], "right_name": ["", "", ""]})
        xyz = geo.lonlat_to_xyz(np.array([0.0, 10.0, 5.0]), np.array([0.0, 50.0, 25.0]))
        self.boundaries["x"], self.boundaries["y"], self.boundaries["z"] = xyz[:, 0], xyz[:, 1], xyz[:, 2]
        self.trenches = pd.DataFrame({"length_km": [], "over_sign": []})
        self.plates, self.networks, self.t = [None, None, None], [], 10.0

    def overlap_pairs(self):
        return {}


def test_a_slit_with_one_plate_on_both_sides_is_not_a_one_sided_boundary():
    """The line along which a plate reaches a plate inside it (pygplates has no polygon with holes) has the same plate
    on both sides: topology must not count it as a boundary with a plate on one side only; a line with no plate on
    one side must be counted."""
    p = {"gap_overlap_ok": 0.0, "gap_overlap_bad": 0.05}
    row, issues = criteria_kinematic.topology(_SlitSnap(), p)
    assert row["one_sided_boundary_pct"] == 0.0 and row["score"] == 1.0 and not issues, row
    row, issues = criteria_kinematic.topology(_SlitSnap(slit_right=np.nan), p)
    assert abs(row["one_sided_boundary_pct"] - 100 * 200 / 1200) < 1e-9 and row["score"] < 1.0, row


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


class _SpinModel:
    """Stand-in for a plate model in which every plate turns about the spin axis at 1 deg/Myr, eastward
    back in time."""
    frame = "mantle"
    anchor = 0

    def rotation(self, t, pid, anchor=None):
        """Rotation about the spin axis by t degrees."""
        a = np.radians(t)
        return np.array([[np.cos(a), -np.sin(a), 0], [np.sin(a), np.cos(a), 0], [0, 0, 1]])

    def plate_name(self, pid):
        """Name of a plate."""
        return f"plate {int(pid)}"


def _square(lon, lat, half=1.0):
    """Outline of a small square around a point, as unit vectors."""
    return geo.lonlat_to_xyz([lon - half, lon + half, lon + half, lon - half],
                             [lat - half, lat - half, lat + half, lat + half])


def _provinces():
    """Two volcanic provinces of one hot spot at (30 E, 0 N): a chain segment that the model carries
    onto the hot spot at its age of 20 Ma, and one of 40 Ma that ends up 10 degrees short of it."""
    rows = []
    for label, age, lon in (("TEST CHAIN A", 20.0, 10.0), ("TEST CHAIN B", 40.0, -20.0)):
        x, y, z = geo.lonlat_to_xyz([lon], [0.0])[0]
        rows.append(dict(ds="vp", id=label, label=label, age=age, t_near=age, in_range=True, pid=1.0,
                         lon=lon, lat=0.0, x=x, y=y, z=z, region="test", ring=_square(lon, 0.0)))
    assoc = pd.DataFrame({"hotspot": ["Test"], "lon": [30.0], "lat": [0.0], "class": ["trail"],
                          "keyword": ["TEST CHAIN"]})
    p = {"datasets": ["vp"], "min_age_myr": 1, "classes": {"trail": {"ok_km": 500, "bad_km": 1500}}}
    return {"vp": pd.DataFrame(rows)}, assoc, p


def test_hotspot_distance_and_losses():
    """A province carried onto its hot spot scores 1; one that misses is scored by its distance, and the
    losses of the issues add up to 1 - score."""
    data, assoc, p = _provinces()
    series, issues, tab = criteria_data.score_hotspots(_SpinModel(), data, p, np.array([0.0, 20.0, 40.0]), assoc)
    tab = tab.set_index("label")
    assert tab.loc["TEST CHAIN A", "dist"] < 1.0 and tab.loc["TEST CHAIN A", "p"] == 1.0
    deg = geo.EARTH_RADIUS_KM * np.radians(1.0)
    assert abs(tab.loc["TEST CHAIN B", "dist"] - 9 * deg) < 2.0          # 10 deg less the half-width
    s = series.set_index("time")["score"]
    assert s[20.0] == 1.0 and abs(s[40.0] - (1500 - 9 * deg) / 1000) < 0.01
    assert len(issues) == 1 and abs(issues[0]["loss"] - (1 - s[40.0])) < 1e-12


def test_hotspot_drift_allowance_and_age_limit():
    """The allowance for hot-spot motion is taken off the distance before it is judged, and a polygon
    older than the age limit of its chain is not used."""
    data, assoc, p = _provinces()
    deg = geo.EARTH_RADIUS_KM * np.radians(1.0)
    series, _, tab = criteria_data.score_hotspots(_SpinModel(), data, dict(p, drift_cm_yr=1.0),
                                                  np.array([0.0, 20.0, 40.0]), assoc)
    assert abs(series.set_index("time")["score"][40.0] - (1500 - (9 * deg - 400)) / 1000) < 0.01
    assert abs(tab.set_index("label").loc["TEST CHAIN B", "tol_km"] - 900) < 1e-9
    series, _, tab = criteria_data.score_hotspots(_SpinModel(), data, p, np.array([0.0, 20.0, 40.0]),
                                                  assoc.assign(max_age=30.0))
    assert list(tab["label"]) == ["TEST CHAIN A"] and list(series["time"]) == [20.0]


def test_hotspot_test_sees_a_turned_frame():
    """Turning the hot spots by 20 degrees takes the credit from a province that fitted."""
    data, assoc, p = _provinces()
    series, _, _ = criteria_data.score_hotspots(_SpinModel(), data, p, np.array([0.0, 20.0, 40.0]), assoc,
                                                shift_deg=20.0)
    assert series.set_index("time")["score"][20.0] < 0.1


class _SpreadModel:
    """Stand-in for a plate model with two plates that the reconstruction turns about the spin axis by
    +t and -t degrees: an ocean that opens symmetrically about the meridian 0."""
    anchor = 0

    def rotation(self, t, pid, anchor=None):
        """Plate 1 turns west and plate 2 east by t degrees going back in time."""
        a = np.radians(-t if pid == 1 else t)
        return np.array([[np.cos(a), -np.sin(a), 0], [np.sin(a), np.cos(a), 0], [0, 0, 1]])

    def plate_name(self, pid):
        """Name of a plate."""
        return f"plate {int(pid)}"


def _isochrons(offset_deg):
    """Isochrons of 20 Ma on both plates, 20 degrees either side of the ridge; the one on plate 2 is
    misplaced by `offset_deg`."""
    lat = np.arange(-10.0, 10.5, 0.5)
    rows = []
    for pid, conj, lon in ((1, 2, 20.0), (2, 1, -20.0 + offset_deg)):
        xyz = geo.lonlat_to_xyz(np.full(len(lat), lon), lat)
        for v in xyz:
            rows.append(dict(ds="iso", label="test isochron", age=20.0, t_near=20.0, in_range=True,
                             pid=float(pid), conj=conj, x=v[0], y=v[1], z=v[2], region="test"))
    return {"iso": pd.DataFrame(rows)}


def test_conjugate_isochrons_meet_at_the_ridge():
    """Conjugate isochrons that the model closes exactly score 1; a misfit of 3 degrees is scored by
    its distance and reported as one issue that carries the whole loss."""
    p = {"datasets": ["iso"], "max_age_myr": 180, "ok_km": 100, "bad_km": 500}
    series, issues, tab = criteria_data.score_isochrons(_SpreadModel(), _isochrons(0.0), p, np.array([20.0]))
    assert tab["dist"].iloc[0] < 1e-6 and series["score"].iloc[0] == 1.0 and not issues
    series, issues, tab = criteria_data.score_isochrons(_SpreadModel(), _isochrons(3.0), p, np.array([20.0]))
    d = 3 * geo.EARTH_RADIUS_KM * np.radians(1.0)
    assert abs(tab["dist"].iloc[0] - d) < 15 and abs(series["score"].iloc[0] - (500 - tab["dist"].iloc[0]) / 400) < 1e-9
    assert len(issues) == 1 and abs(issues[0]["loss"] - (1 - series["score"].iloc[0])) < 1e-12


def test_isochrons_drawn_for_subducted_floor_are_not_observations():
    """A pair of which neither isochron lies on floor of its own age today is left out; one observed side is
    enough; without the column every pair counts (decision 50)."""
    p = {"datasets": ["iso"], "max_age_myr": 180, "ok_km": 100, "bad_km": 500}
    data = _isochrons(3.0)
    data["iso"]["observed"] = False
    series, issues, tab = criteria_data.score_isochrons(_SpreadModel(), data, p, np.array([20.0]))
    assert not len(series) and not issues and not len(tab)
    data["iso"].loc[data["iso"]["pid"] == 1.0, "observed"] = True
    series, issues, tab = criteria_data.score_isochrons(_SpreadModel(), data, p, np.array([20.0]))
    assert len(tab) == 1 and len(issues) == 1
    series, issues, tab = criteria_data.score_isochrons(_SpreadModel(), data, dict(p, require_observed_side=False), np.array([20.0]))
    assert len(tab) == 1
    grid = (np.arange(-180.0, 180.5, 1.0), np.arange(-90.0, 90.5, 1.0), np.full((181, 361), np.nan))
    grid[2][95:106, 190:211] = 20.0                          # floor of 20 Ma at 10-30 E, 5-15 N
    from plateqc import datasets
    assert np.allclose(datasets._sample_grid(grid, [20.0, 20.2], [10.0, 9.8]), 20.0) and np.isnan(datasets._sample_grid(grid, [-20.0], [10.0])[0])


def test_comparison_uses_what_the_runs_share():
    """A comparison keeps the criteria scored in every run and the times evaluated in every run, and
    gives the common set weights that sum to 1."""
    def run(crit, weights, times):
        """Minimal tables of a run."""
        return dict(criteria=pd.DataFrame({"criterion": crit, "rank": [1, 2, 3][:len(crit)],
                                           "data": [False] * len(crit), "weight": weights}),
                    quality=pd.DataFrame({"time": times}))
    a = run(["x", "y", "z"], [0.6, 0.3, 0.1], [0.0, 5.0, 10.0, 15.0])
    b = run(["x", "y", "z"], [0.7, 0.0, 0.3], [5.0, 10.0, 15.0, 20.0])      # y not scored in this run
    crit, times, scored = compare.common_basis([a, b])
    assert list(crit["criterion"]) == ["x", "z"] and abs(crit["weight"].sum() - 1) < 1e-12
    assert crit["weight"].iloc[0] > crit["weight"].iloc[1] and list(times) == [5.0, 10.0, 15.0]


def test_weighting_is_a_choice_of_the_user():
    """Ranks and weights given by the user change the weights; a weight of 0 leaves a criterion out; a
    finished run is reweighted from its own scores without evaluating anything again."""
    import json, tempfile, yaml
    w = scoring.parse_weighting(["c=1"], ["a=0", "b=0.5"])
    assert w == {"c": {"rank": 1.0}, "a": {"weight": 0.0}, "b": {"weight": 0.5}}
    for bad in (["a"], ["a=-1"]):
        try:
            scoring.parse_weighting(None, bad)
            raise AssertionError("accepted " + str(bad))
        except ValueError:
            pass
    tab = pd.DataFrame({"criterion": ["a", "b", "c"], "rank": [1.0, 2.0, 3.0], "scored": True, "data": False})
    roc = scoring.apply_weighting(tab).set_index("criterion")["weight"]
    assert roc["a"] > roc["b"] > roc["c"] and abs(roc.sum() - 1) < 1e-12
    up = scoring.apply_weighting(tab, {"c": {"rank": 1.0}}).set_index("criterion")["weight"]
    assert abs(up["a"] - up["c"]) < 1e-12 and up["c"] > up["b"]
    off = scoring.apply_weighting(tab, {"a": {"weight": 0.0}}).set_index("criterion")["weight"]
    assert off["a"] == 0 and abs(off.sum() - 1) < 1e-12 and abs(off["b"] / off["c"] - roc["b"] / roc["c"]) < 1e-12
    try:
        scoring.apply_weighting(tab, {"zz": {"weight": 1.0}})
        raise AssertionError("accepted an unknown criterion")
    except ValueError:
        pass
    # a finished run of two criteria: a scores 1 throughout, b scores 0.5
    times = np.arange(0.0, 21.0, 1.0)
    with tempfile.TemporaryDirectory() as tmp:
        run = Path(tmp) / "M" / "t"
        run.mkdir(parents=True)
        pd.DataFrame({"criterion": ["a", "b"], "rank": [1.0, 2.0], "weight": [0.75, 0.25], "scored": True,
                      "data": False, "note": ""}).to_csv(run / "criteria.csv", index=False)
        rows = [(t, c, m, v) for t in times for c, sc in (("a", 1.0), ("b", 0.5)) for m, v in (("score", sc), ("n", 1))]
        pd.DataFrame(rows, columns=["time", "criterion", "metric", "value"]).to_csv(run / "metrics.csv", index=False)
        pd.DataFrame({"time": times, "Q": 0.875}).to_csv(run / "quality.csv", index=False)
        cfg = {"window_myr": 10, "scoring": {"evidence_half_count": 5}, "time": {"step": 1},
               "criteria": {"a": {"rank": 1}, "b": {"rank": 2}}, "figures": {"format": ["png"]}}
        (run / "run_config.yaml").write_text(yaml.safe_dump(cfg))
        (run / "run_manifest.json").write_text(json.dumps({"model": "M", "plateqc": "test", "mean_Q": 0.875}))
        out = compare.reweight(run, scoring.parse_weighting(None, ["a=0"]), log=lambda *x: None)
        q = pd.read_csv(out / "quality.csv")
        assert np.allclose(q["Q"], 0.5) and np.allclose(q["Q_run"], 0.875)
        c = pd.read_csv(out / "criteria.csv").set_index("criterion")
        assert c.loc["a", "weight"] == 0 and c.loc["b", "weight"] == 1


class _TrenchSnap:
    """Stand-in for a snapshot with one trench along the meridian 40 E, overriding plate to the east."""
    def __init__(self, t):
        """Trench points every degree between 30 S and 30 N."""
        lat = np.arange(-30.0, 31.0)
        xyz = geo.lonlat_to_xyz(np.full(len(lat), 40.0), lat)
        east = np.cross([0, 0, 1.0], xyz)
        east /= np.linalg.norm(east, axis=1)[:, None]
        self.t = float(t)
        self.trenches = pd.DataFrame({"x": xyz[:, 0], "y": xyz[:, 1], "z": xyz[:, 2], "nx": east[:, 0],
                                      "ny": east[:, 1], "nz": east[:, 2], "over_sign": 1,
                                      "length_km": 111.0})


def test_trenches_find_the_slab_beneath_them():
    """With a fast band in the tomography model just east of the trench, the model as it is fits
    better than every copy turned about the spin axis."""
    import tempfile
    import xarray as xr
    lat, lon = np.arange(-90.0, 90.5, 1.0), np.arange(-180.0, 180.5, 1.0)
    v = np.full((len(lat), len(lon)), -0.2)
    v[:, (lon >= 40) & (lon <= 46)] = 2.0                       # the slab
    with tempfile.TemporaryDirectory() as tmp:
        xr.Dataset({"dvs": (("lat", "lon"), v)}, coords={"lat": lat, "lon": lon}).to_netcdf(
            Path(tmp) / "model_1000km.nc")
        d = {"path": tmp, "pattern": "*.nc", "variable": "dvs", "min_depth_km": 650,
             "sinking_cm_yr": [1.0, 1.5], "offset_km": 300, "shift_step_deg": 10}
        cfg = {"_project_root": tmp}
        assert np.allclose(mantle.depth_window(1000.0, d), (100.0, 1000.0 / 15.0))
        assert mantle.slab_step(_TrenchSnap(50.0), d, cfg) == []    # too young for this depth
        steps = [(t, mantle.slab_step(_TrenchSnap(t), d, cfg)) for t in (70.0, 80.0, 90.0, 100.0)]
    summary, curves = mantle.summarise(steps, d)
    a = summary[summary["slice"] == "all"].iloc[0]
    assert a["n_better"] == 0 and a["best_shift_deg"] == 0 and a["z"] > 3
    assert a["n_times"] == 4 and len(curves) == 2 * 36


class _PullSnap:
    """A plate west of a trench along 40 E (overriding plate to the east) that turns about the spin axis."""
    def __init__(self, omega):
        """`omega` is the rotation rate about the north pole; positive carries the plate eastwards, to the trench."""
        lat = np.arange(-30.0, 31.0)
        pos = geo.lonlat_to_xyz(np.full(len(lat), 40.0), lat)
        east = np.cross([0, 0, 1.0], pos)
        east /= np.linalg.norm(east, axis=1)[:, None]
        self.trenches = pd.DataFrame({"x": pos[:, 0], "y": pos[:, 1], "z": pos[:, 2], "nx": east[:, 0],
                                      "ny": east[:, 1], "nz": east[:, 2], "over_sign": 1, "sub_pid": 7.0,
                                      "length_km": 111.0})
        xyz = geo.fibonacci_sphere(4000)
        lon, la = geo.xyz_to_lonlat(xyz)
        xyz = xyz[(lon > -40) & (lon < 40) & (np.abs(la) < 40)]
        v = np.cross([0, 0, omega], xyz)
        self.grid = pd.DataFrame({"x": xyz[:, 0], "y": xyz[:, 1], "z": xyz[:, 2], "pid": 7.0,
                                  "vx": v[:, 0], "vy": v[:, 1], "vz": v[:, 2]})
        self.t = 50.0
        self.model = type("M", (), {"plate_name": staticmethod(lambda p: f"plate {int(p)}")})()


def test_a_plate_follows_the_pull_of_its_slabs():
    """Towards its trench a plate scores 1; away from it 0, with one issue that says so."""
    p = {"ok_misfit": 0.5, "bad_misfit": 1.0, "reference_score": 1.0}
    row, issues = criteria_kinematic.driving_forces(_PullSnap(+1.0), p)
    assert row["score"] == 1 and not issues and row["angle_median_deg"] < 1 and row["against_slabs_pct"] == 0
    row, issues = criteria_kinematic.driving_forces(_PullSnap(-1.0), p)
    assert row["score"] == 0 and len(issues) == 1 and abs(issues[0]["loss"] - 1) < 1e-9
    assert "away from the trenches" in issues[0]["detail"] and row["against_slabs_pct"] == 100
    # relative to a reference level the loss shrinks with the score, and the issues still account for it
    snap = _PullSnap(+1.0)
    snap.grid[["vx", "vy", "vz"]] = np.cross([0.0, -1.0, 1.0], snap.grid[["x", "y", "z"]].values)   # oblique motion
    raw, _ = criteria_kinematic.driving_forces(snap, p)
    ref, issues = criteria_kinematic.driving_forces(snap, dict(p, reference_score=0.83))
    assert 0 < raw["score"] < 1 and ref["score"] > raw["score"]
    assert abs(sum(i["loss"] for i in issues) - (1 - ref["score"])) < 1e-9
    # a time without subduction zones, or without polarities, has nothing to score
    snap.trenches = pd.DataFrame({c: pd.Series(dtype=object) for c in snap.trenches.columns})
    assert criteria_kinematic.driving_forces(snap, p) == ({"score": np.nan, "n": 0}, []) or \
        criteria_kinematic.driving_forces(snap, p)[0]["n"] == 0
    snap = _PullSnap(+1.0)
    snap.trenches["over_sign"] = 0
    assert criteria_kinematic.driving_forces(snap, p)[0]["n"] == 0


def test_the_angle_without_net_rotation_ignores_the_frame():
    """Turning the whole lithosphere changes the angle in the frame of the model, not the one without net
    rotation."""
    def snap(frame_rate):
        s = _PullSnap(+1.0)
        xyz = geo.fibonacci_sphere(6000)
        lon, la = geo.xyz_to_lonlat(xyz)
        mine = (lon > -40) & (lon < 40) & (np.abs(la) < 40)
        v = np.where(mine[:, None], np.cross([0.3, 0.0, 1.0], xyz), np.cross([0.0, 0.5, -0.2], xyz))
        v = v + np.cross(frame_rate, xyz)                                # the same rotation added to every plate
        s.grid = pd.DataFrame({"x": xyz[:, 0], "y": xyz[:, 1], "z": xyz[:, 2], "pid": np.where(mine, 7.0, 8.0),
                               "vx": v[:, 0], "vy": v[:, 1], "vz": v[:, 2]})
        return s
    a = criteria_kinematic.plate_torques(snap([0.0, 0.0, 0.0]))[0].loc[7.0]
    b = criteria_kinematic.plate_torques(snap([1.0, -2.0, -3.0]))[0].loc[7.0]
    assert abs(a["angle"] - b["angle"]) > 60 and abs(a["angle_nnr"] - b["angle_nnr"]) < 0.5
    # a frame without net rotation to begin with: the two angles are one
    s = snap([0.0, 0.0, 0.0])
    r, v = s.grid[["x", "y", "z"]].values, s.grid[["vx", "vy", "vz"]].values
    net = 1.5 * np.cross(r, v).mean(axis=0)
    s.grid[["vx", "vy", "vz"]] = v - np.cross(net, r)
    c = criteria_kinematic.plate_torques(s)[0].loc[7.0]
    assert abs(c["angle"] - c["angle_nnr"]) < 0.5 and abs(c["angle_nnr"] - a["angle_nnr"]) < 0.5
    rec = criteria_kinematic.slab_pull_plates(s)
    assert len(rec) == 1 and rec[0]["plate"] == "plate 7" and abs(rec[0]["trench_km"] - 61 * 111.0) < 1e-6
    # the plate spans 80 degrees of longitude between 40 S and 40 N
    assert abs(rec[0]["area_mkm2"] - 510.1 * (80 / 360) * np.sin(np.radians(40))) < 1.0


def test_plates_against_their_slabs_are_listed():
    """Listed: against the slabs with and without net rotation, for long enough, along enough trench."""
    cfg = {"time": {"step": 1}, "window_myr": 10}
    p = {"min_angle_deg": 90, "min_trench_km": 2000, "min_duration_myr": 10}

    def rows(pid, times, km, angle, nnr, frame="mantle"):
        return pd.DataFrame({"time": np.asarray(times, float), "plate_id": float(pid), "plate": f"plate {pid}",
                             "trench_km": km, "area_mkm2": 30.0, "angle_deg": angle, "angle_nnr_deg": nnr, "frame": frame,
                             "lon": 10.0, "lat": 20.0})
    plates = pd.concat([
        rows(1, range(50, 80), 6000.0, 120.0, 130.0),            # the clear case: 30 Myr, 6000 km
        rows(2, range(50, 55), 6000.0, 120.0, 130.0),            # too short
        rows(3, range(50, 80), 500.0, 120.0, 130.0),             # too little trench
        rows(4, range(50, 80), 6000.0, 120.0, 60.0),             # against its slabs in the frame of the model only
        rows(5, range(50, 80), 6000.0, 60.0, 130.0),             # ... and without net rotation only
        rows(6, range(50, 80), 6000.0, 40.0, 130.0, "paleomag"),   # a paleomagnetic frame says nothing: listed
        rows(7, [50, 51, 52, 53, 54, 55, 60, 61, 62, 63, 64, 65], 3000.0, 100.0, 100.0),   # a pause: one entry
        rows(8, [50, 51, 52, 53, 54, 55, 80, 81, 82, 83, 84, 85], 3000.0, 100.0, 100.0),   # two spells: none
        rows(1, range(100, 120), 4000.0, 30.0, 30.0)], ignore_index=True)        # with its slabs: not a hit
    out = criteria_kinematic.against_slab_pull(plates, p, cfg)
    assert list(out["plate_id"]) == [1.0, 6.0, 7.0]                # ordered by trench length x duration
    first = out.iloc[0]
    assert (first["t_old"], first["t_young"], first["duration_myr"]) == (79.0, 50.0, 30.0)
    assert first["angle_deg"] == 120 and first["angle_nnr_deg"] == 130 and first["trench_km"] == 6000
    assert np.isnan(out.iloc[1]["angle_deg"]) and out.iloc[2]["duration_myr"] == 12
    assert not len(criteria_kinematic.against_slab_pull(plates.iloc[:0], p, cfg))
    assert list(criteria_kinematic.against_slab_pull(plates[plates["plate_id"] == 2], p, cfg).columns) == \
        criteria_kinematic.AGAINST_COLUMNS


def test_an_overlap_of_the_polygon_file_is_not_charged():
    """Two blocks that overlap at the present day are charged only once they have moved relative to each other."""
    import tempfile
    import pygplates
    import yaml
    from plateqc.config import load_config
    from plateqc.model import PlateModel
    from plateqc.snapshot import Snap
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        (tmp / "m.rot").write_text(
            "1 0.0 90.0 0.0 0.0 0 !A\n1 300.0 90.0 0.0 0.0 0 !A\n"
            "2 0.0 90.0 0.0 0.0 0 !B\n2 100.0 90.0 0.0 0.0 0 !B\n2 200.0 90.0 0.0 -10.0 0 !B\n2 300.0 90.0 0.0 -10.0 0 !B\n")
        feats = []
        for pid, lon0 in ((1, -15.0), (2, 0.0)):                       # two 20 x 20 degree blocks, 5 degrees apart
            ring = [(-10.0, lon0), (-10.0, lon0 + 20), (10.0, lon0 + 20), (10.0, lon0)]
            f = pygplates.Feature.create_reconstructable_feature(
                pygplates.FeatureType.gpml_continental_crust, pygplates.PolygonOnSphere(ring),
                name=f"block {pid}", valid_time=(600.0, pygplates.GeoTimeInstant.create_distant_future()),
                reconstruction_plate_id=pid)
            feats.append(f)
        pygplates.FeatureCollection(feats).write(str(tmp / "blocks.gpml"))
        (tmp / "model.yaml").write_text(yaml.safe_dump({
            "model": {"name": "T", "source": "files", "anchor_plate_id": 0, "frame": "paleomag",
                      "paleomag_anchor_plate_id": 0, "max_age": 300, "rotation_files": [str(tmp / "m.rot")],
                      "static_polygons": [str(tmp / "blocks.gpml")], "continental_polygons": [str(tmp / "blocks.gpml")]},
            "time": {"min": 0, "max": 300, "step": 10}}))
        cfg = load_config(tmp / "model.yaml", {})
        model = PlateModel(cfg)
        assert (1, 2) in model.present_day_overlap_pairs()
        assert model.overlap_as_today((1, 2), 0) and model.overlap_as_today((1, 2), 80)
        assert not model.overlap_as_today((1, 2), 250)
        fixed, _ = Snap(model, 80.0, cfg).continental_overlaps()
        moved, depth = Snap(model, 250.0, cfg).continental_overlaps()
    assert not fixed                                                   # as today: belongs to the polygon file
    assert (1, 2) in moved and np.nanmax(depth) > 300                  # after 10 degrees of relative motion: charged


def test_a_trench_drawn_as_a_topological_line_is_read_as_a_trench():
    """Two plates share a boundary that is a topological line through three unclassified points, a
    trench with the plate on its left overriding. The boundary table must take kind, name and polarity
    from the line; pygplates hands out the points of the line as the boundary feature."""
    import math
    import pygplates
    from plateqc.snapshot import _kind_of

    def feature(kind, geometry, plate, name):
        f = pygplates.Feature(kind)
        f.set_geometry(geometry); f.set_reconstruction_plate_id(plate); f.set_name(name); f.set_valid_time(100.0, 0.0)
        return f

    unclassified = pygplates.FeatureType.gpml_unclassified_feature
    points = [feature(unclassified, pygplates.PointOnSphere(lat, 0.0), 1, "") for lat in (10.0, 0.0, -10.0)]
    west = feature(unclassified, pygplates.PolylineOnSphere([(-10, 0), (-10, -20), (10, -20), (10, 0)]), 1, "west")
    east = feature(unclassified, pygplates.PolylineOnSphere([(-10, 0), (-10, 20), (10, 20), (10, 0)]), 2, "east")
    trench = pygplates.Feature(pygplates.FeatureType.gpml_subduction_zone)
    trench.set_topological_geometry(pygplates.GpmlTopologicalLine([pygplates.GpmlTopologicalSection.create(p) for p in points]))
    trench.set_name("the trench"); trench.set_valid_time(100.0, 0.0)
    trench.set_enumeration(pygplates.PropertyName.gpml_subduction_polarity, "Left")
    plates = []
    for plate, side in ((1, west), (2, east)):
        f = pygplates.Feature(pygplates.FeatureType.gpml_topological_closed_plate_boundary)
        f.set_topological_geometry(pygplates.GpmlTopologicalPolygon([
            pygplates.GpmlTopologicalSection.create(trench, topological_geometry_type=pygplates.GpmlTopologicalPolygon),
            pygplates.GpmlTopologicalSection.create(side)]))
        f.set_reconstruction_plate_id(plate); f.set_name(f"plate {plate}"); f.set_valid_time(100.0, 0.0)
        plates.append(f)
    turn = pygplates.FiniteRotation((90.0, 0.0), math.radians(5.0))
    rotations = [pygplates.Feature.create_total_reconstruction_sequence(0, plate, pygplates.GpmlIrregularSampling([
        pygplates.GpmlTimeSample(pygplates.GpmlFiniteRotation(pygplates.FiniteRotation.create_identity_rotation()), 0.0),
        pygplates.GpmlTimeSample(pygplates.GpmlFiniteRotation(turn if plate == 1 else pygplates.FiniteRotation.create_identity_rotation()), 100.0)]))
        for plate in (1, 2)]
    snapshot = pygplates.TopologicalSnapshot(points + [west, east, trench] + plates, pygplates.RotationModel(rotations), 0.0)
    stats = snapshot.calculate_plate_boundary_statistics(math.radians(1.0))
    on_line = [s for s in stats if abs(s.boundary_point.to_lat_lon()[1]) < 1e-6 and abs(s.boundary_point.to_lat_lon()[0]) < 9.9]
    assert len(on_line) >= 10
    cache = {}
    for s in on_line:
        assert s.boundary_feature.get_feature_type() == unclassified        # what pygplates hands out
        kind, name, fid, polarity = _kind_of(s, cache)
        assert (kind, name) == ("SubductionZone", "the trench") and fid == trench.get_feature_id().get_string()
        over = (s.left_plate if polarity == "Left" else s.right_plate).located_in_resolved_boundary()
        assert polarity in ("Left", "Right") and over.get_feature().get_reconstruction_plate_id() == 2
    for s in stats:                                      # a plain section keeps its own kind and name
        if s not in on_line and abs(abs(s.boundary_point.to_lat_lon()[1]) - 20.0) < 1e-6:
            assert _kind_of(s, cache)[:2] in (("UnclassifiedFeature", "west"), ("UnclassifiedFeature", "east"))


def test_a_line_that_begins_at_the_time_scored_can_be_read_over_its_own_stage():
    """Two plates part along a transform until 50 Ma and stand still after. The boundary of the younger
    slice begins at 50 Ma. Read over the stage that ends there it shows the motion of the slice before;
    with `stage_at_slice_start: own` it shows none, and a line that lives through 50 Ma is not touched."""
    import math
    import pygplates
    from plateqc.snapshot import Snap

    def feature(kind, geometry, plate, name, begin, end):
        f = pygplates.Feature(kind)
        f.set_geometry(geometry); f.set_reconstruction_plate_id(plate); f.set_name(name); f.set_valid_time(begin, end)
        return f

    plain, transform = pygplates.FeatureType.gpml_unclassified_feature, pygplates.FeatureType.gpml_transform
    west = feature(plain, pygplates.PolylineOnSphere([(-10, 0), (-10, -20), (10, -20), (10, 0)]), 1, "west", 100.0, 0.0)
    east = feature(plain, pygplates.PolylineOnSphere([(-10, 0), (-10, 20), (10, 20), (10, 0)]), 2, "east", 100.0, 0.0)
    line = pygplates.PolylineOnSphere([(10, 0), (0, 0), (-10, 0)])
    old = feature(transform, line, 2, "old line", 100.0, 50.1)
    young = feature(transform, line, 2, "young line", 50.0, 0.0)
    through = feature(transform, line, 2, "line through", 100.0, 0.0)

    def model(lines):
        feats = [west, east] + list({id(l): l for l, _, _ in lines}.values())
        for l, begin, end in lines:
            for plate, side in ((1, west), (2, east)):
                f = pygplates.Feature(pygplates.FeatureType.gpml_topological_closed_plate_boundary)
                f.set_topological_geometry(pygplates.GpmlTopologicalPolygon([
                    pygplates.GpmlTopologicalSection.create(l), pygplates.GpmlTopologicalSection.create(side)]))
                f.set_reconstruction_plate_id(plate); f.set_name(f"plate {plate}"); f.set_valid_time(begin, end)
                feats.append(f)
        turn = pygplates.FiniteRotation((0.0, 90.0), math.radians(10.0))     # about a pole on the equator: the plates part
        still = pygplates.FiniteRotation.create_identity_rotation()
        rotations = [pygplates.Feature.create_total_reconstruction_sequence(0, plate, pygplates.GpmlIrregularSampling([
            pygplates.GpmlTimeSample(pygplates.GpmlFiniteRotation(still), 0.0),
            pygplates.GpmlTimeSample(pygplates.GpmlFiniteRotation(still), 50.0),
            pygplates.GpmlTimeSample(pygplates.GpmlFiniteRotation(turn if plate == 1 else still), 100.0)]))
            for plate in (1, 2)]

        class M:
            has_topology = True
            topological_model = pygplates.TopologicalModel(feats, pygplates.RotationModel(rotations))
        return M()

    def rate(lines, stage):
        cfg = {"model": {"max_age": 100}, "sampling": {"boundary_spacing_deg": 1.0, "velocity_delta_myr": 1.0,
                                                         "stage_at_slice_start": stage}}
        b = Snap(model(lines), 50.0, cfg).boundaries
        b = b[b["fname"].str.contains("line")]
        assert len(b) >= 10
        return float(np.hypot(b["conv_orth"], b["conv_par"]).mean())

    slices = [(old, 100.0, 50.1), (young, 50.0, 0.0)]
    assert rate(slices, "before") > 1.0                  # the motion of 51-50 Ma on the line of 50-0 Ma
    assert rate(slices, "own") < 1e-6                    # the line's own stage: the plates stand still
    whole = [(through, 100.0, 0.0)]
    assert abs(rate(whole, "own") - rate(whole, "before")) < 1e-12 and rate(whole, "own") > 1.0
    # `after`: every line over the stage that begins at the time scored. A line that lives through 50 Ma and is
    # listed by plate polygons that begin there is a boundary of the younger slice too, which `own` does not see.
    relisted = [(through, 100.0, 50.1), (through, 50.0, 0.0)]
    assert rate(relisted, "own") > 1.0
    assert rate(slices, "after") < 1e-6 and rate(relisted, "after") < 1e-6 and rate(whole, "after") < 1e-6
    cfg = {"model": {"max_age": 100}, "sampling": {"boundary_spacing_deg": 1.0, "velocity_delta_myr": 1.0,
                                                     "stage_at_slice_start": "after"}}
    assert Snap(model(whole), 0.0, cfg).dt_type == pygplates.VelocityDeltaTimeType.t_plus_delta_t_to_t   # the present has no stage after it


def test_paleomagnetic_frame_through_one_plate():
    """With `via_plate_id` the companion file supplies the motion of that plate only: a plate
    the companion does not know keeps the model's own motion relative to it."""
    import tempfile
    import pygplates
    import yaml
    from plateqc import geo
    from plateqc.config import load_config
    from plateqc.model import PlateModel
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        (tmp / "mantle.rot").write_text(
            "1 0.0 90.0 0.0 0.0 0 !A\n1 100.0 90.0 0.0 20.0 0 !A\n"
            "2 0.0 90.0 0.0 0.0 1 !B\n2 100.0 0.0 90.0 10.0 1 !B\n")
        (tmp / "pmag.rot").write_text("1 0.0 90.0 0.0 0.0 0 !A\n1 100.0 0.0 0.0 30.0 0 !A\n")
        f = pygplates.Feature.create_reconstructable_feature(
            pygplates.FeatureType.gpml_continental_crust,
            pygplates.PolygonOnSphere([(-10.0, 0.0), (-10.0, 20.0), (10.0, 20.0), (10.0, 0.0)]),
            name="block", valid_time=(600.0, pygplates.GeoTimeInstant.create_distant_future()), reconstruction_plate_id=2)
        pygplates.FeatureCollection([f]).write(str(tmp / "blocks.gpml"))
        base = {"name": "T", "source": "files", "anchor_plate_id": 0, "frame": "mantle", "max_age": 100,
                "rotation_files": [str(tmp / "mantle.rot")], "static_polygons": [str(tmp / "blocks.gpml")]}
        def model(**pm):
            (tmp / "model.yaml").write_text(yaml.safe_dump({
                "model": dict(base, paleomag_rotation=dict(files=[str(tmp / "pmag.rot")], anchor_plate_id=0, **pm)),
                "time": {"min": 0, "max": 100, "step": 10}}))
            return PlateModel(load_config(tmp / "model.yaml", {}))
        assert model().pm_rotation(100.0, 2) is None                   # the companion alone does not know plate 2
        got = model(via_plate_id=1).pm_rotation(100.0, 2)
    want = geo.rotation_matrix(pygplates.FiniteRotation((0.0, 0.0), np.radians(30.0))
                               * pygplates.FiniteRotation((0.0, 90.0), np.radians(10.0)))
    assert np.allclose(got, want, atol=1e-9)


def test_a_frame_bound_criterion_counts_only_in_its_frame():
    """A model that is tied to the mantle for 0-80 Ma is scored on a mantle criterion there and nowhere else."""
    class Hybrid(_Model):
        def frame_at(self, t):
            return "mantle" if t <= 80 else "paleomag"
    times = np.arange(0.0, 201.0, 10.0)
    tab = scoring.criterion_table(_cfg(), Hybrid(), times).set_index("criterion")
    assert tab.loc["d", "scored"] and tab.loc["d", "weight"] > 0 and "mantle frame" in tab.loc["d", "note"]
    assert not scoring.criterion_table(_cfg(), Hybrid(), times[times > 80]).set_index("criterion").loc["d", "scored"]
    series = pd.DataFrame({"time": np.tile(times, 2), "criterion": np.repeat(["a", "d"], len(times)), "score": 1.0})
    (kept,) = scoring.restrict_to_frames([series], _cfg(), Hybrid(), times)
    assert kept[kept.criterion == "d"]["time"].max() == 80 and len(kept[kept.criterion == "a"]) == len(times)
    (same,) = scoring.restrict_to_frames([series], _cfg(), _Model(), times)      # one frame: untouched
    assert len(same) == len(series)


def test_direction_is_named_only_when_the_data_agree():
    from plateqc import recommend
    def tab(offsets):
        return {"paleolatitude": pd.DataFrame({"time": np.arange(len(offsets), dtype=float), "pid": 7.0,
                                               "offset": offsets})}
    d = recommend._direction(tab([-20, -25, -18, -30, 4]), "paleolatitude", 7.0, 10, 0)
    assert d.startswith(" towards the north") and "20 deg too far south" in d
    d = recommend._direction(tab([10, 12, 9, -30, -20, 11, 8, 10, -15, 12]), "paleolatitude", 7.0, 10, 0)
    assert "disagree" in d and "70%" in d and "towards" not in d
    assert recommend._direction(tab([2, -1, 3, 2, 1]), "paleolatitude", 7.0, 10, 0) == ""
    assert recommend._direction(tab([0, 0]), "paleolatitude", 7.0, 10, 0) == ""


def test_readable_plate_labels():
    from plateqc import scoring
    assert scoring.who({"plate_a": "Gondwana", "plate_a_id": 701.0, "plate_b": "", "plate_b_id": np.nan}) == "Gondwana (701)"
    assert scoring.who({"plate_a": "101", "plate_a_id": 101.0, "plate_b": "", "plate_b_id": np.nan,
                        "region": "Europe"}) == "plate 101; Europe"
    assert scoring.who({"plate_a": "Farallon", "plate_a_id": 902.0, "plate_b": "Farallon",
                        "plate_b_id": 902.0}) == "two polygons of Farallon (902)"
    assert scoring.who({"plate_a": "A", "plate_a_id": 1.0, "plate_b": "B", "plate_b_id": 2.0}) == "A (1) / B (2)"


def test_comparison_colours_follow_the_model_files():
    from plateqc import compare
    runs = [{"cfg": {"model": {"colour": "#D55E00"}}}, {"cfg": {"model": {}}}, {"cfg": {"model": {"colour": "#D55E00"}}},
            {"cfg": {"model": {"colour": "#123456"}}}]
    c = compare._colours(runs)
    assert c[0] == "#d55e00" and c[3] == "#123456" and len(set(x.lower() for x in c)) == 4
    assert c[1] == "#000000" and c[2] == "#0072B2"


def test_declination_video_holds_a_judged_step():
    """A plate judged at one time step is shown, with its signed turn, at the frames within 10 Myr of it."""
    import pandas as pd
    from plateqc import video
    tab = pd.DataFrame({"t_near": [12.0, 203.0, 207.0], "pid": [101, 601, 601], "ddec": [8.0, -20.0, -30.0]})
    res = {"tables": {"declination": tab}}
    g = video.signed_turns(res)["declination"]
    assert len(g) == 3 and set(g["time"]) == {12.0, 203.0, 207.0}
    g = video.signed_turns(res, np.arange(300.0, -1.0, -5.0))["declination"]
    a = g[g["pid"] == 101]
    assert sorted(a["time"]) == [5.0, 10.0, 15.0, 20.0] and (a["offset"] == 8.0).all()
    b = g[g["pid"] == 601].set_index("time")["offset"]
    assert sorted(b.index) == [195.0, 200.0, 205.0, 210.0, 215.0]
    assert b[195.0] == -20.0 and b[215.0] == -30.0 and b[205.0] == -25.0
    assert video.signed_turns({"tables": {}}) == {}
    assert video.SIGNED["declination"][0] == 40.0 and "anticlockwise (+)" in video.SIGNED["declination"][1]


def test_videos_have_one_frame_size():
    """Images of different sizes end on the same canvas, unscaled."""
    import io
    import shutil
    import subprocess
    import tempfile
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from plateqc import video
    w, h = video.canvas()
    assert w % 2 == 0 and h % 2 == 0 and w >= 20.0 / 2.54 * 110 and (w, h) == video.canvas(20.0, 110)
    def runs(tool):                                       # on the PATH and able to start (an install can lack a library)
        try:
            return shutil.which(tool) is not None and subprocess.run([tool, "-version"], capture_output=True).returncode == 0
        except OSError:
            return False

    if not (runs("ffmpeg") and runs("ffprobe")):
        return
    images = []
    for px in ((w - 16, h - 8), (w - 12, h - 8), (w - 16, h - 12)):
        fig = plt.figure(figsize=(px[0] / 100.0, px[1] / 100.0), dpi=100)
        buf = io.BytesIO()
        fig.savefig(buf, format="png")
        plt.close(fig)
        images.append(buf.getvalue())
    with tempfile.TemporaryDirectory() as tmp:
        target = Path(tmp) / "test.mp4"
        enc = video._encoder(target, 8)
        for im in images:
            enc.stdin.write(im)
        enc.stdin.close()
        assert enc.wait() == 0
        out = subprocess.run(["ffprobe", "-v", "error", "-count_frames", "-select_streams", "v:0", "-show_entries",
                              "stream=width,height,nb_read_frames", "-of", "csv=p=0", str(target)],
                             capture_output=True, text=True).stdout.strip()
    assert out == f"{w},{h},{len(images)}", out


if __name__ == "__main__":
    tests = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    for t in tests:
        t()
        print("ok  ", t.__name__)
    print(f"{len(tests)} tests passed")
