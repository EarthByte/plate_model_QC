"""Fast checks of the scoring machinery; no plate model needed.

Run from the plate_model_QC folder:  python tests/test_core.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from plateqc import geo, scoring  # noqa: E402


class _Model:
    frame = "paleomag"
    paleomag_anchor = 0


def _cfg():
    return {"window_myr": 10, "time": {"step": 5},
            "scoring": {"evidence_half_count": 5},
            "criteria": {"a": {"rank": 1}, "b": {"rank": 1}, "c": {"rank": 2, "datasets": ["x"]},
                         "d": {"rank": 3, "frames": ["mantle"]}}}


def test_ramp():
    assert np.allclose(geo.ramp([0, 5, 15, 25, 40], 5, 25), [1, 1, 0.5, 0, 0])


def test_equal_area_grid_and_cells():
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
    site = geo.lonlat_to_xyz([20.0], [35.0])[0]
    pole = geo.lonlat_to_xyz([150.0], [70.0])[0]
    lat_obs = 90 - np.degrees(np.arccos(site @ pole))
    k = np.array([0.2, 0.4, 0.9]) / np.linalg.norm([0.2, 0.4, 0.9])
    K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    R = np.eye(3) + np.sin(1.1) * K + (1 - np.cos(1.1)) * K @ K
    assert abs((90 - np.degrees(np.arccos((R @ site) @ (R @ pole)))) - lat_obs) < 1e-9


def test_rank_weights():
    tab = scoring.criterion_table(_cfg(), _Model()).set_index("criterion")
    assert abs(tab["weight"].sum() - 1) < 1e-12
    assert tab.loc["a", "weight"] == tab.loc["b", "weight"] > tab.loc["c", "weight"]
    assert tab.loc["d", "weight"] == 0 and not tab.loc["d", "scored"]     # wrong frame


def test_quality_and_loss_bookkeeping():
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
    cfg = _cfg()
    base = dict(criterion="a", plate_a_id=101, plate_b_id=201, plate_a="A", plate_b="B", region="",
                feature="ridge", value=3.0, unit="cm/yr", extent=100.0, extent_unit="km", lon=0.0,
                lat=0.0, detail="x")
    issues = pd.DataFrame([dict(base, time=t, qloss=0.01) for t in (10, 15, 20, 60, 65)])
    ep = scoring.episodes(issues, cfg)
    assert len(ep) == 2
    assert ep.iloc[0]["t_old"] == 20 and ep.iloc[0]["t_young"] == 10
    assert abs(ep.iloc[0]["score"] - 0.03 * 5) < 1e-12


if __name__ == "__main__":
    tests = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    for t in tests:
        t()
        print("ok  ", t.__name__)
    print(f"{len(tests)} tests passed")
