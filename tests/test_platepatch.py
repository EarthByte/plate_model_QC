"""Tests of platepatch on small synthetic rotation files. Run: python tests/test_platepatch.py"""
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from platepatch.rotations import RotationFile, closure, largest_difference, patch, verify  # noqa: E402

TIMES = list(range(0, 101, 10))
# Africa (701) carries the frame; 101 hangs from Africa; 901 from 101.
BASE = """701 0.0 90.0 0.0 0.0 0 !Africa, frame A
701 100.0 0.0 0.0 20.0 0 !Africa, frame A
101 0.0 90.0 0.0 0.0 701 !NAM
101 100.0 60.0 10.0 30.0 701 !NAM
901 0.0 90.0 0.0 0.0 101 !PAC
901 100.0 20.0 -40.0 50.0 101 !PAC
"""
# The donor has another frame, the same 101, a 901 that moves differently, and three new plates:
# 4254 hangs from the new 4252, 5000 from 901, 6000 from the frame itself.
DONOR = """701 0.0 90.0 0.0 0.0 0 !Africa, frame B
701 100.0 10.0 50.0 35.0 0 !Africa, frame B
101 0.0 90.0 0.0 0.0 701 !NAM
101 100.0 60.0 10.0 30.0 701 !NAM
901 0.0 90.0 0.0 0.0 101 !PAC
901 100.0 20.0 -40.0 70.0 101 !PAC
4252 0.0 90.0 0.0 0.0 101 !arc collage
4252 100.0 45.0 100.0 15.0 101 !arc collage
4254 0.0 90.0 0.0 0.0 4252 !arc
4254 100.0 -30.0 20.0 25.0 4252 !arc
5000 0.0 90.0 0.0 0.0 901 !rides on the Pacific
5000 100.0 5.0 5.0 5.0 901 !rides on the Pacific
6000 0.0 90.0 0.0 0.0 0 !tied to the frame
6000 100.0 40.0 -120.0 60.0 0 !tied to the frame
"""


def _files(tmp):
    (tmp / "base.rot").write_text(BASE)
    (tmp / "donor.rot").write_text(DONOR)
    return RotationFile(tmp / "base.rot"), RotationFile(tmp / "donor.rot")


def test_a_plate_brings_the_plates_it_hangs_from():
    with tempfile.TemporaryDirectory() as tmp:
        base, donor = _files(Path(tmp))
        group, why = closure(base, donor, [4254], TIMES)
        assert group == [4252, 4254] and why[4252][0] == 4254          # the new parent comes along, 101 does not
        group, why = closure(base, donor, [5000], TIMES)
        assert group == [901, 5000] and "differently" in why[901][1]    # a parent that moves differently comes along


def test_a_patch_moves_nothing_else():
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        base, donor = _files(tmp)
        group, _ = closure(base, donor, [4254], TIMES)
        patch(base, donor, group).write(tmp / "new.rot")
        assert verify(base, tmp / "new.rot", group, TIMES) == []
        new = RotationFile(tmp / "new.rot")
        assert all(largest_difference(new, donor, p, TIMES) < 1e-6 for p in group)   # where the donor has them
        kept = (tmp / "new.rot").read_text().splitlines()
        assert all(line in kept for line in BASE.splitlines())           # the base lines are untouched
        # taking the Pacific of the donor is seen: 901 moves, and verify names it unless it is in the group
        patch(base, donor, [901]).write(tmp / "pac.rot")
        assert [p for p, _ in verify(base, tmp / "pac.rot", [], TIMES)] == [901]


def test_a_plate_tied_to_the_frame_keeps_its_place_relative_to_africa():
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        base, donor = _files(tmp)
        patch(base, donor, [6000]).write(tmp / "new.rot")
        new = RotationFile(tmp / "new.rot")
        assert new.fixed_plates(6000) == [701]
        assert largest_difference(new, donor, 6000, [0, 33.3, 50, 77.7, 100]) < 0.01   # along the whole path
        assert verify(base, tmp / "new.rot", [6000], TIMES) == []


if __name__ == "__main__":
    tests = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    for t in tests:
        t()
        print("ok  ", t.__name__)
    print(f"{len(tests)} tests passed")
