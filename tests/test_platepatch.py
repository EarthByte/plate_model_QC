"""Tests of platepatch on small synthetic rotation files. Run: python tests/test_platepatch.py"""
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from platepatch.rotations import (RotationFile, angle_between, closure, frame_rotations,  # noqa: E402
                                  descendants, largest_difference, patch, reframe, retime, ride, verify)

from platepatch.splice import cut, realias, splice, young_side_differs  # noqa: E402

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


def test_a_turned_frame_changes_no_relative_motion():
    """The frame is turned at 1 degree/Myr about the pole between 20 and 40 Ma: Africa, at rest before, now
    turns with it, 20 degrees in all, and no plate moves relative to Africa."""
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        (tmp / "base.rot").write_text("701 0.0 90.0 0.0 0.0 0 !Africa at rest\n701 100.0 90.0 0.0 0.0 0 !Africa at rest\n"
                                      + "\n".join(BASE.splitlines()[2:]) + "\n")
        base = RotationFile(tmp / "base.rot")
        frame = frame_rotations([20.0, 40.0], [[0.0, 0.0, 1.0], [0.0, 0.0, 1.0]])
        reframe(base, frame).write(tmp / "new.rot")
        new = RotationFile(tmp / "new.rot")
        assert all(largest_difference(base, new, p, TIMES + [25, 33.5], 701) < 1e-6 for p in (101, 901))
        for t, turned in ((10, 0.0), (30, 10.0), (40, 20.0), (80, 20.0)):
            rot = new.model.get_rotation(float(t), 701)
            lat, _, angle = (90.0, 0.0, 0.0) if rot.represents_identity_rotation() else rot.get_lat_lon_euler_pole_and_angle_degrees()
            # forward in time the plate turns at +1 degree/Myr about the north pole: back in time it is turned the other way
            assert abs(abs(angle) - turned) < 1e-6 and (turned == 0 or (lat > 0) == (angle < 0)), (t, lat, angle)


def test_a_plate_rides_with_another_from_an_age_back():
    """The arc collage (4252) rides with the Pacific (901) from 40 Ma back: it keeps its place on the Pacific,
    moves as before at younger ages, and the arc that hangs from it (4254) keeps its own motion."""
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        (tmp / "donor.rot").write_text(DONOR)
        base = RotationFile(tmp / "donor.rot")
        ride(base, [4252], 901, 40.0).write(tmp / "new.rot")
        new = RotationFile(tmp / "new.rot")
        held = base.relative(40.0, 4252, 901)
        assert all(angle_between(new.relative(t, 4252, 901), held) < 1e-6 for t in (40, 47.5, 60, 100))
        assert all(angle_between(new.relative(t, 4252, 701), base.relative(t, 4252, 701)) < 1e-6 for t in (0, 10, 25, 40))
        assert angle_between(new.relative(80, 4252, 701), base.relative(80, 4252, 701)) > 1.0       # it does move differently
        assert verify(base, tmp / "new.rot", [4252], TIMES + [45, 55]) == []                        # 4254 included
        assert largest_difference(base, new, 4254, [41.5, 73.5], 701) < 0.05                        # also between whole ages
        # a sequence that begins in the middle of a stage of the plate it hangs from
        ride(base, [4252], 901, 33.0).write(tmp / "new2.rot")
        assert verify(base, tmp / "new2.rot", [4252], TIMES + [33, 34]) == []
        # a plate whose sequence runs on beyond that of the plate it hangs from: nothing to keep out there
        (tmp / "long.rot").write_text(DONOR + "7000 0.0 90.0 0.0 0.0 4252 !rider's child\n7000 150.0 10.0 10.0 10.0 4252 !rider's child\n")
        long = RotationFile(tmp / "long.rot")
        ride(long, [4252], 901, 40.0).write(tmp / "new3.rot")
        assert verify(long, tmp / "new3.rot", [4252], TIMES) == []


def test_a_subduction_zone_is_reversed():
    """A trench carried by an arc (4252) that closes on a continent (101) by 40 Ma. The record has the ocean
    going down beneath the continent: the line changes polarity and carrier, lies where it lay at 40 Ma, when
    the ocean has closed, and at the continent's margin before, and keeps its ID."""
    import pygplates
    from platepatch.reverse import reverse
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        (tmp / "donor.rot").write_text(DONOR)
        rot = pygplates.RotationModel(str(tmp / "donor.rot"))
        trench = pygplates.Feature.create_reconstructable_feature(
            pygplates.FeatureType.gpml_subduction_zone, pygplates.PolylineOnSphere([(10.0, 150.0), (20.0, 152.0), (30.0, 150.0)]),
            name="trench", valid_time=(80.0, 40.0), reconstruction_plate_id=4252)
        trench.set_enumeration(pygplates.PropertyName.gpml_subduction_polarity, "Left")
        fid = trench.get_feature_id().get_string()

        def where(t):
            out = []
            pygplates.reconstruct([trench], rot, out, float(t), anchor_plate_id=701)
            return out[0].get_reconstructed_geometry()
        before = {t: where(t) for t in (40, 60, 80)}
        said = reverse([trench], fid, rot, 101, 40.0)
        assert "Left -> Right" in said and trench.get_feature_id().get_string() == fid
        assert trench.get_enumeration(pygplates.PropertyName.gpml_subduction_polarity) == "Right"
        assert trench.get_reconstruction_plate_id() == 101
        assert pygplates.GeometryOnSphere.distance(where(40), before[40]) * 6371.0 < 1e-3 and max(
            pygplates.GeometryOnSphere.distance(a, b) for a, b in zip(where(40).get_points(), before[40].get_points())) * 6371.0 < 1e-3
        moved = [max(pygplates.GeometryOnSphere.distance(a, b) for a, b in zip(where(t).get_points(), before[t].get_points())) * 6371.0 for t in (60, 80)]
        assert 100.0 < moved[0] < moved[1], moved                # at the other margin of the ocean, the wider the older
        for wrong in (lambda: reverse([trench], fid, rot, 101, 20.0), lambda: reverse([trench], "none", rot, 101, 40.0)):
            try:
                wrong()
                raise AssertionError("a wrong age or ID was accepted")
            except ValueError:
                pass


def test_a_neighbour_that_stops_short_is_drawn_out_to_meet_the_line():
    """A four-sided plate whose south side ends 33 km before its east side: the south side is drawn out to cross
    it, the north side, which crosses already, is left alone, and a side that ends 330 km short is not mended."""
    import pygplates
    from platepatch.reverse import meet
    with tempfile.TemporaryDirectory() as tmp:
        rot = _at_rest(tmp, [9])

        def box(gap):
            sides = [_line([(0.0, -2.0), (0.0, 5.0), (0.0, 10.0 - gap)], "south", 9), _line([(-2.0, 10.0), (5.0, 10.0), (12.0, 10.0)], "east", 9),
                     _line([(10.0, 12.0), (10.0, 5.0), (10.0, -2.0)], "north", 9), _line([(12.0, 0.0), (5.0, 0.0), (-2.0, 0.0)], "west", 9)]
            return sides + [_polygon(sides, "box", 9)]
        features = box(0.3)
        south, east, north = features[0], features[1], features[2]
        north_before = north.get_geometry().get_points().to_lat_lon_list()
        said = meet(features, east.get_feature_id().get_string(), rot, [50])
        assert len(said) == 1 and "south drawn out by 58 km at its last point" in said[0], said
        assert pygplates.GeometryOnSphere.distance(south.get_geometry(), east.get_geometry()) == 0.0
        assert north.get_geometry().get_points().to_lat_lon_list() == north_before
        tip = south.get_geometry().get_points()[-1].to_lat_lon()
        assert abs(tip[0]) < 1e-6 and 10.0 < tip[1] < 10.5                 # along its own trend, a little past the line
        features = box(3.0)
        said = meet(features, features[1].get_feature_id().get_string(), rot, [50])
        assert len(said) == 1 and "not mended" in said[0], said


def test_a_motion_is_run_earlier():
    """An arc (8000) leaves its continent (101), comes back and docks at 20 Ma; the floor of the basin behind it
    (8001) spreads on the arc. The record says the basin was closed by 45 Ma: the same path, run between 90 and
    45 Ma, the arc docked from 45 Ma on, the floor in step with it, and a block on the arc (8002) carried along."""
    arc = DONOR + """8000 0.0 90.0 0.0 0.0 101 !arc
8000 20.0 90.0 0.0 0.0 101 !arc docked
8000 40.0 30.0 100.0 -18.0 101 !arc, basin widest
8000 60.0 20.0 -100.0 -11.0 101 !arc
8000 90.0 70.0 -80.0 -1.5 101 !arc
8001 0.0 90.0 0.0 0.0 8000 !floor of the basin
8001 40.0 -50.0 35.0 6.0 8000 !floor of the basin
8001 60.0 -55.0 40.0 2.5 8000 !floor of the basin
8001 90.0 90.0 0.0 0.0 8000 !floor of the basin
8002 0.0 90.0 0.0 0.0 8000 !block on the arc
8002 100.0 90.0 0.0 0.0 8000 !block on the arc
"""
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        (tmp / "arc.rot").write_text(arc)
        base = RotationFile(tmp / "arc.rot")
        retime(base, [8000, 8001], 20.0, 90.0, 45.0).write(tmp / "new.rot")
        new = RotationFile(tmp / "new.rot")

        def then(t):                                         # the age at which the place of age t is now taken
            return 45.0 + (t - 20.0) * 45.0 / 70.0
        for pid, on in ((8000, 101), (8001, 8000)):
            docked = base.relative(20.0, pid, on)
            assert all(angle_between(new.relative(t, pid, on), docked) < 1e-6 for t in (20, 30, 45))
            assert all(angle_between(new.relative(then(t), pid, on), base.relative(t, pid, on)) < 0.01 for t in (30, 40, 55, 60, 75))
            assert all(angle_between(new.relative(t, pid, on), base.relative(t, pid, on)) < 1e-6 for t in (0, 10, 90, 100))
        assert angle_between(new.relative(40, 8000, 101), base.relative(40, 8000, 101)) > 5.0       # it does move differently
        assert descendants(base, [8000, 8001], 20.0, 90.0) == [8002]
        assert all(new.relative(t, 8002, 8000).represents_identity_rotation() for t in (30, 60))
        assert verify(base, tmp / "new.rot", [8000, 8001, 8002], TIMES + [45, 55]) == []
        # a plate whose rows change the plate they are fixed to within the span cannot be run early as one motion
        (tmp / "two.rot").write_text(arc + "8003 0.0 90.0 0.0 0.0 101 !\n8003 50.0 10.0 10.0 10.0 101 !\n8003 50.0 20.0 20.0 20.0 901 !\n8003 100.0 30.0 30.0 30.0 901 !\n")
        try:
            retime(RotationFile(tmp / "two.rot"), [8003], 20.0, 90.0, 45.0)
            raise AssertionError("two fixed plates were accepted")
        except ValueError:
            pass


def _line(points, name, plate=1, kind=None):
    import pygplates
    points = [(lat, (lon + 180.0) % 360.0 - 180.0) for lat, lon in points]
    f = pygplates.Feature.create_reconstructable_feature(
        kind or pygplates.FeatureType.gpml_transform, pygplates.PolylineOnSphere(points), name=name,
        valid_time=(100.0, pygplates.GeoTimeInstant.create_distant_future()), reconstruction_plate_id=plate)
    return f


def _polygon(lines, name, plate):
    import pygplates
    secs = [pygplates.GpmlTopologicalSection.create(f, topological_geometry_type=pygplates.GpmlTopologicalPolygon) for f in lines]
    return pygplates.Feature.create_topological_feature(
        pygplates.FeatureType.gpml_topological_closed_plate_boundary, pygplates.GpmlTopologicalPolygon(secs),
        name=name, valid_time=(100.0, pygplates.GeoTimeInstant.create_distant_future()), other_properties=[
            (pygplates.PropertyName.gpml_reconstruction_plate_id, pygplates.GpmlPlateId(plate))])


def _globe_of_eight():
    """Eight plates, one to each octant, bounded by the equator and four meridians; every line runs a
    little past its ends so that neighbours cross. Plate IDs 1-8; all plates at rest."""
    over = 3.0
    equator = [_line([(0.0, lon) for lon in range(a - int(over), a + 90 + int(over) + 1, 3)], f"equator {a}") for a in (0, 90, 180, 270)]
    north = [_line([(lat, float(lon)) for lat in range(-int(over), 91, 3)], f"north {lon}") for lon in (0, 90, 180, 270)]
    south = [_line([(lat, float(lon)) for lat in range(int(over), -91, -3)], f"south {lon}") for lon in (0, 90, 180, 270)]
    polys = []
    for k in range(4):
        polys.append(_polygon([north[k], equator[k], north[(k + 1) % 4]], f"north plate {k}", k + 1))
        polys.append(_polygon([south[k], equator[k], south[(k + 1) % 4]], f"south plate {k}", k + 5))
    return equator + north + south + polys


def _box(lat0, lat1, lon0, lon1, plate=9):
    """A four-sided plate whose sides run past its corners."""
    e = 2.0
    sides = [_line([(lat0, lon) for lon in (lon0 - e, (lon0 + lon1) / 2, lon1 + e)], "box south", plate),
             _line([(lat, lon1) for lat in (lat0 - e, (lat0 + lat1) / 2, lat1 + e)], "box east", plate),
             _line([(lat1, lon) for lon in (lon1 + e, (lon0 + lon1) / 2, lon0 - e)], "box north", plate),
             _line([(lat, lon0) for lat in (lat1 + e, (lat0 + lat1) / 2, lat0 - e)], "box west", plate)]
    return sides + [_polygon(sides, "box", plate)]


def _at_rest(tmp, plates):
    path = Path(tmp) / "rest.rot"
    path.write_text("".join(f"{p} 0.0 90.0 0.0 0.0 0 !\n{p} 100.0 90.0 0.0 0.0 0 !\n" for p in plates))
    import pygplates
    return pygplates.RotationModel(str(path))


def test_a_plate_laid_across_a_boundary_leaves_no_gap():
    """A box across the boundary of two plates: both give up what it covers, the rest of the globe is untouched."""
    from platepatch.insert import coverage, lay_in, polygon_feature, resolve
    with tempfile.TemporaryDirectory() as tmp:
        rot = _at_rest(tmp, range(1, 10))
        base, donor = _globe_of_eight(), _box(20.0, 40.0, 75.0, 105.0)
        changes, polygons, lines, package, measure = lay_in(base, donor, {9: (10, 0)}, rot, 5, anchor=0)
        assert sorted(c.plate for c in changes) == [1, 2]                  # the two northern plates either side of 90 E
        box = package[0].area()
        for c in changes:
            assert abs(c.area_before - c.areas_after[0] - box / 2) < 0.02 and not c.notes
            assert {s.index for s in c.parts[0] if s.index is not None} == {0, 1, 2}      # its own three sections stay
            assert sum(s.index is None for s in c.parts[0]) == 3                          # and three sides of the box come in
        new = []
        for f in base:
            c = next((c for c in changes if c.feature_id == f.get_feature_id().get_string()), None)
            new.extend([f] if c is None else [polygon_feature(f, part, polygons + base[-8:], 10, 0) for part in c.parts])
        gaps, overlaps = coverage(resolve(new + polygons + lines, rot, 5, 0), 4000)
        assert gaps == 0.0 and overlaps == 0.0


def test_a_patch_over_a_span_of_ages():
    """`apply` replaces the affected polygons for the ages of the package only, and the result has no gaps."""
    from platepatch import patch as P
    with tempfile.TemporaryDirectory() as tmp:
        rot = _at_rest(tmp, range(1, 10))
        base, donor = _globe_of_eight(), _box(20.0, 40.0, 75.0, 105.0)
        features, report = P.apply(base, donor, {9: (10, 4)}, rot, anchor=0, log=lambda s: None)
        rows = P.check(base, features, rot, [12, 10, 7, 4, 2], anchor=0, n=3000, log=lambda s: None)
        assert all(g1 == 0.0 and o1 == 0.0 for _, _, _, g1, o1 in rows)
        from platepatch.insert import resolve
        assert len(resolve(features, rot, 7, 0)) == 9 and len(resolve(features, rot, 12, 0)) == 8 and len(resolve(features, rot, 2, 0)) == 8


def test_a_boundary_is_retired_for_a_span_of_ages():
    """One plate takes in its neighbour from 10 to 4 Ma: one polygon with the area of both, the line between
    them out of its section list, no gap or overlap, and eight plates again before and after."""
    from platepatch import patch as P
    from platepatch.insert import resolve
    from platepatch.merge import retire
    with tempfile.TemporaryDirectory() as tmp:
        rot = _at_rest(tmp, range(1, 10))
        base = _globe_of_eight()
        features, report = retire(base, 1, 2, 10, 4, rot, anchor=0, log=lambda s: None)
        assert not report
        rows = P.check(base, features, rot, [12, 10, 7, 4, 2], anchor=0, n=3000, log=lambda s: None)
        assert all(g1 == 0.0 and o1 == 0.0 for _, _, _, g1, o1 in rows)
        assert [len(resolve(features, rot, t, 0)) for t in (12, 10, 7, 4, 3, 2)] == [8, 7, 7, 7, 8, 8]
        octant = 4 * 3.141592653589793 * 6371.0 ** 2 / 8e6
        merged = [r for r in resolve(features, rot, 7, 0) if r.plate == 1][0]
        assert abs(merged.area() - 2 * octant) < 0.05 and not [r for r in resolve(features, rot, 7, 0) if r.plate == 2]
        names = [f.get_name() for _, f, _, _ in merged.pieces]
        assert "north 90" not in names and {"north 0", "equator 0", "equator 90", "north 180"} <= set(names)
        # a plate that does not touch the keeper cannot be taken in
        try:
            retire(base, 1, 7, 10, 9, rot, anchor=0, log=lambda s: None)
            raise AssertionError("plates 1 and 7 do not touch")
        except ValueError:
            pass


def test_a_line_that_stops_short_is_drawn_out_for_that_age_only():
    """A side of the box that ends before the next one is drawn out in a copy; the donor line is not changed."""
    import pygplates
    from platepatch.insert import lay_in
    with tempfile.TemporaryDirectory() as tmp:
        rot = _at_rest(tmp, range(1, 10))
        base, donor = _globe_of_eight(), _box(20.0, 40.0, 75.0, 105.0)
        south = donor[0]
        before = south.get_geometry().get_arc_length()
        south.set_geometry(pygplates.PolylineOnSphere([(20.0, 73.0), (20.0, 90.0), (20.0, 102.0)]))   # 3 degrees short of the east side
        short = south.get_geometry().get_arc_length()
        changes, polygons, lines, package, measure = lay_in(base, donor, {9: (10, 0)}, rot, 5, anchor=0)
        notes = [n for c in changes for n in c.notes]
        assert any("drawn out" in n for n in notes) and not any("differs" in n for n in notes)
        assert south.get_geometry().get_arc_length() == short < before          # the donor line itself is as it was
        assert len(lines) == 5 and polygons[0].get_valid_time() == (5.0, 4.1)    # four sides and the copy; a polygon for this age


def test_a_line_on_a_plate_that_moves_differently_is_placed_as_in_the_donor():
    """The east side of the box rides on plate 3, which the donor turns and the base leaves at rest: without
    the donor's rotations the box is distorted, with them its east side gets a copy at the donor's place."""
    import pygplates
    from platepatch.insert import lay_in
    with tempfile.TemporaryDirectory() as tmp:
        rot = _at_rest(tmp, range(1, 10))
        (Path(tmp) / "donor.rot").write_text("".join(f"{p} 0.0 90.0 0.0 0.0 0 !\n{p} 100.0 90.0 0.0 {40.0 if p == 3 else 0.0} 0 !\n" for p in range(1, 10)))
        donor_rot = pygplates.RotationModel(str(Path(tmp) / "donor.rot"))
        base, donor = _globe_of_eight(), _box(20.0, 40.0, 75.0, 105.0)
        east = donor[1]
        east.set_reconstruction_plate_id(3)
        # the donor holds the line so that it lies at 105 E at 5 Ma; plate 3 has then turned 2 degrees about the pole
        east.set_geometry(pygplates.PolylineOnSphere([(18.0, 103.0), (30.0, 103.0), (42.0, 103.0)]))
        plain = lay_in(_globe_of_eight(), donor, {9: (10, 0)}, rot, 5, anchor=0)
        pinned = lay_in(base, donor, {9: (10, 0)}, rot, 5, anchor=0, donor_rotation=donor_rot)
        assert abs(plain[3][0].area() - pinned[3][0].area()) > 0.05              # two degrees narrower without the donor
        assert any("placed as in the donor" in n for c in pinned[0] for n in c.notes)
        assert east.get_geometry().get_points()[0].to_lat_lon()[1] == 103.0     # the donor line itself is as it was


def test_a_boundary_is_named_after_what_it_does():
    """Plate 1 turns eastward onto plate 2 and carries the boundary between them: that boundary converges,
    plate 1 is the overriding plate, and it lies on the left of the line."""
    import pygplates
    from platepatch import kinematics as K
    with tempfile.TemporaryDirectory() as tmp:
        (Path(tmp) / "m.rot").write_text("".join(
            f"{p} 0.0 90.0 0.0 0.0 0 !\n{p} 100.0 90.0 0.0 {-50.0 if p == 1 else 0.0} 0 !\n" for p in range(1, 9)))
        rot = pygplates.RotationModel(str(Path(tmp) / "m.rot"))
        features = _globe_of_eight()
        line = next(f for f in features if f.get_name() == "north 90")             # runs north along 90 E: plate 1 on its left
        fid = line.get_feature_id().get_string()
        motion = K.boundary_motion(features, rot, [10, 20], {fid})[fid]
        assert motion.convergence > 1.0 and motion.vote > 0 and K.kind_of(motion) == "subduction"
        named, report = K.name_boundaries(features, {fid}, {fid: motion})
        assert len(report) == 1 and "called a transform but is a subduction" in report[0]
        # the same line without a boundary type is given one, with its polarity
        loose = pygplates.Feature(pygplates.FeatureType.gpml_unclassified_feature, line.get_feature_id())
        for p in line:
            loose.add(p.get_name(), p.get_value().clone(), verify_information_model=pygplates.VerifyInformationModel.no)
        named, report = K.name_boundaries([loose], {fid}, {fid: motion})
        assert named[0].get_feature_type() == pygplates.FeatureType.gpml_subduction_zone
        assert named[0].get_enumeration(pygplates.PropertyName.gpml_subduction_polarity) == "Left"
        assert named[0].get_feature_id() == line.get_feature_id()


# Two models of one line that are to be joined at 100 Ma. The young one is rebuilt for 0-100 Ma: its continent (101)
# stands elsewhere at 100 Ma than in the old model, its terrane (102) has a rotation at the present day, its plate 103
# has rows out of the order of age, its plate 104 is written twice, and the old model numbers the terrane 202. Plate
# 900 carries only boundary lines.
YOUNG = """701 0.0 90.0 0.0 0.0 0 !Africa
701 100.0 0.0 0.0 20.0 0 !Africa
701 300.0 0.0 0.0 60.0 0 !Africa
101 0.0 90.0 0.0 0.0 701 !continent, rebuilt
101 100.0 50.0 20.0 40.0 701 !continent, rebuilt
101 300.0 50.0 20.0 40.0 701 !continent, parked
102 0.0 10.0 30.0 2.0 101 !terrane with a rotation today
102 100.0 30.0 -60.0 25.0 101 !terrane
103 0.0 90.0 0.0 0.0 701 !rows out of order
103 60.0 0.0 90.0 10.0 701 !rows out of order
103 20.0 40.0 0.0 5.0 0 !a second block, younger rows after older ones
103 80.0 40.0 0.0 30.0 0 !a second block
104 0.0 90.0 0.0 0.0 701 !written twice: at rest to 300 Ma ...
104 300.0 90.0 0.0 0.0 701 !written twice
104 0.0 90.0 0.0 0.0 701 !... and moving to 30 Ma
104 30.0 10.0 10.0 5.0 701 !written twice
900 0.0 90.0 0.0 0.0 701 !carries boundary lines only
900 100.0 -20.0 100.0 80.0 701 !carries boundary lines only
960 0.0 90.0 0.0 0.0 701 !a number the old model uses only long before the join
960 50.0 0.0 0.0 10.0 701 !a number the old model uses only long before the join
"""
OLD = """701 0.0 90.0 0.0 0.0 0 !Africa
701 100.0 0.0 0.0 20.0 0 !Africa
701 300.0 0.0 0.0 60.0 0 !Africa
101 0.0 90.0 0.0 0.0 701 !continent
101 100.0 60.0 10.0 30.0 701 !continent
101 100.0 35.0 -15.0 44.0 0 !continent, on the spin axis before 100 Ma
101 300.0 20.0 -80.0 70.0 0 !continent
202 0.0 90.0 0.0 0.0 101 !the terrane under another number
202 100.0 30.0 -60.0 20.0 101 !the terrane
202 300.0 -10.0 -60.0 65.0 101 !the terrane
900 0.0 90.0 0.0 0.0 0 !carries boundary lines only
900 300.0 70.0 0.0 120.0 0 !carries boundary lines only
950 150.0 0.0 0.0 10.0 0 !an ocean plate of the old model alone
950 300.0 0.0 0.0 90.0 0 !an ocean plate of the old model alone
960 200.0 0.0 0.0 10.0 0 !an ocean plate long before the join, its number also in the young file
960 300.0 0.0 0.0 90.0 0 !an ocean plate long before the join
203 0.0 90.0 0.0 0.0 101 !a terrane the young model does not divide off
203 100.0 90.0 0.0 0.0 101 !a terrane: part of the continent after 100 Ma
203 300.0 45.0 45.0 30.0 101 !a terrane: it moves against the continent before
"""


def test_two_models_are_joined_in_time():
    """Up to the join the young model comes through untouched (rows out of order included); a plate with crust on
    both sides stands in one place at the join and keeps the older motion of the old model relative to the plate it
    is fixed to, also where the old model numbers it differently and where it has a rotation today; a plate that
    only carries lines of the old model keeps the old rows; a plate of the old model alone is as it was; a terrane that
    only the old model divides off rides on its host after the join and keeps its own older motion."""
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        (tmp / "young.rot").write_text(YOUNG)
        (tmp / "old.rot").write_text(OLD)
        young, old = RotationFile(tmp / "young.rot"), RotationFile(tmp / "old.rot")
        made, report = splice(young, old, 100.0, hung=[701, 101, 102], source={102: 202}, host={203: 101})
        made.write(tmp / "joined.rot")
        joined = RotationFile(tmp / "joined.rot")
        assert young_side_differs(young, tmp / "joined.rot", 100.0, [0, 10, 20, 35, 50, 60, 70, 80, 99.9]) == []
        assert [r.time for r in joined.sequences[103]] == [0.0, 60.0, 20.0, 80.0]                  # as written, not sorted
        assert report["not_hung"] == {} and report["turned"][701] < 1e-6 and report["turned"][101] > 5.0
        assert report["tangled"] == [104]                                                         # a plate the young file holds twice
        for pid in (701, 101, 102):                                                                # one place at the join
            assert angle_between(joined.relative(100.001, pid, 0), young.relative(100.0, pid, 0)) < 0.01, pid
        stage = lambda f, pid, fixed: f.model.get_rotation(250.0, pid, 150.0, fixed)              # noqa: E731
        assert angle_between(stage(joined, 101, 0), stage(old, 101, 0)) < 1e-3                     # the older motion is the old model's
        assert angle_between(stage(joined, 102, 101), stage(old, 202, 101)) < 1e-3
        assert angle_between(joined.relative(200.0, 900, 0), old.relative(200.0, 900, 0)) < 1e-6   # lines of the old model stay
        assert angle_between(joined.relative(99.0, 900, 0), young.relative(99.0, 900, 0)) < 1e-6
        assert angle_between(joined.relative(200.0, 950, 0), old.relative(200.0, 950, 0)) < 1e-6
        assert [r.time for r in joined.sequences[960]] == [0.0, 50.0, 200.0, 300.0]                  # both lives of the number are kept
        assert joined.span(103)[1] == 80.0                                                         # a young plate alone ends before the join
        assert all(angle_between(joined.relative(t, 203, 0), young.relative(t, 101, 0)) < 1e-6 for t in (0, 50, 100))    # the terrane rides on its host
        assert angle_between(joined.relative(100.001, 203, 0), young.relative(100.0, 101, 0)) < 0.01                    # and does not jump at the join
        assert angle_between(stage(joined, 203, 101), stage(old, 203, 101)) < 1e-3 and angle_between(stage(old, 203, 101), stage(old, 101, 101)) > 1.0
        alias = report["alias"]                               # the old model's own paths, for its boundary lines
        assert set(alias) == {101, 202, 203} and 900 not in alias and 701 not in alias
        assert all(angle_between(joined.relative(t, alias[m], 0), old.relative(t, m, 0)) < 1e-6 for m in alias for t in (100.5, 150, 200, 300))
        assert angle_between(joined.relative(200.0, 101, 0), old.relative(200.0, 101, 0)) > 5.0     # while the crust is turned
        import pygplates
        line = pygplates.Feature.create_reconstructable_feature(pygplates.FeatureType.gpml_subduction_zone,
                                                                pygplates.PolylineOnSphere([(0, 0), (0, 10)]), valid_time=(300, 100.01), reconstruction_plate_id=101)
        assert realias([line], alias) == 1 and line.get_reconstruction_plate_id() == alias[101]
        ridge = pygplates.Feature.create_tectonic_section(pygplates.FeatureType.gpml_mid_ocean_ridge, pygplates.PolylineOnSphere([(0, 0), (0, 10)]),
                                                          valid_time=(300, 100.01), left_plate=101, right_plate=900, reconstruction_method="HalfStageRotationVersion3")
        assert realias([ridge], alias) == 1 and (ridge.get_left_plate(), ridge.get_right_plate()) == (alias[101], 900)   # a ridge lies between its flanks


def test_features_are_cut_at_the_join():
    """Of the young model a feature lives up to the join, of the old model before it; none lives on both sides, and
    every feature keeps its ID."""
    import pygplates

    def feature(begin, end):
        f = pygplates.Feature.create_reconstructable_feature(pygplates.FeatureType.gpml_unclassified_feature,
                                                             pygplates.PolylineOnSphere([(0, 0), (0, 10)]), valid_time=(begin, end))
        return f

    spans = [(50, 0), (150, 60), (300, 100), (300, 200), (pygplates.GeoTimeInstant.create_distant_past(), 90)]
    young, old = [feature(b, e) for b, e in spans], [feature(b, e) for b, e in spans]
    ids = [f.get_feature_id().get_string() for f in young]
    kept = cut(young, 100.0, young=True)
    assert [f.get_feature_id().get_string() for f in kept] == [ids[0], ids[1], ids[4]]
    assert [f.get_valid_time() for f in kept] == [(50.0, 0.0), (100.0, 60.0), (100.0, 90.0)]
    kept = cut(old, 100.0, young=False)
    assert [f.get_valid_time()[1] for f in kept] == [100.01, 100.01, 200.0, 100.01] and kept[0].get_valid_time()[0] == 150.0


if __name__ == "__main__":
    tests = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    for t in tests:
        t()
        print("ok  ", t.__name__)
    print(f"{len(tests)} tests passed")
