"""Everything the criteria need from one reconstruction time, computed once.

`Snap` resolves the topologies at time t and exposes two tables:

* `boundaries` - points every `boundary_spacing_deg` along all plate boundaries
  with boundary type, the plates on either side, the convergence velocity and
  the velocity of the boundary itself;
* `grid` - an equal-area global grid with the plate containing each node, its
  velocity, a continental flag and the number of plate polygons covering it.
"""
from __future__ import annotations

import functools

import numpy as np
import pandas as pd
import pygplates
from gplately.ptt.utils import points_in_polygons

from . import geo

_CMS = pygplates.VelocityUnits.cms_per_yr
_SZ = pygplates.FeatureType.gpml_subduction_zone
_GRID_CACHE = {}


def _grid_points(n):
    """Equal-area grid as unit vectors and as pyGPlates points, cached per number of nodes."""
    if n not in _GRID_CACHE:
        xyz = geo.fibonacci_sphere(n)
        _GRID_CACHE[n] = (xyz, [pygplates.PointOnSphere(*p) for p in xyz])
    return _GRID_CACHE[n]


def _plate_of(loc):
    """(plate id, name, is_network) of a TopologyPointLocation."""
    b = loc.located_in_resolved_boundary()
    if b is not None:
        f = b.get_feature()
        return f.get_reconstruction_plate_id(), f.get_name() or "", False
    n = loc.located_in_resolved_network()
    if n is not None:
        f = n.get_feature()
        return f.get_reconstruction_plate_id(), f.get_name() or "", True
    return np.nan, "", False


def _kind_of(stat, cache):
    """(feature type, name, feature ID, polarity) of the boundary a point lies on.

    The kind of a boundary is that of the section the plate polygon is built from. Where that section
    is a topological line, pygplates hands out the piece of the line the point lies on as
    `boundary_feature`, often an unclassified point or line: a trench or a ridge drawn as a topological
    line would be read as no trench and no ridge. `cache` is a dict kept for one table."""
    feat = stat.shared_sub_segment.get_feature()
    # keyed by feature ID: Python wrappers are temporaries, so id() is not unique
    key = feat.get_feature_id().get_string()
    if key not in cache:
        is_line = feat.get_topological_geometry() is not None
        if not is_line:
            feat = stat.boundary_feature
        ftype = feat.get_feature_type().get_name()
        pol = ""
        if feat.get_feature_type() == _SZ:
            pol = feat.get_enumeration(pygplates.PropertyName.gpml_subduction_polarity) or "Missing"
        cache[key] = (ftype, feat.get_name() or "", feat.get_feature_id().get_string(), pol, is_line)
    ftype, fname, fid, pol, is_line = cache[key]
    if is_line and ftype == "SubductionZone":
        pol = _polarity_on_line(stat, pol)
    return ftype, fname, fid, pol


def _polarity_on_line(stat, polarity):
    """Polarity of a trench that is a topological line, in the sense of the table: 'Left' where the
    overriding plate is the plate on the left of the boundary at this point.

    The polarity stored with a topological line refers to the direction of the line as a whole, and a
    piece of it can run the other way. pygplates knows which of the two plates overrides; that plate is
    looked up on either side of the point. The stored polarity is kept where pygplates cannot tell
    (the stretch is not shared by exactly two plates)."""
    try:
        plates = stat.shared_sub_segment.get_overriding_and_subducting_plates()
    except Exception:
        plates = None
    if not plates:
        return polarity
    over = plates[0].get_feature().get_feature_id()
    for side, loc in (("Left", stat.left_plate), ("Right", stat.right_plate)):
        topology = loc.located_in_resolved_boundary() or loc.located_in_resolved_network()
        if topology is not None and topology.get_feature().get_feature_id() == over:
            return side
    return polarity


class Snap:
    """State of a plate model at one reconstruction time.

    `t` is the time in Ma, `dt` the stage length for velocities in Myr, and
    `rigid_only` is True for a model without plate boundaries. Two tables are
    computed on first use.

    `boundaries`, one row per boundary point:

    ========== ================================================================
    x, y, z    unit vector of the point (lon, lat in degrees as well)
    nx, ny, nz boundary normal, pointing to the left plate
    length_km  length of boundary that the point stands for
    ftype      feature type (SubductionZone, MidOceanRidge, Transform, ...)
    fname, fid name and feature ID of the boundary feature
    polarity   subduction polarity: Left, Right, Missing, or '' for other types
    conv_orth  boundary-normal relative velocity, cm/yr, positive = convergence
    conv_par   boundary-parallel relative velocity, cm/yr
    bvel_orth  velocity of the boundary itself along its normal, cm/yr
    left_pid, right_pid, left_name, right_name
               plates on either side (NaN where there is none)
    network    True where either side is a deforming network
    ========== ================================================================

    `grid`, one row per node of the equal-area grid:

    ============ ==============================================================
    x, y, z      unit vector of the node (lon, lat in degrees as well)
    pid, plate   plate ID and name of the plate containing the node (NaN, '')
    network      True inside a deforming network
    vx, vy, vz   velocity in the anchor frame, cm/yr; speed is its magnitude
    cover        number of plate polygons covering the node (1 in a clean model)
    located      True where the node lies in a plate or a network
    continental  True inside a continental polygon reconstructed to `t`
    cont_cover   number of different plates whose continental polygons cover it
    ============ ==============================================================

    For a model without plate boundaries `boundaries` is empty, and the grid
    nodes inside the reconstructed continental polygons carry the plate ID and
    velocity of their polygon.

    Velocities are taken over the stage that ends at `t`, [t+dt, t]. With
    `sampling.stage_at_slice_start: own` (the default) a boundary line or
    plate polygon whose life begins at `t` (it does not exist at t+dt) is
    read over the stage that begins there, [t, t-dt], the stage it was drawn
    for; with `before` it is read over the stage that ends there too. With
    `after` every feature is read over [t, t-dt] at every time but the
    present: the boundaries resolved at `t` are those of the stage that begins
    there, whether a line is new at `t` or only newly a plate boundary."""
    def __init__(self, model, t, cfg):
        """Resolve the topologies at time `t` (nothing to resolve without plate boundaries) and choose
        the stage used for velocities."""
        self.model = model
        self.t = float(t)
        self.cfg = cfg
        s = cfg["sampling"]
        self.dt = float(s.get("velocity_delta_myr", 1.0))
        max_age = cfg["model"].get("max_age")
        # Velocities over [t+dt, t]; at the oldest time of the model the stage
        # [t, t-dt] is used so that no rotation is extrapolated.
        # With `stage_at_slice_start: after` every time but the present is read over [t, t-dt]: the
        # plate boundaries resolved at t are those of the stage that begins there.
        stage = str(s.get("stage_at_slice_start", "own"))
        if stage not in ("before", "own", "after"):
            raise ValueError(f"sampling.stage_at_slice_start: {stage!r} (before, own or after)")
        if (max_age is not None and self.t + self.dt > float(max_age)) or (stage == "after" and self.t - self.dt >= 0):
            self.dt_type = pygplates.VelocityDeltaTimeType.t_to_t_minus_delta_t
        else:
            self.dt_type = pygplates.VelocityDeltaTimeType.t_plus_delta_t_to_t
        self.rigid_only = not model.has_topology
        # A plate polygon or boundary line whose life begins at this time is drawn for the stage
        # that begins here. With `stage_at_slice_start: own` (the default) its motion is read over
        # [t, t-dt]; with `before` over the stage that ends here, as for every other feature.
        self.own_stage = (stage == "own" and not self.rigid_only
                          and self.t - self.dt >= 0
                          and self.dt_type == pygplates.VelocityDeltaTimeType.t_plus_delta_t_to_t)
        if self.rigid_only:
            self.snapshot, self.topologies, self.plates, self.networks = None, [], [], []
            return
        self.snapshot = model.topological_model.topological_snapshot(self.t)
        self.topologies = self.snapshot.get_resolved_topologies()
        self.plates = [tp for tp in self.topologies
                       if isinstance(tp, pygplates.ResolvedTopologicalBoundary)]
        self.networks = [tp for tp in self.topologies
                         if isinstance(tp, pygplates.ResolvedTopologicalNetwork)]

    def begins_here(self, feature):
        """True for a feature that does not live one stage before this time: its life begins here."""
        return float(feature.get_valid_time()[0]) < self.t + self.dt

    # ------------------------------------------------------------ boundaries
    _BOUNDARY_COLUMNS = [
        "x", "y", "z", "nx", "ny", "nz", "length_km", "ftype", "fname", "fid", "polarity",
        "conv_orth", "conv_par", "bvel_orth", "left_pid", "right_pid",
        "left_name", "right_name", "network"]

    @functools.cached_property
    def boundaries(self):
        """Table of boundary points (see the class docstring); empty for a model without plate boundaries."""
        if self.rigid_only:                    # a model without plate boundaries
            df = pd.DataFrame(columns=self._BOUNDARY_COLUMNS)
            df["lon"], df["lat"] = [], []
            return df
        spacing = np.radians(float(self.cfg["sampling"]["boundary_spacing_deg"]))
        stats = self.snapshot.calculate_plate_boundary_statistics(
            spacing, velocity_delta_time=self.dt, velocity_delta_time_type=self.dt_type,
            velocity_units=_CMS)
        own = None
        if self.own_stage:
            # the same points with the motion of the stage that begins at this time
            own = self.snapshot.calculate_plate_boundary_statistics(
                spacing, velocity_delta_time=self.dt,
                velocity_delta_time_type=pygplates.VelocityDeltaTimeType.t_to_t_minus_delta_t,
                velocity_units=_CMS)
            if len(own) != len(stats):
                own = None
        rows = []
        feat_cache, born = {}, {}
        for k, s in enumerate(stats):
            ftype, fname, fid, pol = _kind_of(s, feat_cache)
            lp, ln, lnet = _plate_of(s.left_plate)
            rp, rn, rnet = _plate_of(s.right_plate)
            x, y, z = s.boundary_point.to_xyz()
            nx, ny, nz = s.boundary_normal.to_xyz()
            v = s
            if own is not None:
                if fid not in born:
                    born[fid] = self.begins_here(s.shared_sub_segment.get_feature())
                if born[fid] and own[k].boundary_point == s.boundary_point:
                    v = own[k]
            rows.append((x, y, z, nx, ny, nz, s.boundary_length * geo.EARTH_RADIUS_KM,
                         ftype, fname, fid, pol,
                         v.convergence_velocity_orthogonal, v.convergence_velocity_parallel,
                         v.boundary_velocity_orthogonal, lp, rp, ln, rn, lnet or rnet))
        df = pd.DataFrame(rows, columns=self._BOUNDARY_COLUMNS)
        if len(df):
            df["lon"], df["lat"] = geo.xyz_to_lonlat(df[["x", "y", "z"]].values)
        else:
            df["lon"], df["lat"] = [], []
        # a rate that cannot be computed (no stage rotation at the oldest time) must not turn the
        # column into objects
        for c in ("conv_orth", "conv_par", "bvel_orth"):
            df[c] = pd.to_numeric(df[c], errors="coerce")
        return df

    @functools.cached_property
    def trenches(self):
        """Subduction-zone boundary points with overriding/subducting plates.

        `over_sign` is +1 where the overriding plate is on the left of the
        boundary (the side the normal points to), -1 on the right, 0 if the
        polarity is missing or unknown. `trench_advance` is the velocity of the
        trench orthogonal to itself, positive towards the overriding plate.
        """
        b = self.boundaries
        tr = b[b["ftype"] == "SubductionZone"].copy()
        sign = np.where(tr["polarity"] == "Left", 1, np.where(tr["polarity"] == "Right", -1, 0))
        tr["over_sign"] = sign
        left = sign >= 0
        tr["over_pid"] = np.where(left, tr["left_pid"], tr["right_pid"])
        tr["sub_pid"] = np.where(left, tr["right_pid"], tr["left_pid"])
        tr["over_name"] = np.where(left, tr["left_name"], tr["right_name"])
        tr["sub_name"] = np.where(left, tr["right_name"], tr["left_name"])
        tr["trench_advance"] = np.where(sign == 0, np.nan, tr["bvel_orth"] * sign)
        return tr.reset_index(drop=True)

    def side_is_continental(self, pts, sign, offset_km):
        """Is the crust `offset_km` to the given side of boundary points continental?

        `pts` is a boundary table (x, y, z and the boundary normal), `sign` +1
        for the left side and -1 for the right side (scalar or per-point array).
        """
        if len(pts) == 0:
            return np.zeros(0, dtype=bool)
        p = pts[["x", "y", "z"]].values
        n = pts[["nx", "ny", "nz"]].values
        d = offset_km / geo.EARTH_RADIUS_KM
        q = p * np.cos(d) + n * (np.asarray(sign, dtype=float).reshape(-1, 1) * np.sin(d))
        q /= np.linalg.norm(q, axis=1)[:, None]
        return self.model.in_continent(q, self.t)

    # ------------------------------------------------------------------ grid
    def _rigid_grid(self, xyz):
        """Grid of a model without plate boundaries: the rigid blocks carry the plate IDs."""
        n = len(xyz)
        cont = self.model.continent_plates(xyz, self.t)
        self._cont_sets = cont
        pid = np.array([c[0] if c else np.nan for c in cont], dtype=float)
        v = np.full((n, 3), np.nan)
        older = self.dt_type == pygplates.VelocityDeltaTimeType.t_plus_delta_t_to_t
        t_old, t_young = (self.t + self.dt, self.t) if older else (self.t, self.t - self.dt)
        for p in np.unique(pid[np.isfinite(pid)]):
            w = self.model.stage_omega(p, t_old, t_young)
            if w is not None:
                m = pid == p
                v[m] = np.cross(w, xyz[m]) * geo.EARTH_RADIUS_KM * 0.1          # cm/yr
        df = pd.DataFrame({"x": xyz[:, 0], "y": xyz[:, 1], "z": xyz[:, 2], "pid": pid,
                           "plate": [self.model.plate_name(p) if np.isfinite(p) else "" for p in pid],
                           "network": False, "vx": v[:, 0], "vy": v[:, 1], "vz": v[:, 2],
                           "speed": np.linalg.norm(v, axis=1), "cover": [len(c) for c in cont]})
        df["located"] = np.isfinite(pid)
        df["continental"] = df["located"]
        df["cont_cover"] = df["cover"]
        df["lon"], df["lat"] = geo.xyz_to_lonlat(xyz)
        self._cover_sets = [None] * n
        return df

    @functools.cached_property
    def grid(self):
        """Table of grid nodes (see the class docstring)."""
        n = int(self.cfg["sampling"]["grid_points"])
        xyz, pts = _grid_points(n)
        if self.rigid_only:
            return self._rigid_grid(xyz)
        vels, locs = self.snapshot.get_point_velocities(
            pts, velocity_delta_time=self.dt, velocity_delta_time_type=self.dt_type,
            velocity_units=_CMS, return_point_locations=True)
        v = np.array([vel.to_xyz() if vel is not None else (np.nan, np.nan, np.nan) for vel in vels])
        # rigid-plate polygons covering each node (exactly one in a clean model)
        polys = [tp.get_resolved_boundary() for tp in self.plates]
        found = points_in_polygons.find_polygons(pts, polys, list(range(len(polys))),
                                                 all_polygons=True)
        cover = np.array([0 if f is None else len(f) for f in found])
        first = np.array([-1 if f is None else f[0] for f in found])
        ppid = np.array([tp.get_feature().get_reconstruction_plate_id() for tp in self.plates] + [np.nan],
                        dtype=float)
        pname = np.array([tp.get_feature().get_name() or "" for tp in self.plates] + [""], dtype=object)
        pid, name = ppid[first], pname[first]
        net = np.zeros(n, dtype=bool)
        # nodes of a plate polygon or network whose life begins at this time (used with `own_stage`)
        young = np.array([self.begins_here(tp.get_feature()) for tp in self.plates] + [False])[first] \
            if self.own_stage else np.zeros(n, dtype=bool)
        if self.networks:
            for i, loc in enumerate(locs):
                nw = loc.located_in_resolved_network()
                if nw is not None:
                    net[i] = True
                    if first[i] < 0:
                        f = nw.get_feature()
                        pid[i], name[i] = f.get_reconstruction_plate_id(), f.get_name() or ""
                        if self.own_stage:
                            young[i] = self.begins_here(f)
        if self.own_stage and young.any():
            idx = np.where(young)[0]
            vo = self.snapshot.get_point_velocities(
                [pts[i] for i in idx], velocity_delta_time=self.dt,
                velocity_delta_time_type=pygplates.VelocityDeltaTimeType.t_to_t_minus_delta_t,
                velocity_units=_CMS)
            v[idx] = np.array([vel.to_xyz() if vel is not None else (np.nan, np.nan, np.nan) for vel in vo])
        df = pd.DataFrame({"x": xyz[:, 0], "y": xyz[:, 1], "z": xyz[:, 2],
                           "pid": pid, "plate": name, "network": net,
                           "vx": v[:, 0], "vy": v[:, 1], "vz": v[:, 2],
                           "speed": np.linalg.norm(v, axis=1), "cover": cover})
        df["located"] = np.isfinite(pid) | net
        self._cont_sets = self.model.continent_plates(xyz, self.t)
        df["cont_cover"] = [len(c) for c in self._cont_sets]
        df["continental"] = df["cont_cover"] > 0
        df["lon"], df["lat"] = geo.xyz_to_lonlat(xyz)
        self._cover_sets = found
        return df

    def continental_overlaps(self):
        """Sets of plate IDs whose continental polygons overlap, with the grid nodes in each
        overlap, and the depth of every grid node inside an overlap (km, NaN elsewhere).

        An overlap that the polygons already have at the present day, between
        plates that lie at this time as they lie today, is left out: it
        belongs to the polygon file and not to the reconstruction."""
        g = self.grid
        pairs, as_today = {}, {}
        for i, c in enumerate(self._cont_sets):
            if len(c) > 1:
                if c not in as_today:
                    as_today[c] = self.model.overlap_as_today(c, self.t)
                if not as_today[c]:
                    pairs.setdefault(c, []).append(i)
        depth = np.full(len(g), np.nan)
        idx = [i for v in pairs.values() for i in v]
        if idx:
            depth[idx] = self.model.overlap_depth(g[["x", "y", "z"]].values[idx], self.t)
        return pairs, depth

    def crust_against_plate(self, min_cm_yr=0.0):
        """Speed of continental crust relative to the rigid plate whose polygon it lies in.

        For every continental grid node inside exactly one rigid plate polygon
        (not in a deforming network) the speed (cm/yr) of its continental block
        relative to that plate is taken over the stage before and the stage
        after the time; the smaller of the two is kept, so that a topology
        slice beginning at this time is not read as motion. Where several
        continental blocks cover a node the slowest counts. Returns a table of
        the nodes moving faster than `min_cm_yr`: grid index, block, plate,
        speed and the distance of the node from the plate's outline (km).
        """
        cols = ["node", "block", "plate", "speed", "inner_km"]
        if self.rigid_only:
            return pd.DataFrame(columns=cols)
        g = self.grid
        xyz = g[["x", "y", "z"]].values
        stages = [(self.t + self.dt, self.t)]
        if self.t - self.dt >= 0:
            stages.append((self.t, self.t - self.dt))
        max_age = self.cfg["model"].get("max_age")
        if max_age is not None and self.t + self.dt > float(max_age):
            stages = stages[1:]
        om = {}

        def omegas(p):
            if p not in om:
                om[p] = [self.model.stage_omega(int(p), a, b) for a, b in stages]
            return om[p]

        ok = (g["cover"].values == 1) & ~g["network"].values & np.isfinite(g["pid"].values) \
            & (g["cont_cover"].values > 0)
        rows = []
        for i in np.where(ok)[0]:
            P = int(g["pid"].values[i])
            blocks = self._cont_sets[i]
            if P in blocks:
                continue
            wp = omegas(P)
            best, who = None, None
            for c in blocks:
                wc = omegas(c)
                sp = [np.linalg.norm(np.cross(a - b, xyz[i])) * geo.EARTH_RADIUS_KM * 0.1
                      for a, b in zip(wc, wp) if a is not None and b is not None]
                if not sp:
                    continue
                if best is None or min(sp) < best:
                    best, who = min(sp), c
            if best is not None and best > min_cm_yr:
                rows.append((int(i), int(who), P, float(best)))
        if not rows:
            return pd.DataFrame(columns=cols)
        out = pd.DataFrame(rows, columns=cols[:4])
        polys = {}
        for tp in self.plates:
            polys.setdefault(tp.get_feature().get_reconstruction_plate_id(), []).append(tp.get_resolved_boundary())
        inner = []
        for i, P in zip(out["node"].values, out["plate"].values):
            pt = pygplates.PointOnSphere(*xyz[i])
            inner.append(min((pygplates.GeometryOnSphere.distance(pt, q) * geo.EARTH_RADIUS_KM
                              for q in polys.get(P, []) if q.is_point_in_polygon(pt)), default=0.0))
        out["inner_km"] = inner
        return out

    def overlap_pairs(self):
        """Plate pairs whose polygons overlap, with the number of grid nodes in each overlap."""
        _ = self.grid
        pairs = {}
        for i, f in enumerate(self._cover_sets):
            if f is not None and len(f) > 1:
                key = tuple(sorted(set(f)))
                pairs.setdefault(key, []).append(i)
        return pairs
