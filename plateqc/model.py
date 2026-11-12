"""Plate model wrapper used by every criterion.

A model is described either by explicit files (the normal case for a model
under construction) or by a plate_model_manager name. The wrapper exposes the
few operations the criteria need: topological snapshots, plate partitioning of
present-day points, and fast reconstruction of many points at once.
"""
from __future__ import annotations

import collections
import itertools
import math
import sys
from pathlib import Path

import numpy as np
import pygplates
from gplately.ptt.utils import points_in_polygons

from . import geo
from .config import resolve_path


def _as_list(x):
    """A list of strings from None, a single path or a sequence of paths."""
    if x is None:
        return []
    if isinstance(x, (str, Path)):
        return [str(x)]
    return [str(i) for i in x]


def _files_from_pmm(cfg, name=None):
    """Files of a model of the plate model manager.

    The model is downloaded into, or read from, the cache folder `pmm_data_dir`.
    Layers that the model does not have are returned as empty lists. `name`
    selects a model other than the one under test (used for the companion
    model that supplies a paleomagnetic frame)."""
    m = cfg["model"]
    name = name or m["pmm_name"]
    data_dir = str(resolve_path(cfg, m.get("pmm_data_dir", "data/plate_models")))
    Path(data_dir).mkdir(parents=True, exist_ok=True)
    manager = None
    helper = resolve_path(cfg, m.get("pmm_helper_dir"))
    if helper is not None and (helper / "pmm_local.py").exists():
        # LocalFirstPMM (GPlately-pyGMT tutorial suite) keeps working when the
        # plate-model server cannot be reached and the model is already cached.
        sys.path.insert(0, str(helper))
        try:
            from pmm_local import LocalFirstPMM
            manager = LocalFirstPMM()
        except Exception:
            manager = None
    if manager is None:
        from plate_model_manager import PlateModelManager
        manager = PlateModelManager()
    pm = manager.get_model(name, data_dir=data_dir)
    if pm is None:
        raise RuntimeError(f"plate_model_manager does not know model '{name}'")

    def layer(getter, name):
        """Files of one layer, or [] if the model has no such layer."""
        try:
            return _as_list(getter())
        except Exception:
            try:
                return _as_list(pm.get_layer(name, return_none_if_not_exist=True))
            except Exception:
                return []

    return dict(
        rotation_files=_as_list(pm.get_rotation_model()),
        topology_files=layer(pm.get_topologies, "Topologies"),
        static_polygons=layer(pm.get_static_polygons, "StaticPolygons"),
        continental_polygons=layer(pm.get_continental_polygons, "ContinentalPolygons"),
        coastlines=layer(pm.get_coastlines, "Coastlines"),
    )


class PlateModel:
    """Rotation model, topologies and polygon layers of one plate model."""

    def __init__(self, cfg):
        """Load the files named by `cfg['model']`.

        Builds the rotation model, the topological model (if the model has
        plate boundaries), the paleomagnetic frame and the present-day static
        polygons used to assign plate IDs to data."""
        m = cfg["model"]
        self.name = m["name"]
        self.anchor = int(m.get("anchor_plate_id", 0))
        self.frame = m.get("frame", "unknown")            # 'mantle' | 'paleomag' | 'unknown'
        # a model may change its frame with age: (frame, youngest age, oldest age) per interval
        self.frame_intervals = [(str(iv["frame"]), float(iv.get("min", 0.0)), float(iv["max"]))
                                for iv in (m.get("frame_intervals") or [])]
        pm_anchor = m.get("paleomag_anchor_plate_id")
        self.paleomag_anchor = None if pm_anchor is None else int(pm_anchor)

        if m.get("source", "files") == "pmm":
            files = _files_from_pmm(cfg)
        else:
            files = {k: [str(resolve_path(cfg, p)) for p in _as_list(m.get(k))]
                     for k in ("rotation_files", "topology_files", "static_polygons",
                               "continental_polygons", "coastlines")}
        if not m.get("topologies", True):
            files["topology_files"] = []          # evaluated as a rotation-only model
        for key in ("rotation_files", "static_polygons"):
            if not files[key]:
                raise FileNotFoundError(f"model '{self.name}': no files given for '{key}'")
        for key, paths in files.items():
            for p in paths:
                if not Path(p).exists():
                    raise FileNotFoundError(f"model '{self.name}', {key}: {p} does not exist")
        self.files = files

        self.rotation_model = pygplates.RotationModel(files["rotation_files"])
        self.topology_features = []
        for f in files["topology_files"]:
            self.topology_features.extend(pygplates.FeatureCollection(f))
        # A model without plate boundaries (rotations and polygons only) has no topological model.
        self.has_topology = any(f.get_topological_geometry() is not None for f in self.topology_features)
        self.topological_model = (pygplates.TopologicalModel(
            self.topology_features, self.rotation_model, anchor_plate_id=self.anchor)
            if self.has_topology else None)

        # Paleomagnetic frame: an anchor plate of the model's own rotations, or the rotation
        # files of the companion model that shares the relative plate motions. With
        # `via_plate_id` only the absolute motion of that one plate is taken from the
        # companion and every other plate keeps the model's own motion relative to it.
        self._pm_rotation_model, self._pm_anchor, self._pm_via = None, self.paleomag_anchor, None
        pr = m.get("paleomag_rotation")
        if pr:
            pf = (_files_from_pmm(cfg, pr["pmm_name"])["rotation_files"] if pr.get("pmm_name")
                  else [str(resolve_path(cfg, p)) for p in _as_list(pr.get("files"))])
            for p in pf:
                if not Path(p).exists():
                    raise FileNotFoundError(f"model '{self.name}', paleomag_rotation: {p} does not exist")
            self._pm_rotation_model = pygplates.RotationModel(pf)
            self._pm_anchor = int(pr.get("anchor_plate_id", 0))
            if pr.get("via_plate_id") is not None:
                self._pm_via = int(pr["via_plate_id"])
            self.files["paleomag_rotation_files"] = pf
        self.has_paleomag_frame = self._pm_anchor is not None

        self.static_features = []
        for f in files["static_polygons"]:
            self.static_features.extend(pygplates.FeatureCollection(f))
        self.continent_features = []
        for f in files["continental_polygons"] or files["static_polygons"]:
            self.continent_features.extend(pygplates.FeatureCollection(f))
        self.has_continents = bool(files["continental_polygons"])

        # Present-day static polygons for partitioning data points.
        self._sp_polys, self._sp_proxy, self._sp_area = [], [], []
        names = collections.defaultdict(collections.Counter)
        for feat in self.static_features:
            pid = feat.get_reconstruction_plate_id()
            begin, _ = feat.get_valid_time()
            if feat.get_name():
                names[pid][feat.get_name()] += 1
            for g in feat.get_geometries():
                if isinstance(g, pygplates.PolygonOnSphere):
                    self._sp_polys.append(g)
                    self._sp_proxy.append((pid, float(begin)))
                    self._sp_area.append(g.get_area())
        self._plate_names = {pid: c.most_common(1)[0][0] for pid, c in names.items()}
        self._rot_cache = {}

    # ------------------------------------------------------------------ frame
    def frame_at(self, t):
        """Reference frame of the model at time `t`: that of the interval holding `t`, else `frame`."""
        for name, lo, hi in self.frame_intervals:
            if lo - 1e-9 <= float(t) <= hi + 1e-9:
                return name
        return self.frame

    def frame_text(self):
        """The frame in words, with the intervals in which it differs."""
        parts = [f"{name} at {lo:g}-{hi:g} Ma" for name, lo, hi in self.frame_intervals]
        return self.frame + ("" if not parts else "; " + ", ".join(parts))

    # ------------------------------------------------------------------ names
    def plate_name(self, pid):
        """Name of a plate ID taken from the static polygons (or the ID itself)."""
        if pid is None or (isinstance(pid, float) and np.isnan(pid)):
            return "unassigned"
        pid = int(pid)
        return self._plate_names.get(pid, str(pid))

    def plate_label(self, pid):
        """Plate name followed by its ID, for tables."""
        if pid is None or (isinstance(pid, float) and np.isnan(pid)):
            return "unassigned"
        name = self.plate_name(pid)
        return f"{name} ({int(pid)})" if name != str(int(pid)) else str(int(pid))

    # ----------------------------------------------------------- partitioning
    def partition(self, lon, lat, age=None):
        """Plate ID and polygon appearance age of present-day points.

        Returns (plate_id, begin_age) float arrays; NaN where a point lies in
        no static polygon. Static polygons of different plates overlap in
        places. A point inside several of them is given, in this order, to a
        plate that has a rotation at the age of the datum, to the smallest
        polygon (the most specific block), and to the lowest plate ID, so that
        the assignment is the same on every machine.
        """
        xyz = geo.lonlat_to_xyz(lon, lat)
        pts = [pygplates.PointOnSphere(*p) for p in xyz]
        found = points_in_polygons.find_polygons(pts, self._sp_polys, list(range(len(self._sp_polys))),
                                                 all_polygons=True)
        age = np.full(len(pts), np.nan) if age is None else np.asarray(age, dtype=float)
        pid = np.full(len(pts), np.nan)
        begin = np.full(len(pts), np.nan)
        for i, f in enumerate(found):
            if not f:
                continue
            k = f[0]
            if len({self._sp_proxy[j][0] for j in f}) > 1:
                def rank(j):
                    """Sort key of a candidate polygon: usable at the age of the datum first, then
                    small, then low plate ID."""
                    p = self._sp_proxy[j][0]
                    usable = np.isfinite(age[i]) and self.rotation(round(float(age[i])), p) is not None
                    return (not usable, self._sp_area[j], p)
                k = min(f, key=rank)
            pid[i], begin[i] = self._sp_proxy[k]
        return pid, begin

    # ---------------------------------------------------------- reconstruction
    def rotation(self, t, pid, anchor=None):
        """3x3 rotation matrix of plate `pid` at time `t`, or None if undefined."""
        anchor = self.anchor if anchor is None else int(anchor)
        key = (float(t), int(pid), anchor)
        if key not in self._rot_cache:
            if len(self._rot_cache) > 200000:
                self._rot_cache.clear()
            rot = self.rotation_model.get_rotation(
                float(t), int(pid), anchor_plate_id=anchor,
                use_identity_for_missing_plate_ids=False)
            self._rot_cache[key] = None if rot is None else geo.rotation_matrix(rot)
        return self._rot_cache[key]

    def pm_rotation(self, t, pid):
        """3x3 rotation of plate `pid` at `t` in the paleomagnetic frame, or None."""
        if self._pm_rotation_model is None:
            return None if self._pm_anchor is None else self.rotation(t, pid, self._pm_anchor)
        via = self._pm_via
        key = ("pm", float(t), int(pid) if via is None else via)
        if key not in self._rot_cache:
            rot = self._pm_rotation_model.get_rotation(
                float(t), key[2], anchor_plate_id=self._pm_anchor,
                use_identity_for_missing_plate_ids=False)
            self._rot_cache[key] = None if rot is None else geo.rotation_matrix(rot)
        if via is None:
            return self._rot_cache[key]
        own = self.rotation(t, pid, via)              # the model's motion of the plate relative to `via`
        return None if own is None or self._rot_cache[key] is None else self._rot_cache[key] @ own

    def stage_omega(self, pid, t_old, t_young):
        """Angular velocity (rad/Myr, forward in time) of plate `pid` over the stage
        [t_old, t_young] in the anchor frame, or None if the plate has no rotation there."""
        rot = self.rotation_model.get_rotation(
            float(t_young), int(pid), float(t_old), anchor_plate_id=self.anchor,
            use_identity_for_missing_plate_ids=False)
        return None if rot is None else _omega(rot, float(t_old) - float(t_young))

    def reconstruct_points(self, xyz, pid, t, anchor=None):
        """Reconstruct present-day unit vectors `xyz` (n, 3) with plate IDs `pid` to time `t`.

        Returns (xyz_t, ok) where ok is False for points whose plate has no
        rotation at `t` (those rows are left at NaN).
        """
        xyz = np.asarray(xyz, dtype=float)
        pid = np.asarray(pid, dtype=float)
        out = np.full(xyz.shape, np.nan)
        ok = np.zeros(len(xyz), dtype=bool)
        for p in np.unique(pid[np.isfinite(pid)]):
            R = self.rotation(t, int(p), anchor)
            if R is None:
                continue
            m = pid == p
            out[m] = xyz[m] @ R.T
            ok[m] = True
        return out, ok

    def continents_at(self, t):
        """Continental polygons reconstructed to `t`: (polygons, plate IDs)."""
        rfgs = []
        pygplates.reconstruct(self.continent_features, self.rotation_model, rfgs,
                              float(t), anchor_plate_id=self.anchor)
        polys, pids = [], []
        for r in rfgs:
            g = r.get_reconstructed_geometry()
            if isinstance(g, pygplates.PolygonOnSphere):
                polys.append(g)
                pids.append(r.get_feature().get_reconstruction_plate_id())
        return polys, pids

    def continent_plates(self, xyz, t, _cache={}):
        """For each unit vector, the sorted plate IDs of the continental polygons covering it at `t`."""
        key = (id(self), float(t))
        if key not in _cache:
            _cache.clear()
            _cache[key] = self.continents_at(t)
        polys, pids = _cache[key]
        if not polys or len(xyz) == 0:
            return [()] * len(xyz)
        pts = [pygplates.PointOnSphere(*p) for p in np.asarray(xyz, dtype=float)]
        found = points_in_polygons.find_polygons(pts, polys, pids, all_polygons=True)
        return [tuple(sorted(set(f))) if f else () for f in found]

    def present_day_overlap_pairs(self):
        """Pairs of plate IDs whose continental polygons overlap at the present day.

        Such an overlap is a property of the polygon file (a terrane drawn
        inside its continent, two outlines of one block under different plate
        IDs) and not of the reconstruction. Found once on the equal-area grid."""
        if getattr(self, "_present_pairs", None) is None:
            pairs = set()
            for c in self.continent_plates(geo.fibonacci_sphere(20000), 0.0):
                if len(c) > 1:
                    pairs.update(itertools.combinations(sorted(c), 2))
            self._present_pairs = pairs
        return self._present_pairs

    def placed_as_today(self, a, b, t, tol_deg=0.1):
        """Do plates `a` and `b` lie at `t` as they lie relative to each other today?"""
        rel = self.rotation_model.get_rotation(float(t), int(a), 0.0, int(b))
        if rel.represents_identity_rotation():
            return True
        return abs(math.degrees(rel.get_euler_pole_and_angle()[1])) < tol_deg

    def overlap_as_today(self, plates, t):
        """Is the overlap of these plates at `t` the one their polygons have at the present day?

        True if every pair of them overlaps at the present day and has not
        moved relative to each other between `t` and today."""
        today = self.present_day_overlap_pairs()
        return all(p in today and self.placed_as_today(p[0], p[1], t)
                   for p in itertools.combinations(sorted(plates), 2))

    def overlap_depth(self, xyz, t):
        """How deep points lie inside overlapping continental blocks of different plates (km).

        For each plate covering a point the distance to the outline of its
        polygon is taken; the depth is the smallest of these, that is the
        distance to the nearer edge of the overlap. NaN where fewer than two
        plates cover the point.
        """
        polys, pids = self.continents_at(t)
        out = np.full(len(xyz), np.nan)
        if not polys or len(xyz) == 0:
            return out
        pts = [pygplates.PointOnSphere(*p) for p in np.asarray(xyz, dtype=float)]
        found = points_in_polygons.find_polygons(pts, polys, list(range(len(polys))), all_polygons=True)
        for i, f in enumerate(found):
            if not f or len({pids[j] for j in f}) < 2:
                continue
            per_plate = {}
            for j in f:
                d = pygplates.GeometryOnSphere.distance(pts[i], polys[j]) * geo.EARTH_RADIUS_KM
                per_plate[pids[j]] = max(per_plate.get(pids[j], 0.0), d)
            out[i] = min(per_plate.values())
        return out

    def in_continent(self, xyz, t, _cache={}):
        """Boolean mask: which unit vectors lie inside continental polygons at `t`."""
        key = (id(self), float(t))
        if key not in _cache:
            _cache.clear()
            _cache[key] = self.continents_at(t)
        polys, pids = _cache[key]
        if not polys or len(xyz) == 0:
            return np.zeros(len(xyz), dtype=bool)
        pts = [pygplates.PointOnSphere(*p) for p in np.asarray(xyz, dtype=float)]
        found = points_in_polygons.find_polygons(pts, polys, pids)
        return np.array([f is not None for f in found], dtype=bool)


# ------------------------------------------------------------- plate-model server
_PMM_URLS = (
    "https://repo.gplates.org/webdav/pmm/config/models_v2.json",
    "https://www.earthbyte.org/webdav/pmm/config/models_v2_eb.json",
    "https://portal.gplates.org/static/pmm/config/models_v2_gp.json",
)


def pmm_server_status(timeout=5.0):
    """Why the plate-model server can or cannot be used from this environment.

    Returns (reachable, lines). The plate model manager needs the server only
    to download a model or to verify a cached one; a cached model loads
    without it. The lines name the cause when the server is not usable: an
    offline switch in the environment, a failed connection (with the error of
    each mirror) or a plate_model_manager that cannot be constructed.
    """
    import os
    from importlib import metadata
    lines = []
    try:
        lines.append(f"plate_model_manager {metadata.version('plate-model-manager')}")
    except Exception:
        lines.append("plate_model_manager: version not found")
    offline = os.environ.get("PMM_OFFLINE", "").strip().lower() in ("1", "true", "yes")
    if offline:
        lines.append("PMM_OFFLINE is set in the environment: the server is not contacted")
    proxies = [k for k in ("HTTPS_PROXY", "https_proxy", "HTTP_PROXY", "http_proxy", "REQUESTS_CA_BUNDLE",
                           "SSL_CERT_FILE", "CURL_CA_BUNDLE") if os.environ.get(k)]
    if proxies:
        lines.append("proxy or certificate variables set: " + ", ".join(proxies))
    answered = False
    try:
        import requests
    except Exception as exc:
        requests = None
        lines.append(f"requests cannot be imported ({exc})")
    if requests is not None and not offline:
        for url in _PMM_URLS:
            host = url.split("/")[2]
            try:
                code = requests.head(url, timeout=(timeout, timeout)).status_code
                lines.append(f"{host}: HTTP {code}")
                answered |= code == 200
            except Exception as exc:
                lines.append(f"{host}: {type(exc).__name__}: {str(exc)[:160]}")
    built = False
    if answered:
        try:
            from plate_model_manager import PlateModelManager
            PlateModelManager(timeout=(10, 120))
            built = True
        except Exception as exc:
            lines.append(f"PlateModelManager(timeout=...) fails: {type(exc).__name__}: {str(exc)[:160]}")
    return answered and built, lines


def _omega(rot, dt):
    """Angular velocity vector (rad/Myr) of a stage rotation over dt Myr."""
    if rot.represents_identity_rotation():
        return np.zeros(3)
    pole, angle = rot.get_euler_pole_and_angle()
    return np.array(pole.to_xyz()) * (angle / dt)
