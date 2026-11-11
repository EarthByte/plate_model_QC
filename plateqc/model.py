"""Plate model wrapper used by every criterion.

A model is described either by explicit files (the normal case for a model
under construction) or by a plate_model_manager name. The wrapper exposes the
few operations the criteria need: topological snapshots, plate partitioning of
present-day points, and fast reconstruction of many points at once.
"""
from __future__ import annotations

import collections
import sys
from pathlib import Path

import numpy as np
import pygplates
from gplately.ptt.utils import points_in_polygons

from . import geo
from .config import resolve_path


def _as_list(x):
    if x is None:
        return []
    if isinstance(x, (str, Path)):
        return [str(x)]
    return [str(i) for i in x]


def _files_from_pmm(cfg):
    m = cfg["model"]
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
    pm = manager.get_model(m["pmm_name"], data_dir=data_dir)
    if pm is None:
        raise RuntimeError(f"plate_model_manager does not know model '{m['pmm_name']}'")

    def layer(getter, name):
        try:
            return _as_list(getter())
        except Exception:
            try:
                return _as_list(pm.get_layer(name, return_none_if_not_exist=True))
            except Exception:
                return []

    return dict(
        rotation_files=_as_list(pm.get_rotation_model()),
        topology_files=_as_list(pm.get_topologies()),
        static_polygons=layer(pm.get_static_polygons, "StaticPolygons"),
        continental_polygons=layer(pm.get_continental_polygons, "ContinentalPolygons"),
        coastlines=layer(pm.get_coastlines, "Coastlines"),
    )


class PlateModel:
    """Rotation model, topologies and polygon layers of one plate model."""

    def __init__(self, cfg):
        m = cfg["model"]
        self.name = m["name"]
        self.anchor = int(m.get("anchor_plate_id", 0))
        self.frame = m.get("frame", "unknown")            # 'mantle' | 'paleomag' | 'unknown'
        pm_anchor = m.get("paleomag_anchor_plate_id")
        self.paleomag_anchor = None if pm_anchor is None else int(pm_anchor)

        if m.get("source", "files") == "pmm":
            files = _files_from_pmm(cfg)
        else:
            files = {k: [str(resolve_path(cfg, p)) for p in _as_list(m.get(k))]
                     for k in ("rotation_files", "topology_files", "static_polygons",
                               "continental_polygons", "coastlines")}
        for key in ("rotation_files", "topology_files", "static_polygons"):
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
        self.topological_model = pygplates.TopologicalModel(
            self.topology_features, self.rotation_model, anchor_plate_id=self.anchor)

        self.static_features = []
        for f in files["static_polygons"]:
            self.static_features.extend(pygplates.FeatureCollection(f))
        self.continent_features = []
        for f in files["continental_polygons"] or files["static_polygons"]:
            self.continent_features.extend(pygplates.FeatureCollection(f))
        self.has_continents = bool(files["continental_polygons"])

        # Present-day static polygons for partitioning data points.
        self._sp_polys, self._sp_proxy = [], []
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
        self._plate_names = {pid: c.most_common(1)[0][0] for pid, c in names.items()}
        self._rot_cache = {}

    # ------------------------------------------------------------------ names
    def plate_name(self, pid):
        """Name of a plate ID taken from the static polygons (or the ID itself)."""
        if pid is None or (isinstance(pid, float) and np.isnan(pid)):
            return "unassigned"
        pid = int(pid)
        return self._plate_names.get(pid, str(pid))

    def plate_label(self, pid):
        if pid is None or (isinstance(pid, float) and np.isnan(pid)):
            return "unassigned"
        name = self.plate_name(pid)
        return f"{name} ({int(pid)})" if name != str(int(pid)) else str(int(pid))

    # ----------------------------------------------------------- partitioning
    def partition(self, lon, lat):
        """Plate ID and polygon appearance age of present-day points.

        Returns (plate_id, begin_age) float arrays; NaN where a point lies in
        no static polygon.
        """
        xyz = geo.lonlat_to_xyz(lon, lat)
        pts = [pygplates.PointOnSphere(*p) for p in xyz]
        found = points_in_polygons.find_polygons(pts, self._sp_polys, self._sp_proxy)
        pid = np.array([f[0] if f is not None else np.nan for f in found], dtype=float)
        begin = np.array([f[1] if f is not None else np.nan for f in found], dtype=float)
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
