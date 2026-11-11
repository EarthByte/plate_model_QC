"""Spherical geometry helpers shared by all criteria."""
from __future__ import annotations

import math

import numpy as np

EARTH_RADIUS_KM = 6371.0088


def lonlat_to_xyz(lon, lat):
    """Unit vectors (n, 3) of longitudes and latitudes given in degrees."""
    lon = np.radians(np.atleast_1d(np.asarray(lon, dtype=float)))
    lat = np.radians(np.atleast_1d(np.asarray(lat, dtype=float)))
    c = np.cos(lat)
    return np.column_stack([c * np.cos(lon), c * np.sin(lon), np.sin(lat)])


def xyz_to_lonlat(xyz):
    """Longitudes and latitudes in degrees of vectors (n, 3); the vectors need not be normalised."""
    xyz = np.atleast_2d(np.asarray(xyz, dtype=float))
    n = np.linalg.norm(xyz, axis=1)
    n[n == 0] = 1.0
    lat = np.degrees(np.arcsin(np.clip(xyz[:, 2] / n, -1.0, 1.0)))
    lon = np.degrees(np.arctan2(xyz[:, 1], xyz[:, 0]))
    return lon, lat


def chord_to_km(chord):
    """Great-circle distance (km) from a unit-sphere chord length."""
    return 2.0 * np.arcsin(np.clip(np.asarray(chord, dtype=float) / 2.0, 0.0, 1.0)) * EARTH_RADIUS_KM


def km_to_chord(km):
    """Unit-sphere chord length of a great-circle distance in km (the metric of the KD-trees)."""
    return 2.0 * np.sin(np.asarray(km, dtype=float) / EARTH_RADIUS_KM / 2.0)


def fibonacci_sphere(n):
    """n quasi-uniform, equal-area points on the unit sphere; returns xyz (n, 3)."""
    i = np.arange(n) + 0.5
    z = 1.0 - 2.0 * i / n
    phi = i * math.pi * (3.0 - math.sqrt(5.0))
    r = np.sqrt(1.0 - z * z)
    return np.column_stack([r * np.cos(phi), r * np.sin(phi), z])


def rotation_matrix(finite_rotation):
    """3x3 matrix of a pygplates.FiniteRotation (identity-safe)."""
    if finite_rotation.represents_identity_rotation():
        return np.eye(3)
    pole, angle = finite_rotation.get_euler_pole_and_angle()
    k = np.array(pole.to_xyz())
    K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + math.sin(angle) * K + (1.0 - math.cos(angle)) * (K @ K)


def ramp(x, ok, bad):
    """Score 1 for x <= ok, 0 for x >= bad, linear in between (vectorised)."""
    x = np.asarray(x, dtype=float)
    if bad <= ok:
        return (x <= ok).astype(float)
    return np.clip((bad - x) / (bad - ok), 0.0, 1.0)


def cell_id(lon, lat, size_deg):
    """Index of the equal-area cell (size_deg wide at the equator) of each point."""
    lon = np.asarray(lon, dtype=float)
    lat = np.asarray(lat, dtype=float)
    nlat = max(1, int(round(180.0 / size_deg)))
    nlon = max(1, int(round(360.0 / size_deg)))
    ilat = np.clip(((np.sin(np.radians(lat)) + 1.0) / 2.0 * nlat).astype(int), 0, nlat - 1)
    ilon = np.clip(((lon + 180.0) % 360.0 / 360.0 * nlon).astype(int), 0, nlon - 1)
    return ilat * nlon + ilon


# Coarse present-day regions (first match wins). They only label data-based
# issues in the report and carry no weight in any score.
_REGIONS = [
    ("Antarctica", -180, 180, -90, -60),
    ("Greenland", -73, -17, 59, 84),
    ("Iceland-North Atlantic", -30, -5, 59, 72),
    ("Central America-Caribbean", -120, -58, 5, 24),
    ("North America (Cordillera)", -170, -105, 24, 85),
    ("North America (interior and east)", -105, -50, 24, 85),
    ("South America (Andean margin)", -82, -62, -57, 13),
    ("South America (east)", -62, -34, -57, 13),
    ("Arabia-Iran-Anatolia", 26, 63, 12, 42),
    ("Europe", -12, 30, 35, 72),
    ("East European Craton-Urals", 30, 62, 42, 72),
    ("Madagascar-Seychelles", 42, 58, -27, -3),
    ("Africa", -20, 52, -36, 37),
    ("India-Sri Lanka", 66, 92, 5, 26),
    ("Tibet-Himalaya", 66, 105, 26, 40),
    ("Central Asian Orogenic Belt", 62, 125, 40, 52),
    ("Siberia-NE Asia", 60, 180, 52, 82),
    ("East Asia", 100, 150, 20, 52),
    ("SE Asia", 90, 150, -12, 20),
    ("Australia", 110, 156, -45, -10),
    ("Zealandia-SW Pacific", 156, 180, -55, 0),
    ("Zealandia-SW Pacific", -180, -170, -55, 0),
]


def region_name(lon, lat):
    """Coarse present-day region label for each (lon, lat)."""
    lon = (np.atleast_1d(np.asarray(lon, dtype=float)) + 180.0) % 360.0 - 180.0
    lat = np.atleast_1d(np.asarray(lat, dtype=float))
    out = np.full(lon.shape, "Oceanic or other", dtype=object)
    done = np.zeros(lon.shape, dtype=bool)
    for name, x0, x1, y0, y1 in _REGIONS:
        m = (~done) & (lon >= x0) & (lon <= x1) & (lat >= y0) & (lat <= y1)
        out[m] = name
        done |= m
    return out
