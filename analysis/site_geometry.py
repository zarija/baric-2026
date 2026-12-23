"""Distances, bearings and maps relative to the same assumed Barič site.

Station calculations take latitude, longitude. The map accepts longitude,
latitude pairs in the order used by the geographic input files.
"""

from math import asin, atan2, cos, degrees, radians, sin, sqrt

import numpy as np

REFERENCE = (44.657, 20.262)
RADIUS_KM = 6371


def geometry(lat, lon):
    """Return great-circle distance in km and outbound bearing clockwise from north."""
    lat0, lon0 = REFERENCE
    p, q, dl = map(radians, (lat0, float(lat), float(lon) - lon0))
    h = sin((p - q) / 2) ** 2 + cos(p) * cos(q) * sin(dl / 2) ** 2
    az = atan2(sin(dl) * cos(q), cos(p) * sin(q) - sin(p) * cos(q) * cos(dl))
    return 2 * RADIUS_KM * asin(sqrt(h)), degrees(az) % 360


def distance(lat, lon):
    return geometry(lat, lon)[0]


def project(lon, lat):
    """Azimuthal equidistant projection centered on the reference site, as in Fig. 3a."""
    lat0, lon0 = REFERENCE
    p, q, dl = np.deg2rad(lat0), np.deg2rad(lat), np.deg2rad(lon - lon0)
    x = np.cos(q) * np.sin(dl)
    y = np.cos(p) * np.sin(q) - np.sin(p) * np.cos(q) * np.cos(dl)
    angle = np.arctan2(np.hypot(x, y), np.sin(p) * np.sin(q) + np.cos(p) * np.cos(q) * np.cos(dl))
    return RADIUS_KM * np.array([x, y]) / np.sinc(angle / np.pi)
