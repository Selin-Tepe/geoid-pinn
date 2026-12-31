"""Geoid height N from the height anomaly zeta, and the ISG writer for geoid grids.

The network learns the disturbing potential T; Bruns' formula gives zeta, and the product of the project is

    N = zeta + (N - zeta),    N - zeta = (dg_B / gamma) * H          (dg_B: simple Bouguer anomaly, rho = 2670 kg/m^3)

At a GSVS17 station dg_B comes from the gravity measured at the station; on a grid it comes from the terrestrial gravity data
and H from the terrain model at the node. GSVS17 is never needed to build the grid.

Level: the values include the zero-degree term from the difference in GM but not -(W0 - U0) / gamma, so they refer to
W0 = U0 of GRS80. Adding IHRS_OFFSET_M refers them to the IHRS value W0 = 62 636 853.4 m^2/s^2.
"""
import numpy as np
from scipy.interpolate import LinearNDInterpolator, NearestNDInterpolator, RegularGridInterpolator

from . import conventions as C
from .io.gsvs import BOUGUER_MGAL_PER_M

IHRS_OFFSET_M = 0.760


def bouguer_anomaly(lat, H, g_mgal):
    """Simple Bouguer anomaly [mGal] from observed gravity [mGal] at orthometric height H [m]."""
    return np.asarray(g_mgal, float) - C.normal_gravity_at_height(lat, H) / C.MGAL - BOUGUER_MGAL_PER_M * np.asarray(H, float)


def bouguer_grid(lat_pts, lon_pts, dg_b, grid_lat, grid_lon, cell_arcmin: float = 2.0):
    """Grid scattered Bouguer anomalies: median per cell, linear interpolation, nearest value outside the data.

    lon must use the same convention for the points and the grid.
    """
    lat_pts, lon_pts, dg_b = (np.asarray(v, float) for v in (lat_pts, lon_pts, dg_b))
    cell = cell_arcmin / 60.0
    key = np.stack([np.floor(lat_pts / cell), np.floor(lon_pts / cell)], axis=1)
    _, inv = np.unique(key, axis=0, return_inverse=True)
    order = np.argsort(inv.ravel(), kind="stable")
    groups = np.split(order, np.flatnonzero(np.diff(inv.ravel()[order])) + 1)
    la, lo, d = (np.array([np.median(v[i]) for i in groups]) for v in (lat_pts, lon_pts, dg_b))
    k = np.cos(np.radians(np.mean(grid_lat)))                 # local scale of longitude
    pts = np.c_[la, lo * k]
    LA, LO = np.meshgrid(grid_lat, grid_lon, indexing="ij")
    out = LinearNDInterpolator(pts, d)(LA, LO * k)
    return np.where(np.isfinite(out), out, NearestNDInterpolator(pts, d)(LA, LO * k))


def separation(lat, H, dg_b):
    """N - zeta [m] from a Bouguer anomaly [mGal] at latitude `lat` and height H [m]."""
    return np.asarray(dg_b, float) / (C.normal_gravity_at_height(lat, H) / C.MGAL) * np.asarray(H, float)


def interp(grid_lat, grid_lon, values, lat, lon):
    """Bilinear interpolation of a south-to-north grid at points (linear extrapolation just outside)."""
    f = RegularGridInterpolator((grid_lat, grid_lon), values, bounds_error=False, fill_value=None)
    return f(np.c_[lat, lon])


def write_geoid_isg(path, template, values, name: str, created: str, note: str = "", header: dict | None = None):
    """Write `values` (south-to-north rows) as an ISG geoid grid with the node layout of the ISG file `template`.

    `note` is written as free text before the header.
    """
    text = open(template, encoding="latin-1").read()
    head = text[text.index("begin_of_head"):text.index("end_of_head")]
    fields = {"model name": name, "model year": created[-4:], "creation date": created, "ref frame": "IGS08",
              "height datum": "W0=62636853.4 m2/s2", **(header or {})}
    lines = []
    for line in head.splitlines():
        key = line.replace("=", ":").split(":")[0].strip()
        if key in fields:
            line = f"{line[:15]}{line[15:17]}{fields[key]}"
        lines.append(line)
    rows = "\n".join(" ".join(f"{v:10.4f}" for v in row) for row in np.asarray(values)[::-1])
    with open(path, "w", encoding="latin-1") as f:
        f.write((note.rstrip() + "\n\n" if note else "") + "\n".join(lines) + "\nend_of_head ==================================================\n" + rows + "\n")
