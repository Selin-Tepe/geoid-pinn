"""Shared setup of the Auvergne (second region) experiment. Protocol: ../protokol.md.

Uses the unchanged library of the geoid-pinn repository (PINNGEOID_REPO). Two adaptations live here:
  * longitudes are rotated by +251 deg (-1..7 E -> 250..258 E). Gravity field and Laplace equation are invariant under a
    rotation about the z axis, and the library assumes 0..360 longitudes. The global model is synthesised at TRUE longitude.
  * the Legendre recursion is scaled, because sin(colat)**2190 underflows north of ~40 deg latitude.
"""
import os
import sys
from pathlib import Path

import numpy as np

REPO = Path(os.environ.get("PINNGEOID_REPO", "/home/user/geoid-pinn"))
WORK = Path(os.environ.get("AUV_WORK", "/home/user/auv"))
sys.path.insert(0, str(REPO / "src"))

from pinngeoid import coords, ggm                                      # noqa: E402

LON_SHIFT = 251.0
N_GEOID = 50.0                                   # approximate geoid height in Auvergne [m] (Colorado: -18)
RAW, PROC, OUT = WORK / "raw", WORK / "processed", WORK / "out"
SETUPS = {1080: dict(window=10.0), 2190: dict(window=7.5)}             # frozen Colorado values, density 2400
RHO = 2400.0
RC = dict(name="auvergne", lat=[43.0, 49.0], lon=[250.0, 258.0],
          levels=dict(h_min=0.0, h_max=8250.0, step=250.0, lat_margin=0.2, lon_margin=0.2, grid_step_arcmin=1.0),
          collocation=dict(h_hi=8000.0, dem_block_arcmin=1.0), split=dict(block_deg=1.5, val_frac=0.2, seed=0))
TARGET = dict(lat=(45.0, 47.0), lon=(1.5 + LON_SHIFT, 4.5 + LON_SHIFT))

_SCALE = 1e-280


def _legendre_rows_scaled(colat, nmax):
    """As ggm._legendre_rows, but yields Pbar_nm / sin(colat)**m * 1e-280."""
    t = np.cos(colat)
    npts = len(colat)
    pmm = np.zeros((npts, nmax + 1))
    pmm[:, 0] = _SCALE
    if nmax >= 1:
        pmm[:, 1] = np.sqrt(3.0) * _SCALE
    for m in range(2, nmax + 1):
        pmm[:, m] = np.sqrt((2.0 * m + 1.0) / (2.0 * m)) * pmm[:, m - 1]
    p1 = np.zeros((npts, nmax + 1)); p2 = np.zeros((npts, nmax + 1))
    m_all = np.arange(nmax + 1, dtype=float)
    for n in range(nmax + 1):
        cur = np.zeros((npts, nmax + 1))
        if n == 0:
            cur[:, 0] = _SCALE
        elif n == 1:
            cur[:, 0] = np.sqrt(3.0) * t * _SCALE
            cur[:, 1] = pmm[:, 1]
        else:
            m = m_all[:n]
            a = np.sqrt((4.0 * n * n - 1.0) / (n * n - m * m))
            b = np.sqrt((2.0 * n + 1.0) * (n + m - 1.0) * (n - m - 1.0) / ((2.0 * n - 3.0) * (n * n - m * m)))
            cur[:, :n] = a * t[:, None] * p1[:, :n] - b * p2[:, :n]
            cur[:, n] = pmm[:, n]
        yield n, cur[:, :n + 1]
        p2, p1 = p1, cur


def harmonic_sums_scaled(colat_rad, r, dc, ds, a, nmax=None):
    nmax = dc.shape[0] - 1 if nmax is None else nmax
    colat_rad = np.asarray(colat_rad, float); r = np.asarray(r, float)
    npts = len(colat_rad)
    ta = np.zeros((npts, nmax + 1)); tb = np.zeros_like(ta); da = np.zeros_like(ta); db = np.zeros_like(ta)
    ratio = a / r
    k = np.ones(npts)
    for n, p in _legendre_rows_scaled(colat_rad, nmax):
        if n > 0:
            k = k * ratio
        c = dc[n, :n + 1]; s = ds[n, :n + 1]
        w = k[:, None] * p
        ta[:, :n + 1] += w * c; tb[:, :n + 1] += w * s
        da[:, :n + 1] += (n + 1.0) * w * c; db[:, :n + 1] += (n + 1.0) * w * s
    fac = np.exp(np.arange(nmax + 1) * np.log(np.sin(colat_rad))[:, None] - np.log(_SCALE))
    return ta * fac, tb * fac, da * fac, db * fac


def use_scaled_legendre():
    ggm.harmonic_sums = harmonic_sums_scaled


def surface_fn(proc):
    """rbf_solve.surface_fn with the Auvergne geoid height."""
    sys.path.insert(0, str(REPO / "scripts"))
    import rbf_solve as S
    S.N_GEOID = N_GEOID
    return S.surface_fn(proc)


def proc_dir(nmax):
    return PROC / f"e{nmax}"


def read_points():
    """GPS/levelling POSITIONS (id, lat, rotated lon, h_ell, H). zeta_obs = h - H is formed only in puanla.py."""
    import pandas as pd
    d = pd.read_csv(RAW / "GPS_LEV.PTS", sep=r"\s+", header=None, names=["id", "lat", "lon", "H", "h_ell"])
    d["lon"] = d["lon"] + LON_SHIFT
    return d
