"""Geoid grid of the main result on the 1' nodes of results/geoid/N_grid.npz: N = N_base + mean network correction
of the local PINN seeds 0-4 + N0, referred to the IHRS level W0 = 62636853.4 m2/s2.

    python scripts/local_pinn/make_local_grid.py          # needs outputs/local_pinn/final3/pinn_s0..s4.pt

Needs the raw data (DEM and one ISG grid as node template). Never reads GSVS17 observations.
"""
import os
os.environ.setdefault('PROC', 'e6c4')
import numpy as np, torch
from scipy.interpolate import RegularGridInterpolator
from fb import *
from pinngeoid import geoid as G
from pinngeoid.rtm import read_dem_grd

z = np.load(ROOT / 'results/geoid/N_grid.npz')
LA, LO = np.meshgrid(z['lat'], z['lon'] % 360, indexing='ij'); la, lo = LA.ravel(), LO.ravel()
dem, lat0, lon0, d = read_dem_grd(ROOT / 'data/raw/Colorado_dem.grd')
H = RegularGridInterpolator((lat0 + d * np.arange(dem.shape[0]), lon0 + d * np.arange(dem.shape[1])), dem.astype(float),
                            bounds_error=False, fill_value=None)(np.c_[la, lo])
h = H - 19.0                                    # ellipsoidal height of the terrain surface (N is about -19 m here)
p = torch.tensor(enu(la, lo, h)[0], dtype=torch.float32)
corr = []
for seed in range(5):
    ck = torch.load(ROOT / f'outputs/local_pinn/final3/pinn_s{seed}.pt')
    cfg = ck['cfg']
    m = FB(H=cfg['H'], omega=cfg['omega'], seed=seed); m.p = ck['p']
    for q in m.p: q.requires_grad_(False)
    corr.append(m.T_np(p) / C.normal_gravity_at_height(la, h))
N = z['N_base'].astype(float) + np.mean(corr, axis=0).reshape(LA.shape) + G.IHRS_OFFSET_M
G.write_geoid_isg(ROOT / 'results/geoid/LocalPINN_N_1arcmin.isg',
                  ROOT / 'data/raw/Colorado_2019_ColFFTDB-CGS2019_gravG_20220518.isg', N, 'LocalPINN_N_s0-4', '30/12/2026',
                  note='Geoid heights refer to the IHRS value W0 = 62636853.4 m2/s2. Mean of 5 seeds of the local PINN.')
print(f'N grid {N.min():.2f} .. {N.max():.2f} m')
