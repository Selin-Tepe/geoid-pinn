"""Further grids of the product on the 1' nodes of results/geoid/N_grid.npz.

    python scripts/local_pinn/make_product_grids.py     # needs outputs/local_pinn/final3/pinn_s0..s4.pt

Writes
  results/geoid/LocalPINN_zeta_1arcmin.isg   height anomaly at the terrain surface, referred to W0 = 62636853.4 m2/s2
  results/geoid/LocalPINN_grids_1arcmin.csv.gz
      lat, lon, H_m (terrain), zeta_m (as above), dg_bouguer_mgal, N_m,
      seed_std_cm (scatter of the five seeds), rms_diff_cgs_ngs_cm (difference from the CGS and NGS grids, means removed)
The geoid height of a point of height H follows as N = zeta + (dg_bouguer / gamma) * H.
The two last columns show where the model is less certain; they are not a calibrated uncertainty. Never reads GSVS17.
"""
import os
os.environ.setdefault('PROC', 'e6c4')
import numpy as np, pandas as pd, torch
from scipy.interpolate import RegularGridInterpolator
from fb import *
from pinngeoid import geoid as G
from pinngeoid.isg import read_isg
from pinngeoid.io.gravity import read_terrestrial
from pinngeoid.rtm import read_dem_grd

z = np.load(ROOT / 'results/geoid/N_grid.npz')
glat, glon = z['lat'], z['lon'] % 360
LA, LO = np.meshgrid(glat, glon, indexing='ij'); la, lo = LA.ravel(), LO.ravel()
dem, lat0, lon0, d = read_dem_grd(ROOT / 'data/raw/Colorado_dem.grd')
H = RegularGridInterpolator((lat0 + d * np.arange(dem.shape[0]), lon0 + d * np.arange(dem.shape[1])), dem.astype(float),
                            bounds_error=False, fill_value=None)(np.c_[la, lo])
h = H - 19.0
p = torch.tensor(enu(la, lo, h)[0], dtype=torch.float32)
corr = []
for seed in range(5):
    ck = torch.load(ROOT / f'outputs/local_pinn/final3/pinn_s{seed}.pt')
    m = FB(H=ck['cfg']['H'], omega=ck['cfg']['omega'], seed=seed); m.p = ck['p']
    for q in m.p: q.requires_grad_(False)
    corr.append(m.T_np(p) / C.normal_gravity_at_height(la, h))
corr = np.stack(corr).reshape(5, *LA.shape)
N = z['N_base'].astype(float) + corr.mean(0) + G.IHRS_OFFSET_M
t = read_terrestrial(ROOT / 'data/raw/Colorado_gravity_data.dat')
Dg = G.bouguer_grid(t.lat.to_numpy(float), np.mod(t.lon.to_numpy(float), 360),
                    G.bouguer_anomaly(t.lat, t.h_ortho, t.g_mgal), glat, glon)
sep = G.separation(la, H, Dg.ravel()).reshape(LA.shape)
print('separation term against N_grid.npz: max difference %.1e m' % np.abs(sep - z['sep']).max())
zeta = N - sep
diffs = []
pub = [read_isg(ROOT / f'data/raw/{f}').sample(la, lo).reshape(LA.shape) for f in
       ('Colorado_2019_ColFFTDB-CGS2019_gravG_20220518.isg', 'Colorado_2019_ColSHAWG-NGS2019_gravG_20220321.isg')]
pub += [read_isg(ROOT / f'data/raw/{f}').sample(la, lo).reshape(LA.shape) for f in
        ('Colorado_2021_ColLSMHA2021_gravG_20210420.isg', 'Colorado_2020_ColLSMSA2020_gravG_20210420.isg')]
common = np.all([np.isfinite(v) for v in pub], axis=0)
for v in pub[:2]:
    q = np.where(common, 100 * (N - v), np.nan); diffs.append(q - np.nanmean(q))
rms = np.sqrt(np.mean(np.stack(diffs) ** 2, axis=0))
G.write_geoid_isg(ROOT / 'results/geoid/LocalPINN_zeta_1arcmin.isg',
                  ROOT / 'data/raw/Colorado_2019_ColFFTDB-CGS2019_gravG_20220518.isg', zeta, 'LocalPINN_zeta_s0-4',
                  '31/12/2026', header={'data type': 'quasi-geoid'}, note='HEIGHT ANOMALY at the terrain surface, referred to W0 = 62636853.4 m2/s2. '
                  'N = zeta + (dg_bouguer / gamma) * H, dg_bouguer in LocalPINN_grids_1arcmin.csv.gz.')
pd.DataFrame(dict(lat=la.round(6), lon=lo.round(6), H_m=H.round(2), zeta_m=zeta.ravel().round(4),
                  dg_bouguer_mgal=Dg.ravel().round(3), N_m=N.ravel().round(4),
                  seed_std_cm=(100 * corr.std(0, ddof=1)).ravel().round(3), rms_diff_cgs_ngs_cm=rms.ravel().round(3))
             ).to_csv(ROOT / 'results/geoid/LocalPINN_grids_1arcmin.csv.gz', index=False)
own = read_isg(ROOT / 'results/geoid/LocalPINN_N_1arcmin.isg').sample(la, lo).reshape(LA.shape)
print('N %.2f .. %.2f m; against the stored N grid: max difference %.1e m (%d nodes compared)' % (
      N.min(), N.max(), np.nanmax(np.abs(N - own)), np.isfinite(own).sum()))
print('seed std median %.2f cm; rms difference median %.2f cm' % (np.median(100 * corr.std(0, ddof=1)), np.nanmedian(rms)))
