"""Tuned classical point-mass solution (thesis setting: spacing 0.05 deg, depth 5 km, air weight 10, mu 0.3, ridge 0.3)
with all gravity data, predicted at the GSVS17 stations. Same construction as classic_withheld.py.

    python scripts/local_pinn/classic_full.py                 # main data set, data/processed/e6c4
    PROC=r200 python scripts/local_pinn/classic_full.py       # data set of scripts/rtm_variants.py

Prints the standard deviation at GSVS17 and writes outputs/classic_full/corr_<PROC>.npy (network-free baseline not included).
"""
import sys, json, time, os
from pathlib import Path
import numpy as np, pandas as pd
import torch
torch.set_num_threads(4)
from scipy.interpolate import RegularGridInterpolator
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'src'))
from pinngeoid import coords
from pinngeoid import conventions as C
from pinngeoid.splits import cell_average
from pinngeoid.io.gsvs import read_gsvs17
from common import RefbField
PROC = os.environ.get('PROC', 'e6c4')
P = str(ROOT/'data/processed'/PROC)+'/'
OUT = ROOT/'outputs/classic_full'; OUT.mkdir(parents=True, exist_ok=True)
o = pd.read_parquet(P+'observations.parquet'); o = o[~o.outlier].reset_index(drop=True)
dem = np.load(P+'dem_ceiling.npz')
ground = RegularGridInterpolator((dem['lat'], dem['lon']), dem['z'], bounds_error=False, fill_value=None)
def ecef(la, lo, h): return np.column_stack(coords.geodetic_to_ecef(np.asarray(la, float), np.asarray(lo, float), np.asarray(h, float)))
la = np.arange(34.7, 40.3+1e-9, 0.05); lo = np.arange(249.7, 258.3+1e-9, 0.05)
la, lo = (v.ravel() for v in np.meshgrid(la, lo, indexing='ij'))
depth = 5000.0; S = ecef(la, lo, ground(np.column_stack([la, lo])) - depth); sc = depth**2; m = len(S); S2 = (S*S).sum(1)
def amat(d):
    x = ecef(d.lat, d.lon, d.h_ell); terr = (d.kind == 'terrestrial').to_numpy()
    A = np.empty((len(x), m))
    for i in range(0, len(x), 500):
        xi = x[i:i+500]; r = np.linalg.norm(xi, axis=1); u = xi/r[:, None]
        d2 = (xi*xi).sum(1)[:, None] + S2[None, :] - 2*xi@S.T; inv = 1/np.sqrt(d2)
        A[i:i+500] = ((r[:, None] - u@S.T)*inv**3 - (terr[i:i+500]*2/r)[:, None]*inv)*sc
    return A
rng = np.random.default_rng(0)
pla, plo = rng.uniform(35, 40, 6000), rng.uniform(250, 258, 6000)
ph = rng.uniform(ground(np.column_stack([pla, plo])), 8000.0)
def potential_gram():
    x = ecef(pla, plo, ph); PtP = np.zeros((m, m))
    for i in range(0, 6000, 500):
        d2 = (x[i:i+500]**2).sum(1)[:, None] + S2[None, :] - 2*x[i:i+500]@S.T
        Q = sc/np.sqrt(d2); Qt = torch.from_numpy(Q); torch.from_numpy(PtP).addmm_(Qt.T, Qt)
    return PtP
PtP = potential_gram(); print('sources', m, 'gram done', flush=True)
tr = cell_average(o, 0.05).reset_index(drop=True)
gg = tr.grp.to_numpy(); G = int(gg.max())+1; terr = (tr.kind == 'terrestrial').to_numpy()
n = m+1+G; N = np.zeros((n, n)); b = np.zeros(n); y = tr.res.to_numpy(); w = np.where(terr, 1.0, 10.0)
for i in range(0, len(tr), 4000):
    d = tr.iloc[i:i+4000]; g = gg[i:i+4000]; tt = terr[i:i+4000]
    B = np.zeros((len(d), 1+G)); B[:, 0] = tt & (g == -1)
    for q in range(G): B[:, 1+q] = g == q
    A = np.hstack([amat(d), B]); del B
    A *= np.sqrt(w[i:i+4000])[:, None]
    At = torch.from_numpy(A); torch.from_numpy(N).addmm_(At.T, At); del At; b += A.T@(y[i:i+4000]*np.sqrt(w[i:i+4000])); del A
md = np.trace(N[:m, :m])/m
N[:m, :m] += PtP*(0.3*md/(np.trace(PtP)/m)); del PtP
N[np.arange(m), np.arange(m)] += 0.3*md; N[np.diag_indices_from(N)] += 1e-9*md
L, info = torch.linalg.cholesky_ex(torch.from_numpy(N)); assert int(info) == 0; del N
c = torch.cholesky_solve(torch.from_numpy(b)[:, None], L)[:, 0].numpy().copy(); del L

g17 = read_gsvs17(ROOT/'data/raw/GSVS17_FieldData.xlsx')
lat, lon, h, obs = (g17[k].to_numpy(float) for k in ('lat', 'lon', 'h_ell', 'zeta_obs'))
x = ecef(lat, lon, h); d2 = (x*x).sum(1)[:, None] + S2[None, :] - 2*x@S.T
corr = (sc/np.sqrt(d2)) @ c[:m] / C.normal_gravity_at_height(lat, h)
np.save(OUT/f'corr_{PROC}.npy', corr)
rtm = pd.read_parquet(P+'gsvs17_rtm_zeta.parquet')
base = RefbField.load(P+'refb_levels.npz').zeta(lat, lon, h) + rtm.zeta_rtm.to_numpy()
print(f'{PROC}: classical {100*np.std(base+corr-obs, ddof=1):.3f} cm, no network {100*np.std(base-obs, ddof=1):.3f} cm')
