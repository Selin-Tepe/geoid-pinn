"""Tuned classical point-mass solution (thesis setting: spacing 0.05 deg, depth 5 km, air weight 10, mu 0.3, ridge 0.3)
on the six withheld splits. Same construction as scripts/klasik_ayarli/pm.py and tune_e.py.
python classic_withheld.py  (from the repository root; needs data/processed/e6c4) GSVS17 is never read."""
import sys, json, time, os
from pathlib import Path
import numpy as np, pandas as pd
import torch
torch.set_num_threads(2)
from scipy.interpolate import RegularGridInterpolator
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'src'))
from pinngeoid import coords
from pinngeoid.splits import cell_average, spatial_block_split
P = str(ROOT/'data/processed'/os.environ.get('PROC', 'e6c4'))+'/'
OUT = ROOT/'outputs/withheld/res_classic.jsonl'; OUT.parent.mkdir(parents=True, exist_ok=True)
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
for block, seed in [(b, s) for b in (0.1, 0.25) for s in (2, 3, 4)]:
    t0 = time.time()
    tr, va = spatial_block_split(o, block, 0.2, seed)
    tr, va = cell_average(tr, 0.05).reset_index(drop=True), cell_average(va, 0.05).reset_index(drop=True)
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
    N[:m, :m] += PtP*(0.3*md/(np.trace(PtP)/m))
    N[np.arange(m), np.arange(m)] += 0.3*md; N[np.diag_indices_from(N)] += 1e-9*md
    L, info = torch.linalg.cholesky_ex(torch.from_numpy(N)); assert int(info) == 0; del N
    c = torch.cholesky_solve(torch.from_numpy(b)[:, None], L)[:, 0].numpy().copy(); del L
    coef, off = c[:m]*sc, c[m:]
    gv = va.grp.to_numpy(); tv = (va.kind == 'terrestrial').to_numpy()
    offv = np.where(gv >= 0, off[np.clip(gv+1, 0, len(off)-1)], off[0])
    pred = np.concatenate([amat(va.iloc[i:i+2000])@(coef/sc) for i in range(0, len(va), 2000)]) + np.where(tv, offv, 0.0)
    r = (va.res.to_numpy()-pred)/1e-5; z = va.res.to_numpy()/1e-5
    rms = lambda v: float(np.sqrt(np.mean(v**2)))
    row = dict(tag='classic', block=block, split_seed=seed, va_t=rms(r[tv]), va_a=rms(r[~tv]), none_t=rms(z[tv]), none_a=rms(z[~tv]), sec=time.time()-t0)
    row['score'] = 0.5*(row['va_t']/row['none_t'] + row['va_a']/row['none_a'])
    open(OUT, 'a').write(json.dumps(row)+'\n')
    print(row, flush=True)
