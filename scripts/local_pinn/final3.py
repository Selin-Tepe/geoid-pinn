"""Main result of the thesis: local PINN and its DDN, frozen setting, ALL gravity data, degree 2190.
Writes the predicted corrections at the GSVS17 POSITIONS; never reads GSVS17 observations.

    python scripts/local_pinn/final3.py <pinn|ddn> <seed>      # -> outputs/local_pinn/final3/
    PROC=r200 python scripts/local_pinn/final3.py pinn 0        # data set of scripts/rtm_variants.py -> final3_r200/
"""
import os
os.environ.setdefault('PROC', 'e6c4')
import sys, json, numpy as np, torch
from pathlib import Path
from fb import *
FROZEN = json.load(open(Path(__file__).resolve().parent / 'frozen2190.json'))
PROC = os.environ['PROC']
OUT = ROOT / ('outputs/local_pinn/final3' if PROC == 'e6c4' else f'outputs/local_pinn/final3_{PROC}'); OUT.mkdir(parents=True, exist_ok=True)
mode, seed = sys.argv[1], int(sys.argv[2])
cfg = dict(FROZEN, seed=seed)
if mode == 'ddn': cfg['w_L'] = 0.0
tr, _ = real_split(0)
dt = tensors(tr.sample(6000, random_state=0))
def curve(m, off):
    t, a = resid(m, dt, off)
    return dict(tr_t=float(np.sqrt(np.mean(t**2))), tr_a=float(np.sqrt(np.mean(a**2))))
m, off, hist = train(tr, scale=float(tr.res.std()), curve=curve, **cfg)
lat, lon, h = stations()
corr = m.T_np(torch.tensor(enu(lat, lon, h)[0], dtype=torch.float32))/C.normal_gravity_at_height(lat, h)
g_lat = np.arange(36.0, 39.001, 1/40); g_lon = np.arange(251.5, 256.501, 1/40)
LA, LO = np.meshgrid(g_lat, g_lon, indexing='ij'); HH = np.full(LA.size, H0)
grid = (m.T_np(torch.tensor(enu(LA.ravel(), LO.ravel(), HH)[0], dtype=torch.float32))/9.8).reshape(LA.shape)
np.savez(OUT / f'{mode}_s{seed}.npz', corr=corr, grid=grid, off=off.numpy())
torch.save(dict(p=m.p, cfg=cfg), OUT / f'{mode}_s{seed}.pt')
json.dump(dict(cfg=cfg, hist=hist), open(OUT / f'{mode}_s{seed}.json', 'w'))
print(mode, seed, hist[-1], flush=True)
