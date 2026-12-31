"""Local PINN and DDN with all airborne data and 500 terrestrial points (protocol: outputs/sparse_local/PROTOCOL.md).

    python scripts/local_pinn/sparse_local.py <pinn|ddn> <seed>      # -> outputs/sparse_local/<mode>_s<seed>.npz
"""
import os
os.environ.setdefault('PROC', 'e6c4')
import sys, json, numpy as np, torch
from pathlib import Path
from fb import *
from pinngeoid.splits import subsample_terrestrial
FROZEN = json.load(open(Path(__file__).resolve().parent / 'frozen2190.json'))
OUT = ROOT / 'outputs/sparse_local'; OUT.mkdir(parents=True, exist_ok=True)
mode, seed = sys.argv[1], int(sys.argv[2])
cfg = dict(FROZEN, seed=seed)
if mode == 'ddn': cfg['w_L'] = 0.0
tr, _ = real_split(0)
tr = subsample_terrestrial(tr, 500, seed)
m, off, hist = train(tr, scale=float(tr.res.std()), **cfg)
lat, lon, h = stations()
corr = m.T_np(torch.tensor(enu(lat, lon, h)[0], dtype=torch.float32))/C.normal_gravity_at_height(lat, h)
np.savez(OUT / f'{mode}_s{seed}.npz', corr=corr, off=off.numpy())
print(mode, seed, int((tr.kind == 'terrestrial').sum()), int((tr.kind != 'terrestrial').sum()), hist[-1] if hist else '', flush=True)
