"""Frozen setting, ALL gravity data. Writes predicted corrections at GSVS17 POSITIONS; never reads GSVS17 observations.
python final.py <pinn|ddn> <seed>"""
import sys, json, numpy as np, torch
from fb import *
from classic import predict_g as _unused
FROZEN = dict(opt_name='soap', lr=0.02, H=30000.0, omega=1.5, w_L=1.0, w_d=10.0, w_T=3.0, steps=2000)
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
np.savez(f'final2/{mode}_s{seed}.npz', corr=corr, grid=grid, off=off.numpy())
torch.save(dict(p=m.p, cfg=cfg), f'final2/{mode}_s{seed}.pt')
json.dump(dict(cfg=cfg, hist=hist), open(f'final2/{mode}_s{seed}.json', 'w'))
print(mode, seed, hist[-1], flush=True)
