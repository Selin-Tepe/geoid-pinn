"""Frozen setting, ALL gravity, consistent RTM. Saves corrections at GSVS17/marks POSITIONS; reads no GSVS17 observations.
python final_c.py '<json>'  keys: name, seed, train kwargs"""
import sys, json, numpy as np, pandas as pd, torch
from fb3 import *
cfg = json.loads(sys.argv[1]); name = cfg.pop('name'); seed = cfg['seed']
tr, _ = real_split(0)
dt = tensors(tr.sample(6000, random_state=0))
def curve(m, off):
    t, a = resid(m, dt, off)
    return dict(tr_t=float(np.sqrt(np.mean(t**2))), tr_a=float(np.sqrt(np.mean(a**2))))
m, off, hist = train(tr, scale=float(tr.res.std()), curve=curve, **cfg)
def at(lat, lon, h):
    return m.T_np(torch.tensor(enu(lat, lon, h)[0], dtype=torch.float32))/C.normal_gravity_at_height(lat, h)
lat, lon, h = stations()
M = pd.read_csv('/mnt/project-files/katki_29aralik/pinn_yerel_ag/d2190/marks640.csv')
np.savez(f'final/{name}_s{seed}.npz', corr=at(lat, lon, h), marks=at(M.lat.to_numpy(), M.lon.to_numpy(), M.h.to_numpy()), off=off.numpy())
torch.save(dict(p=m.p, cfg=cfg), f'final/{name}_s{seed}.pt')
print(name, seed, hist[-1], flush=True)
