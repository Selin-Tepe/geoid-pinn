"""Frozen setting, ALL gravity data. Saves corrections at GSVS17 POSITIONS and the weights; never reads GSVS17 observations.
python final.py NAME <pinn|ddn> <seed> '<json of frozen w_L,w_T>' ; env OBS."""
import sys, json, os
from fb import *
BASE = dict(opt_name='soap', lr=0.02, H=30000.0, omega=1.5, w_d=10.0, steps=2000)
name, mode, seed = sys.argv[1], sys.argv[2], int(sys.argv[3])
cfg = dict(BASE, **json.loads(sys.argv[4]), seed=seed)
if mode == 'ddn': cfg['w_L'] = 0.0
tr, _ = real_split(0)
dt = tensors(tr.sample(6000, random_state=0))
def curve(m, off):
    t, a = resid(m, dt, off); return dict(tr_t=float(np.sqrt(np.mean(t**2))), tr_a=float(np.sqrt(np.mean(a**2))))
m, off, hist = train(tr, scale=float(tr.res.std()), curve=curve, **cfg)
lat, lon, h = stations()
corr = m.T_np(torch.tensor(enu(lat, lon, h)[0], dtype=torch.float32))/C.normal_gravity_at_height(lat, h)
np.savez(f'final/{name}_{mode}_s{seed}.npz', corr=corr, off=off.numpy())
torch.save(dict(p=m.p, cfg=cfg), f'final/{name}_{mode}_s{seed}.pt')
json.dump(dict(cfg=cfg, hist=hist), open(f'final/{name}_{mode}_s{seed}.json', 'w'))
print(name, mode, seed, hist[-1], flush=True)
