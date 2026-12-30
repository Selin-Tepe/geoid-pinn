"""Thesis PINN/DDN (FINAL_A1080 settings, repo code, unchanged) on the same splits and synthetic world.
python thesis.py <syn|real> <block> <w_L> <seed>"""
import sys, json, numpy as np, torch
torch.set_num_threads(1)
from common import *
from pinngeoid.train import train
from pinngeoid.pipeline import load_region, load_train_region
world, block, wl, seed = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
cfg = json.load(open('/mnt/project-files/katki_29aralik/deney12/outputs/katki_a1080/runs/' +
     __import__('os').listdir('/mnt/project-files/katki_29aralik/deney12/outputs/katki_a1080/runs')[0] + '/config.json'))['cfg']
cfg = dict(cfg, w_L=wl, seed=seed, fourier_sigma=4.0)
tr, va = real_split(block)
if world == 'syn': tr, va = synthetic(tr, va)
region = load_train_region(load_region('colorado'), ROOT/'data/processed/e1080')
res, m = train(tr, va if va is not None else tr, region, cfg)
from pinngeoid.predictors import NetPredictor
centre = np.asarray(region['centre'])
def T_at(la, lo, hh):
    x = np.column_stack(coords.geodetic_to_ecef(la, lo, hh)) - centre
    with torch.no_grad(): return m(torch.tensor(x, dtype=torch.float32)).reshape(-1).numpy()
from pinngeoid.train import _prep, _data_residuals
def mis(d):
    p = _prep(d, centre, torch.float32, 'cpu')
    off = torch.tensor(res.bias_vec, dtype=torch.float32)
    r = []
    for i in range(0, len(d), 10000):
        idx = torch.arange(i, min(i+10000, len(d)))
        r.append(_data_residuals(m, p, idx, off).detach().numpy())
    r = np.concatenate(r)/1e-5; t = (d.kind == 'terrestrial').to_numpy()
    return float(np.sqrt(np.mean(r[t]**2))), float(np.sqrt(np.mean(r[~t]**2)))
out = dict(tag=f'thesis_wl{wl:g}', world=world, block=block, seed=seed)
out['tr_t'], out['tr_a'] = mis(tr.sample(min(6000, len(tr)), random_state=0))
if va is not None: out['va_t'], out['va_a'] = mis(va)
if world == 'syn':
    for nm, (la, lo, hh) in (('z_st', stations()), ('z_ar', area_points(3000))):
        out[nm] = float(100*np.std((T_at(la, lo, hh)-band_truth(la, lo, hh)[0])/C.normal_gravity_at_height(la, hh), ddof=1))
g_lat = np.arange(36.0, 39.001, 1/40); g_lon = np.arange(251.5, 256.501, 1/40)
LA, LO = np.meshgrid(g_lat, g_lon, indexing='ij')
np.save(f'grid_thesis_{world}_b{block:g}_wl{wl:g}_s{seed}.npy', (T_at(LA.ravel(), LO.ravel(), np.full(LA.size, H0))/9.8).reshape(LA.shape))
print(json.dumps(out), flush=True)
open('thesis.jsonl', 'a').write(json.dumps(out)+'\n')
