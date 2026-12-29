"""Control: thesis PINN (FINAL_A1080 config, repo code) with ONLY w_T = 3, all data. Never reads GSVS17 observations."""
import sys, json, os, numpy as np, torch
torch.set_num_threads(1); torch.set_flush_denormal(True)
from common import *
from pinngeoid.train import train
from pinngeoid.pipeline import load_region, load_train_region
seed = int(sys.argv[1])
R = '/mnt/project-files/katki_29aralik/deney12/outputs/katki_a1080/runs/'
cfg = json.load(open(R + sorted(d for d in os.listdir(R) if d.startswith('PINN'))[0] + '/config.json'))['cfg']
cfg = dict(cfg, w_T=3.0, seed=seed)
tr, _ = real_split(0)
region = load_train_region(load_region('colorado'), ROOT/'data/processed/e1080')
res, m = train(tr, tr, region, cfg)
lat, lon, h = stations()
x = np.column_stack(coords.geodetic_to_ecef(lat, lon, h)) - np.asarray(region['centre'])
with torch.no_grad(): T = m(torch.tensor(x, dtype=torch.float32)).reshape(-1).numpy()
np.savez(f'final2/thesis_s{seed}.npz', corr=T/C.normal_gravity_at_height(lat, h))
print('thesis_wT3', seed, res.train_misfit, flush=True)
