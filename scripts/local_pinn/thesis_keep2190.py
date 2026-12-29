"""Re-train the recorded thesis 2190 PINN (FINAL_EA, unchanged) and keep the weights. Never reads GSVS17 observations."""
import sys, json, os, numpy as np, torch
torch.set_num_threads(1); torch.set_flush_denormal(True)
from common import *
from pinngeoid.train import train
from pinngeoid.pipeline import load_region, load_train_region
seed = int(sys.argv[1])
import glob
R = '/home/user/geoid-pinn/outputs/rerun/runs/'
d = os.path.basename(glob.glob(R + f'PINN_*alldata_FINALea6c4_pinn_s{seed}_*')[0])
os.makedirs('final3', exist_ok=True)
cfg = json.load(open(R + d + '/config.json'))['cfg']
tr, _ = real_split(0)
region = load_train_region(load_region('colorado'), ROOT/'data/processed/e6c4')
res, m = train(tr, tr, region, cfg)
torch.save(dict(state=m.state_dict(), cfg=res.cfg, centre=region['centre'], span=region['span']), f'final3/thesisrec_s{seed}.pt')
lat, lon, h = stations()
x = np.column_stack(coords.geodetic_to_ecef(lat, lon, h)) - np.asarray(region['centre'])
with torch.no_grad(): T = m(torch.tensor(x, dtype=torch.float32)).reshape(-1).numpy()
corr = T/C.normal_gravity_at_height(lat, h)
p = np.loadtxt(R + d + '/gsvs17_stations.csv', delimiter=',', skiprows=1, usecols=(3, 4))      # zeta_pred, zeta_base only
diff = corr - (p[:, 0] - p[:, 1])
np.savez(f'final3/thesisrec_s{seed}.npz', corr=corr, repro_std_cm=100*diff.std())
print('thesisrec', seed, 'repro diff std cm', 100*diff.std(), flush=True)
