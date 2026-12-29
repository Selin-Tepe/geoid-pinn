"""Classical point-mass + survey offsets (the setting used before: 5 km, air weight 10, ridge 0.1). python classic.py NAME ; env OBS."""
import sys, json, numpy as np
from common import *
from pinngeoid import rbf
from scipy.interpolate import RegularGridInterpolator
exec(open('/mnt/project-files/katki_29aralik/pinn_yerel_ag/kod/classic.py').read().split("def solve")[1].split("if __name__")[0].join(["def solve", ""]))
def run(tr):
    return solve(tr)
name = sys.argv[1]; out = {}
tr, va = real_split(0.1, 0)
src, coef, off = run(tr)
for k, d in (('tr', tr.sample(6000, random_state=0)), ('va', va)):
    res = (d.res.to_numpy() - predict_g(src, coef, off, d))/1e-5; t = (d.kind == 'terrestrial').to_numpy()
    out[k+'_t'] = float(np.sqrt(np.mean(res[t]**2))); out[k+'_a'] = float(np.sqrt(np.mean(res[~t]**2)))
tr, _ = real_split(0)
src, coef, off = run(tr)
lat, lon, h = stations()
np.savez(f'final/{name}_klasik.npz', corr=T_at(src, coef, lat, lon, h)/C.normal_gravity_at_height(lat, h), src=src, coef=coef)
json.dump(out, open(f'final/{name}_klasik.json', 'w')); print(name, out, flush=True)
