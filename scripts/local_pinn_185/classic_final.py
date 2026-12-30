import numpy as np, pandas as pd
from common import *
from pinngeoid import rbf
exec(open('classic_tune.py').read().split("if __name__")[0])
tr, _ = real_split(0)
src, m, N, b = normal(tr, 5000.0, 30.0); _, coef, off = solve(src, m, N, b, 5000.0, 1.0)
def at(lat, lon, h):
    x = rbf.ecef(lat, lon, h)
    return np.concatenate([rbf.potential_matrix(x[i:i+1000], src) @ coef for i in range(0, len(x), 1000)])/C.normal_gravity_at_height(lat, h)
lat, lon, h = stations()
M = pd.read_csv('/mnt/project-files/katki_29aralik/pinn_yerel_ag/d2190/marks640.csv')
np.savez('final/klasik_s0.npz', corr=at(lat, lon, h), marks=at(M.lat.to_numpy(), M.lon.to_numpy(), M.h.to_numpy()))
print('classic done')
