import numpy as np
from common import *
import classic
tr, _ = real_split(0)
src, coef, off = classic.solve(tr)
np.savez('classic_real_full.npz', coef=coef, off=off)
g_lat = np.arange(36.0, 39.001, 1/40); g_lon = np.arange(251.5, 256.501, 1/40)
LA, LO = np.meshgrid(g_lat, g_lon, indexing='ij')
Z = (classic.T_at(src, coef, LA.ravel(), LO.ravel(), np.full(LA.size, H0))/9.8).reshape(LA.shape)
np.save('grid_classic.npy', Z)
