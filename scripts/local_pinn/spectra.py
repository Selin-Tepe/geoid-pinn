import sys, numpy as np
sys.path.insert(0, '/home/user/w')
from common import *
import classic
from pinngeoid import rbf
from scipy.ndimage import gaussian_filter
from scipy.interpolate import RegularGridInterpolator
g_lat = np.arange(36.0, 39.001, 1/40); g_lon = np.arange(251.5, 256.501, 1/40)
LA, LO = np.meshgrid(g_lat, g_lon, indexing='ij'); HH = np.full(LA.size, H0)
new = np.mean([np.load(f'/home/user/w/final3/pinn_s{s}.npz')['grid'] for s in range(5)], 0)
z = np.load('/home/user/w/final3/classic_2190.npz'); dem = np.load(ROOT/'data/processed/e1080/dem_ceiling.npz')
f = RegularGridInterpolator((dem['lat'], dem['lon']), dem['z'], bounds_error=False, fill_value=None)
src = rbf.source_grid((35.0, 40.0), (250.0, 258.0), 0.1, 0.3, 5000.0, lambda a, b: f(np.column_stack([a, b])))
cl = (classic.T_at(src, z['coef'], LA.ravel(), LO.ravel(), HH)/9.8).reshape(LA.shape)
sig_km = 0.187*150   # gaussian half-power wavelength 150 km
sig = (sig_km/(111.2/40), sig_km/(111.2*np.cos(np.radians(37.5))/40))
for name, v in (('new PINN', new), ('classical unfiltered', cl)):
    lo = gaussian_filter(v, sig, mode='nearest'); hi = v - lo
    print('%-22s total %.2f  longer than 150 km %.2f  shorter %.2f (cm rms, mean removed)' % (name, 100*v.std(), 100*lo.std(), 100*hi.std()))
