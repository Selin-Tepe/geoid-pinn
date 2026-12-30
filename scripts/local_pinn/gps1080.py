import numpy as np, pandas as pd, torch
from pathlib import Path
from fb import *
import classic
from pinngeoid import rbf
from pinngeoid.rtm import RtmConfig, RtmModel
D = Path('/mnt/project-files/katki_29aralik/pinn_yerel_ag/sonuc')
assert not (D/'gpsbm_1080.csv').exists()
m_ = pd.read_csv('marks.csv'); la, lo, h, No, sm = (m_[k].to_numpy(float) for k in ('lat', 'lon', 'h_ell', 'N_obs', 'sm'))
rtm = RtmModel.from_dem(ROOT/'data/raw/Colorado_dem.grd', RtmConfig(rho=2400, ref_window_arcmin=10))
zr = rtm.zeta(la, lo, rtm.station_height(la, lo, h - No), height='orthometric')
e0 = F1080.zeta(la, lo, h) + zr + sm - No
gam = C.normal_gravity_at_height(la, h); p = torch.tensor(enu(la, lo, h)[0], dtype=torch.float32)
def net(path):
    ck = torch.load(path, weights_only=False); c = ck['cfg']
    n = FB(H=c['H'], omega=c['omega'], seed=c['seed']); n.p = ck['p']
    return n.T_np(p)/gam
E = {'agsiz': [e0]}
for name, d, mode in (('yeni PINN', 'final2', 'pinn'), ('yeni Laplacesiz', 'final2', 'ddn'), ('ilk tur PINN', 'final', 'pinn')):
    E[name] = [e0 + net(f'{d}/{mode}_s{s}.pt') for s in range(5)]
z = np.load('classic_real_full.npz')
dem = np.load(ROOT/'data/processed/e1080/dem_ceiling.npz')
from scipy.interpolate import RegularGridInterpolator
f = RegularGridInterpolator((dem['lat'], dem['lon']), dem['z'], bounds_error=False, fill_value=None)
src = rbf.source_grid((35.0, 40.0), (250.0, 258.0), 0.1, 0.3, 5000.0, lambda a, b: f(np.column_stack([a, b])))
E['klasik'] = [e0 + classic.T_at(src, z['coef'], la, lo, h)/gam]
blk = np.floor(la*111.2/100).astype(int)*1000 + np.floor(lo*111.2*np.cos(np.radians(37.5))/100).astype(int)
u, inv = np.unique(blk, return_inverse=True); ix = [np.flatnonzero(inv == i) for i in range(len(u))]
rng = np.random.default_rng(0); B = [np.concatenate([ix[j] for j in rng.integers(0, len(u), len(u))]) for _ in range(4000)]
sd = lambda v, i=slice(None): float(np.mean([100*np.std(x[i], ddof=1) for x in v]))
rows = []
for name, v in E.items():
    r = dict(model=name, std_cm=sd(v), n=len(la), blok=len(u))
    for ref in ('agsiz', 'yeni PINN'):
        q = np.percentile([sd(v, i) - sd(E[ref], i) for i in B], [2.5, 97.5])
        r.update({f'fark_{ref}': sd(v)-sd(E[ref]), f'lo_{ref}': q[0], f'hi_{ref}': q[1]})
    rows.append(r)
o = pd.DataFrame(rows); o.to_csv(D/'gpsbm_1080.csv', index=False); print(o.round(2).to_string(index=False))
