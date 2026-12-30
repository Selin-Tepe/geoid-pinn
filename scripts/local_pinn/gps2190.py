"""Degree-2190 models on the GPS/levelling marks (194 old, 446 new). python gps2190.py <final3|final4> <c1|c2>"""
import sys, numpy as np, pandas as pd, torch
from pathlib import Path
from fb import *
import classic
from pinngeoid import rbf
from pinngeoid.train import _new_model
src_dir, tag = sys.argv[1], sys.argv[2]
D = Path('/mnt/project-files/katki_29aralik/pinn_yerel_ag/sonuc')
assert not (D/f'gps_2190_{tag}.csv').exists()
M = pd.read_csv('marks640.csv'); M = M[M.use].reset_index(drop=True)
la, lo, h, No, sm, base = (M[k].to_numpy(float) for k in ('lat', 'lon', 'h', 'N_obs', 'sm', 'base_e6c4'))
e0 = base + sm - No; gam = C.normal_gravity_at_height(la, h); p = torch.tensor(enu(la, lo, h)[0], dtype=torch.float32)
def net(path):
    ck = torch.load(path, weights_only=False); c = ck['cfg']; n = FB(H=c['H'], omega=c['omega'], seed=c['seed']); n.p = ck['p']
    return n.T_np(p)/gam
def thesis(path):
    ck = torch.load(path, weights_only=False); c = ck['cfg']
    fkw = dict(feat_shape=c['feat_shape'], feat_box=c['feat_box'], abs_centre=ck['centre']) if c.get('feat_shape') else {}
    m = _new_model(c, ck['span'], fkw); m.load_state_dict(ck['state'])
    x = np.column_stack(coords.geodetic_to_ecef(la, lo, h)) - np.asarray(ck['centre'])
    with torch.no_grad(): return m(torch.tensor(x, dtype=torch.float32)).reshape(-1).numpy()/gam
z = np.load('final3/classic_2190.npz'); dem = np.load(ROOT/'data/processed/e1080/dem_ceiling.npz')
from scipy.interpolate import RegularGridInterpolator
f = RegularGridInterpolator((dem['lat'], dem['lon']), dem['z'], bounds_error=False, fill_value=None)
sg = rbf.source_grid((35.0, 40.0), (250.0, 258.0), 0.1, 0.3, 5000.0, lambda a, b: f(np.column_stack([a, b])))
E = {'agsiz': [e0], 'tez PINN': [e0 + thesis(f'final3/thesisrec_s{s}.pt') for s in range(3)],
     'klasik': [e0 + classic.T_at(sg, z['coef'], la, lo, h)/gam],
     'yeni PINN': [e0 + net(f'{src_dir}/pinn_s{s}.pt') for s in range(5)],
     'yeni Laplacesiz': [e0 + net(f'{src_dir}/ddn_s{s}.pt') for s in range(5)]}
if tag == 'c2':
    E['birinci aday PINN'] = [e0 + net(f'final3/pinn_s{s}.pt') for s in range(5)]
def boot(mask):
    blk = np.floor(la[mask]*111.2/100).astype(int)*1000 + np.floor(lo[mask]*111.2*np.cos(np.radians(37.5))/100).astype(int)
    u, inv = np.unique(blk, return_inverse=True); ix = [np.flatnonzero(inv == i) for i in range(len(u))]; rng = np.random.default_rng(0)
    return len(u), [np.concatenate([ix[j] for j in rng.integers(0, len(u), len(u))]) for _ in range(4000)]
rows = []
for setname, mask in (('yeni 446', ~M.old194.to_numpy()), ('eski 194', M.old194.to_numpy()), ('tum 640', np.ones(len(M), bool))):
    nb, B = boot(mask)
    sd = lambda v, i=slice(None): float(np.mean([100*np.std(x[mask][i], ddof=1) for x in v]))
    for name, v in E.items():
        r = dict(kume=setname, model=name, std_cm=sd(v), n=int(mask.sum()), blok=nb)
        for ref in ('tez PINN', 'agsiz', 'yeni PINN'):
            q = np.percentile([sd(v, i) - sd(E[ref], i) for i in B], [2.5, 97.5])
            r.update({f'fark_{ref}': sd(v)-sd(E[ref]), f'lo_{ref}': q[0], f'hi_{ref}': q[1]})
        rows.append(r)
o = pd.DataFrame(rows); o.to_csv(D/f'gps_2190_{tag}.csv', index=False)
print(o[[c for c in o.columns if c in ('kume','model','std_cm','n') or c.endswith('tez PINN') or c.endswith('agsiz')]].round(2).to_string(index=False))
