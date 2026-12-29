"""THE single GSVS17 look for one model. python score.py NAME rtm|nortm  (run once per model)."""
import sys, json, glob, numpy as np, pandas as pd
from pathlib import Path
from common import *
name, mode = sys.argv[1], sys.argv[2]
D = Path('/mnt/project-files/katki_29aralik/yeni_referans'); W = Path('/home/user/yr/w')
assert not (D/f'sonuc/{name}_gsvs17_puan.csv').exists(), 'already scored'
g = read_gsvs17(ROOT/'data/raw/GSVS17_FieldData.xlsx')
la, lo, h, ob = (g[k].to_numpy(float) for k in ('lat', 'lon', 'h_ell', 'zeta_obs'))
rz = pd.read_parquet('/mnt/project-files/veri_e6c4/gsvs17_rtm_zeta.parquet'); assert np.allclose(rz.lat, la)
e6 = RefbField.load(ROOT/'data/processed/refb_levels.npz').zeta(la, lo, h) + rz.zeta_rtm.to_numpy()
base = RefbField.load(W/f'{name}.npz').zeta(la, lo, h) + (rz.zeta_rtm.to_numpy() if mode == 'rtm' else 0.0)
load = lambda m: [np.load(W/f'final/{name}_{m}_s{s}.npz')['corr'] for s in range(5)]
P, Q = load('pinn'), load('ddn'); K = np.load(W/f'final/{name}_klasik.npz')['corr']
E = {'agsiz': [base-ob], 'PINN': [base-ob+c for c in P], 'Laplacesiz es': [base-ob+c for c in Q], 'klasik': [base-ob+K],
     'PINN tohum ortalamasi': [base-ob+np.mean(P, 0)], 'Laplacesiz tohum ortalamasi': [base-ob+np.mean(Q, 0)], 'EIGEN-6C4 agsiz': [e6-ob]}
def blocks(km=50, n=10000):
    b = np.floor(la*111.2/km).astype(int)*1000 + np.floor(lo*111.2*np.cos(np.radians(37.5))/km).astype(int)
    u, inv = np.unique(b, return_inverse=True); ix = [np.flatnonzero(inv == i) for i in range(len(u))]; r = np.random.default_rng(0)
    return len(u), [np.concatenate([ix[j] for j in r.integers(0, len(u), len(u))]) for _ in range(n)]
nb, B = blocks()
sd = lambda e, i=slice(None): float(np.mean([100*np.std(v[i], ddof=1) for v in e]))
tab = pd.DataFrame([dict(model=k, std_cm=sd(v), mean_cm=float(np.mean([100*x.mean() for x in v])), seeds=' '.join('%.2f' % (100*np.std(x, ddof=1)) for x in v)) for k, v in E.items()])
rows = []
for a, b in (('PINN', 'agsiz'), ('PINN', 'Laplacesiz es'), ('PINN', 'klasik'), ('PINN', 'EIGEN-6C4 agsiz'), ('agsiz', 'EIGEN-6C4 agsiz'), ('Laplacesiz es', 'agsiz')):
    q = np.percentile([sd(E[a], i) - sd(E[b], i) for i in B], [2.5, 97.5])
    rows.append(dict(a=a, b=b, fark_cm=sd(E[a]) - sd(E[b]), lo=q[0], hi=q[1], blok=nb))
tab.to_csv(D/f'sonuc/{name}_gsvs17_puan.csv', index=False); pd.DataFrame(rows).to_csv(D/f'sonuc/{name}_gsvs17_farklar.csv', index=False)
out = pd.DataFrame(dict(lat=la, lon=lo, zeta_obs=ob, zeta_taban=base, klasik=base+K))
for s in range(5): out[f'pinn_s{s}'] = base+P[s]; out[f'ddn_s{s}'] = base+Q[s]
out.to_csv(D/f'sonuc/{name}_gsvs17_istasyon.csv', index=False)
print(tab.round(3).to_string(index=False)); print(pd.DataFrame(rows).round(3).to_string(index=False))
