"""THE single GSVS17 look. 5 seeds PINN and 5 seeds Laplace-free twin, frozen setting (PROTOKOL Ek 1)."""
import glob, os, json, numpy as np, pandas as pd
from pathlib import Path
from common import *
D = Path('/mnt/project-files/katki_29aralik/pinn_yerel_ag'); (D/'sonuc').mkdir(exist_ok=True)
assert not (D/'sonuc/tur2_gsvs17_puan.csv').exists(), 'already scored'
g = read_gsvs17(ROOT/'data/raw/GSVS17_FieldData.xlsx')
la, lo, h, ob = (g[k].to_numpy(float) for k in ('lat', 'lon', 'h_ell', 'zeta_obs'))
rz = pd.read_parquet(ROOT/'data/processed/e1080/gsvs17_rtm_zeta.parquet'); assert np.allclose(rz.lat, la)
base = F1080.zeta(la, lo, h) + rz.zeta_rtm.to_numpy()
R = '/mnt/project-files/katki_29aralik/deney12/outputs/katki_a1080/runs'
def rec(n):
    F = sorted(glob.glob(f'{R}/{n}_C_*/gsvs17_stations.csv')); assert len(F) == 3
    t = [pd.read_csv(f) for f in F]; assert all(np.allclose(x.zeta_base, base, atol=1e-4) for x in t)
    return [x.zeta_pred.to_numpy() - ob for x in t]
kl = pd.read_csv('/mnt/project-files/katki_29aralik/ucak_araligi/sonuc/gsvs17_istasyon_1080.csv'); assert np.allclose(kl.lat, la)
new = {m: [np.load(f'final2/{m}_s{s}.npz')['corr'] for s in range(5)] for m in ('pinn', 'ddn')}
E = {'agsiz': [base-ob], 'tez PINN': rec('PINN'), 'tez DDN': rec('DDN'), 'klasik': [kl.klasik_1080_tum.to_numpy()-ob],
     'yeni PINN': [base-ob+c for c in new['pinn']], 'yeni Laplacesiz': [base-ob+c for c in new['ddn']]}
def blocks(km=50, n=10000):
    b = np.floor(la*111.2/km).astype(int)*1000 + np.floor(lo*111.2*np.cos(np.radians(37.5))/km).astype(int)
    u, inv = np.unique(b, return_inverse=True); ix = [np.flatnonzero(inv == i) for i in range(len(u))]; r = np.random.default_rng(0)
    return len(u), [np.concatenate([ix[j] for j in r.integers(0, len(u), len(u))]) for _ in range(n)]
first = pd.read_csv(D/'sonuc/gsvs17_istasyon.csv')
E['ilk tur PINN'] = [first[f'yeni_pinn_s{s}'].to_numpy()-ob for s in range(5)]
E['yeni PINN, tohum ortalamasi'] = [np.mean(E['yeni PINN'], 0)]
E['yeni Laplacesiz, tohum ortalamasi'] = [np.mean(E['yeni Laplacesiz'], 0)]
E['tez PINN, tohum ortalamasi'] = [np.mean(E['tez PINN'], 0)]
E['tez PINN, w_T=3'] = [base-ob+np.load(f'final2/thesis_s{s}.npz')['corr'] for s in range(3)]
nb, B = blocks()
sd = lambda e, i=slice(None): float(np.mean([100*np.std(v[i], ddof=1) for v in e]))
tab = [dict(model=k, std_cm=sd(v), seed_sd=float(np.std([100*np.std(x, ddof=1) for x in v])), mean_cm=float(np.mean([100*x.mean() for x in v])),
            seeds=' '.join('%.2f' % (100*np.std(x, ddof=1)) for x in v)) for k, v in E.items()]
pd.DataFrame(tab).to_csv(D/'sonuc/tur2_gsvs17_puan.csv', index=False)
rows = []
for a, b in (('yeni PINN', 'tez PINN'), ('yeni PINN', 'yeni Laplacesiz'), ('yeni PINN', 'agsiz'), ('yeni PINN', 'klasik'), ('yeni Laplacesiz', 'agsiz'), ('tez PINN', 'agsiz'), ('yeni PINN', 'ilk tur PINN'), ('yeni PINN', 'tez PINN, w_T=3'), ('tez PINN, w_T=3', 'tez PINN'), ('yeni PINN, tohum ortalamasi', 'tez PINN, tohum ortalamasi'), ('yeni PINN, tohum ortalamasi', 'klasik')):
    q = np.percentile([sd(E[a], i) - sd(E[b], i) for i in B], [2.5, 97.5])
    rows.append(dict(a=a, b=b, fark_cm=sd(E[a]) - sd(E[b]), lo=q[0], hi=q[1], blok=nb))
pd.DataFrame(rows).to_csv(D/'sonuc/tur2_gsvs17_farklar.csv', index=False)
out = pd.DataFrame(dict(lat=la, lon=lo, zeta_obs=ob, zeta_taban=base))
for s in range(3): out[f'tez_wT3_s{s}'] = base + np.load(f'final2/thesis_s{s}.npz')['corr']
for m in ('pinn', 'ddn'):
    for s in range(5): out[f'yeni_{m}_s{s}'] = base + new[m][s]
out.to_csv(D/'sonuc/tur2_gsvs17_istasyon.csv', index=False)
print(pd.DataFrame(tab).round(3).to_string(index=False)); print(pd.DataFrame(rows).round(3).to_string(index=False))
