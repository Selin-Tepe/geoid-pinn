"""The single GSVS17 look of a degree-2190 candidate. python score3.py <final3|final4> <c1|c2>"""
import glob, sys, numpy as np, pandas as pd
from pathlib import Path
from common import *
src, tag = sys.argv[1], sys.argv[2]
D = Path('/mnt/project-files/katki_29aralik/pinn_yerel_ag'); S = D/'sonuc'
assert not (S/f'd2190_{tag}_puan.csv').exists(), 'already scored'
g = read_gsvs17(ROOT/'data/raw/GSVS17_FieldData.xlsx')
la, lo, h, ob = (g[k].to_numpy(float) for k in ('lat', 'lon', 'h_ell', 'zeta_obs'))
rz = pd.read_parquet(ROOT/'data/processed/e6c4/gsvs17_rtm_zeta.parquet'); assert np.allclose(rz.lat, la)
base = RefbField.load(ROOT/'data/processed/e6c4/refb_levels.npz').zeta(la, lo, h) + rz.zeta_rtm.to_numpy()
def rec(kind):
    F = sorted(glob.glob(f'/home/user/geoid-pinn/outputs/rerun/runs/{kind}_*alldata_FINALea6c4_*/gsvs17_stations.csv')); assert len(F) == 10
    t = [pd.read_csv(f) for f in F]; assert all(np.allclose(x.zeta_base, base, atol=1e-3) for x in t)
    return [x.zeta_pred.to_numpy() - ob for x in t]
load = lambda d, m: [base - ob + np.load(f'{d}/{m}_s{s}.npz')['corr'] for s in range(5)]
E = {'agsiz': [base-ob], 'tez PINN': rec('PINN'), 'tez DDN': rec('DDN'), 'klasik': [base-ob+np.load('final3/classic_corr_st.npy')],
     'yeni PINN': load(src, 'pinn'), 'yeni Laplacesiz': load(src, 'ddn')}
if tag == 'c2':
    E['birinci aday PINN'] = load('final3', 'pinn')
for k in [k for k in E if len(E[k]) > 1]:
    E[k + ', tohum ortalamasi'] = [np.mean(E[k], 0)]
def blocks(km=50, n=10000):
    b = np.floor(la*111.2/km).astype(int)*1000 + np.floor(lo*111.2*np.cos(np.radians(37.5))/km).astype(int)
    u, inv = np.unique(b, return_inverse=True); ix = [np.flatnonzero(inv == i) for i in range(len(u))]; r = np.random.default_rng(0)
    return len(u), [np.concatenate([ix[j] for j in r.integers(0, len(u), len(u))]) for _ in range(n)]
nb, B = blocks()
sd = lambda e, i=slice(None): float(np.mean([100*np.std(v[i], ddof=1) for v in e]))
tab = pd.DataFrame([dict(model=k, std_cm=sd(v), seed_sd=float(np.std([100*np.std(x, ddof=1) for x in v])), mean_cm=float(np.mean([100*x.mean() for x in v])),
                         duzeltme_rms_cm=float(np.mean([100*np.sqrt(np.mean((x-(base-ob))**2)) for x in v])),
                         seeds=' '.join('%.2f' % (100*np.std(x, ddof=1)) for x in v)) for k, v in E.items()])
pairs = [('yeni PINN', 'tez PINN'), ('yeni PINN', 'agsiz'), ('yeni PINN', 'yeni Laplacesiz'), ('yeni PINN', 'klasik'), ('yeni Laplacesiz', 'agsiz'), ('yeni PINN, tohum ortalamasi', 'agsiz')]
if tag == 'c2':
    pairs.append(('yeni PINN', 'birinci aday PINN'))
rows = []
for a, b in pairs:
    q = np.percentile([sd(E[a], i) - sd(E[b], i) for i in B], [2.5, 97.5])
    rows.append(dict(a=a, b=b, fark_cm=sd(E[a]) - sd(E[b]), lo=q[0], hi=q[1], blok=nb))
tab.to_csv(S/f'd2190_{tag}_puan.csv', index=False); pd.DataFrame(rows).to_csv(S/f'd2190_{tag}_farklar.csv', index=False)
out = pd.DataFrame(dict(lat=la, lon=lo, zeta_obs=ob, zeta_taban=base))
for m in ('pinn', 'ddn'):
    for s in range(5): out[f'yeni_{m}_s{s}'] = base + np.load(f'{src}/{m}_s{s}.npz')['corr']
out['klasik'] = base + np.load('final3/classic_corr_st.npy')
out.to_csv(S/f'd2190_{tag}_istasyon.csv', index=False)
print(tab.round(3).to_string(index=False)); print(pd.DataFrame(rows).round(3).to_string(index=False))
