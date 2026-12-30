"""One GSVS17 look for the consistent-RTM models (protocol in pinn_guclendirme_30aralik)."""
import glob, os, sys, numpy as np, pandas as pd
from common import *
OUT = '/mnt/project-files/pinn_guclendirme_30aralik/'
assert not os.path.exists(OUT + 'puan_gsvs17.csv'), 'already scored'
g = read_gsvs17(ROOT/'data/raw/GSVS17_FieldData.xlsx')
la, lo, h, ob = (g[k].to_numpy(float) for k in ('lat', 'lon', 'h_ell', 'zeta_obs'))
drem = (g.h_ell - g.H_remmer - g.N_obs).to_numpy(float)
rz = pd.read_parquet('/mnt/project-files/veri_e6c4/gsvs17_rtm_zeta.parquet'); assert np.allclose(rz.lat, la)
R = np.load('/home/user/work/restore_185.npz')
base = RefbField.load('/mnt/project-files/veri_e6c4/refb_levels.npz').zeta(la, lo, h) + rz.zeta_rtm.to_numpy() - R['zs_old'] + R['zs_new']
M = pd.read_csv('/mnt/project-files/katki_29aralik/pinn_yerel_ag/d2190/marks640.csv')
mb = (M.base_e6c4 + M.sm - M.N_obs).to_numpy() + R['mz_new'] - R['mz_old']
load = lambda n, k: [np.load(f)[k] for f in sorted(glob.glob(f'final/{n}_s*.npz'))]
names = {'agsiz': None, 'yeni PINN': 'pinn', 'yeni Laplacesiz': 'ddn', 'donmus ayarli PINN': 'donmus', 'klasik': 'klasik'}
for n in names.values():
    if n: assert len(load(n, 'corr')) == (1 if n == 'klasik' else 5), n
E = {k: [base - ob] if n is None else [base - ob + c for c in load(n, 'corr')] for k, n in names.items()}
EM = {k: [mb] if n is None else [mb + c for c in load(n, 'marks')] for k, n in names.items()}
t = pd.read_csv('/mnt/project-files/katki_29aralik/pinn_yerel_ag/sonuc/d2190_c1_istasyon.csv')
E['tezdeki yerel PINN (eski RTM)'] = [t[f'yeni_pinn_s{s}'].to_numpy() - t.zeta_obs.to_numpy() for s in range(5)]
def boots(y, x, km, shift, n=10000):
    b = np.floor((y*111.2 + shift)/km).astype(int)*1000 + np.floor((x*111.2*np.cos(np.radians(37.5)) + shift)/km).astype(int)
    u, inv = np.unique(b, return_inverse=True); ix = [np.flatnonzero(inv == i) for i in range(len(u))]; r = np.random.default_rng(0)
    return [np.concatenate([ix[j] for j in r.integers(0, len(u), len(u))]) for _ in range(n)]
sd = lambda e, i=slice(None): float(np.mean([100*np.std(v[i], ddof=1) for v in e]))
pairs = [('yeni PINN', 'agsiz'), ('yeni PINN', 'yeni Laplacesiz'), ('yeni PINN', 'klasik'), ('yeni PINN', 'donmus ayarli PINN'),
         ('yeni PINN', 'tezdeki yerel PINN (eski RTM)'), ('yeni Laplacesiz', 'agsiz'), ('klasik', 'agsiz')]
def diff(E_, a, b, B):
    q = np.percentile([sd(E_[a], i) - sd(E_[b], i) for i in B], [2.5, 97.5]); return sd(E_[a]) - sd(E_[b]), q[0], q[1]
Er = {k: [v - drem for v in vs] for k, vs in E.items()}
tab = pd.DataFrame([dict(model=k, std_cm=sd(v), std_remmer_cm=sd(Er[k]), tohumlar=' '.join('%.2f' % (100*np.std(x, ddof=1)) for x in v)) for k, v in E.items()])
rows = []
for a, b in pairs:
    for km, sh in ((50, 0), (50, 25)):
        B = boots(la, lo, km, sh)
        for hname, E_ in (('resmi', E), ('remmer', Er)):
            f, l, u = diff(E_, a, b, B); rows.append(dict(a=a, b=b, yukseklik=hname, blok_kaydirma=sh, fark_cm=f, lo=l, hi=u))
mrows = []
use = M.use.to_numpy(bool); old = M.old194.to_numpy(bool)
for setn, m in (('640', use), ('194', use & old), ('446', use & ~old)):
    Em = {k: [v[m] for v in vs] for k, vs in EM.items()}; B = boots(M.lat.to_numpy()[m], M.lon.to_numpy()[m], 100, 0, 4000)
    for k in Em:
        r = dict(kume=setn, model=k, n=int(m.sum()), std_cm=sd(Em[k]))
        for ref in ('agsiz', 'yeni PINN'):
            q = np.percentile([sd(Em[k], i) - sd(Em[ref], i) for i in B], [2.5, 97.5]); r.update({f'fark_{ref}': sd(Em[k]) - sd(Em[ref]), f'lo_{ref}': q[0], f'hi_{ref}': q[1]})
        mrows.append(r)
tab.to_csv(OUT + 'puan_gsvs17.csv', index=False); pd.DataFrame(rows).to_csv(OUT + 'farklar_gsvs17.csv', index=False); pd.DataFrame(mrows).to_csv(OUT + 'puan_gpsnivelman.csv', index=False)
st = pd.DataFrame(dict(lat=la, lon=lo, zeta_obs=ob, zeta_taban_185=base))
for k, n in names.items():
    if n:
        for s, c in enumerate(load(n, 'corr')): st[f'{n}_s{s}'] = base + c
st.to_csv(OUT + 'istasyon.csv', index=False)
pd.set_option('display.width', 200)
print(tab.round(3).to_string(index=False)); print(pd.DataFrame(rows).round(2).to_string(index=False)); print(pd.DataFrame(mrows).round(2).to_string(index=False))
