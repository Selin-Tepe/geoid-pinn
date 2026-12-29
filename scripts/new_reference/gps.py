"""GPS/levelling marks (secondary check, no selection): 194 'old' and 446 'new' marks of pinn_uzun_dalga (Ek 18). python gps.py NAME rtm|nortm"""
import sys, numpy as np, pandas as pd, torch
from fb import *
from pinngeoid.rtm import RtmConfig, RtmModel, read_dem_grd
name, mode = sys.argv[1], sys.argv[2]
D = Path('/mnt/project-files/katki_29aralik/yeni_referans'); W = Path('/home/user/yr/w')
T = pd.read_csv('/mnt/project-files/katki_29aralik/pinn_uzun_dalga/sonuc/tahminler/ek18_noktalar.csv')
rec = pd.read_csv('/home/user/geoid-pinn/outputs/duyarlilik/gpsbm_marks_FINALea6c4.csv')
la, lo = T.lat.to_numpy(), np.mod(T.lon.to_numpy(), 360)
z, la0, lo0, d = read_dem_grd('/home/user/geoid-pinn/data/raw/Colorado_dem.grd')
dem = z[np.clip(np.round((la-la0)/d).astype(int), 0, z.shape[0]-1), np.clip(np.round((lo-np.mod(lo0, 360))/d).astype(int), 0, z.shape[1]-1)]
h = np.array(T.pid.map(dict(zip(rec.pid, rec.h_ell))).to_numpy(float))
miss = ~np.isfinite(h); h[miss] = dem[miss] - 17.0              # extra NGS marks: height only enters through the smooth difference field
print('nokta', len(T), 'yuksekligi DEMden', int(miss.sum()))
e6 = RefbField.load(ROOT/'data/processed/refb_levels.npz'); new = RefbField.load(W/f'{name}.npz')
diff = new.zeta(la, lo, h) - e6.zeta(la, lo, h)
if mode == 'nortm':
    rtm = RtmModel.from_dem('/home/user/geoid-pinn/data/raw/Colorado_dem.grd', RtmConfig(rho=2400, ref_window_arcmin=7.5))
    diff = diff - rtm.zeta(la, lo, rtm.station_height(la, lo, np.where(miss, dem, h - T.pid.map(dict(zip(rec.pid, rec.N_obs))).to_numpy(float))), height='orthometric')
e0 = T.agsiz_hata_m.to_numpy(); base = e0 + diff
def corr(m):
    out = []
    for s in range(5):
        q = torch.load(W/f'final/{name}_{m}_s{s}.pt', weights_only=False); c = q['cfg']
        net = FB(H=c['H'], omega=c['omega'], seed=s); net.p = q['p']
        out.append(net.T_np(torch.tensor(enu(la, lo, h)[0], dtype=torch.float32))/C.normal_gravity_at_height(la, h))
    return out
P, Q = corr('pinn'), corr('ddn')
kl = np.load(W/f'final/{name}_klasik.npz')
exec(open('/mnt/project-files/katki_29aralik/pinn_yerel_ag/kod/classic.py').read().split('def T_at')[1].split('if __name__')[0].join(['def T_at', '']))
from pinngeoid import rbf
K = T_at(kl['src'], kl['coef'], la, lo, h)/C.normal_gravity_at_height(la, h)
E = {'agsiz': [base], 'PINN': [base+c for c in P], 'Laplacesiz es': [base+c for c in Q], 'klasik': [base+K], 'EIGEN-6C4 agsiz': [e0]}
rows = []
for set_, m in (('194', T.eski.to_numpy(bool)), ('446', T.yeni.to_numpy(bool))):
    blk = np.floor(la[m]*111.2/100).astype(int)*1000 + np.floor(lo[m]*111.2*np.cos(np.radians(37.5))/100).astype(int)
    u, inv = np.unique(blk, return_inverse=True); ix = [np.flatnonzero(inv == i) for i in range(len(u))]; r = np.random.default_rng(0)
    B = [np.concatenate([ix[j] for j in r.integers(0, len(u), len(u))]) for _ in range(4000)]
    sd = lambda e, i=slice(None): float(np.mean([100*np.std(v[m][i], ddof=1) for v in e]))
    for k, v in E.items():
        q = np.percentile([sd(E['PINN'], i) - sd(v, i) for i in B], [2.5, 97.5])
        rows.append(dict(kume=set_, n=int(m.sum()), blok=len(u), model=k, std_cm=sd(v), pinn_fark=sd(E['PINN'])-sd(v), lo=q[0], hi=q[1]))
o = pd.DataFrame(rows); o.to_csv(D/f'sonuc/{name}_gps.csv', index=False); print(o.round(3).to_string(index=False))
