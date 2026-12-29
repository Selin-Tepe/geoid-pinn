"""Observation tables for a new reference model: r_new = r_stored(EIGEN-6C4) + effect(EIGEN-6C4) - effect(new).
Also writes the RTM-free variant (the RTM effect is recovered from the raw files). Gravity only, no GSVS17.
python prep.py NAME FIELD.npz ..."""
import sys, numpy as np, pandas as pd
from common import ROOT, C, RefbField
from pinngeoid.coords import geodetic_to_ecef
from pinngeoid.residuals import terrestrial_residual, airborne_residual
from pinngeoid.io.gravity import read_gravd, read_terrestrial
P = ROOT/'data/processed'; RAW = '/home/user/geoid-pinn/data/raw/'
obs = pd.read_parquet(P/'observations.parquet'); e6 = RefbField.load(P/'refb_levels.npz')
terr = (obs.kind == 'terrestrial').to_numpy()
x, y, z = geodetic_to_ecef(obs.lat.to_numpy(), obs.lon.to_numpy(), obs.h_ell.to_numpy()); r = np.sqrt(x*x+y*y+z*z)
def eff(f):
    T, dT = f.eval(obs.lat.to_numpy(), obs.lon.to_numpy(), obs.h_ell.to_numpy())
    return np.where(terr, (-dT - 2*T/r)/C.MGAL, -dT/C.MGAL)
ter = read_terrestrial(RAW+'Colorado_gravity_data.dat'); H = ter.h_ortho.to_numpy(); ter['g_mgal'] += 0.874 - 9.9e-5*H + 3.56e-9*H**2
air = read_gravd(RAW+'GRAVD_ms05_median_debiased_1hz.txt')
air = air[air.lat.between(35, 40) & air.lon.between(250, 258)]
rt, ht = terrestrial_residual(e6, ter.lat.to_numpy(), ter.lon.to_numpy(), ter.h_ortho.to_numpy(), ter.g_mgal.to_numpy(), rtm=None)
ra = airborne_residual(e6, air.lat.to_numpy(), air.lon.to_numpy(), air.h_ell.to_numpy(), air.g_mgal.to_numpy(), rtm=None)
assert terr.sum() == len(ter) and (~terr).sum() == len(air) and np.allclose(obs.lat[terr], ter.lat) and np.allclose(obs.lat[~terr], air.lat)
assert np.allclose(obs.h_ell[terr], ht, atol=1e-3)
rtm = np.r_[rt, ra] - obs.res_mgal.to_numpy()
print('rtm effect std terr/air', rtm[terr].std().round(3), rtm[~terr].std().round(3))
e0 = eff(e6); ok = ~obs.outlier.to_numpy(); rows = []
def stat(res):
    a = res[~terr & ok]; t = res[terr & ok].copy(); g = obs.grp.to_numpy()[terr & ok]
    for k in np.unique(g): t[g == k] -= t[g == k].mean()
    return dict(air_std=float(a.std()), air_mean=float(a.mean()), terr_std=float(t.std()))
rows.append(dict(model='EIGEN-6C4', rtm=True, **stat(obs.res_mgal.to_numpy())))
for name, path in zip(sys.argv[1::2], sys.argv[2::2]):
    d = e0 - eff(RefbField.load(path))
    for use in (True, False):
        o = obs.copy(); o['res_mgal'] = obs.res_mgal + d + (0 if use else rtm); o['res'] = o.res_mgal*C.MGAL
        rows.append(dict(model=name, rtm=use, **stat(o.res_mgal.to_numpy())))
        o.to_parquet(P/f'obs_{name}_{"rtm" if use else "nortm"}.parquet')
t = pd.DataFrame(rows); print(t.round(4).to_string(index=False))
t.to_csv('/mnt/project-files/katki_29aralik/yeni_referans/sonuc/model_gravite_uyumu.csv', index=False)
