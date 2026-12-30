"""Candidate 2 data: cleaned gravity (terrain-consistency correction, extra outlier flags, airborne line offsets),
terrestrial survey offsets NOT pre-subtracted; grp = survey id so the network estimates one offset per survey."""
import sys, numpy as np, pandas as pd
from pathlib import Path
sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parents[2] / 'src'))
from pinngeoid.io.gravity import read_terrestrial
P = Path('/home/user/bitirme/data/processed'); K = Path('/mnt/project-files/katki_29aralik/gravite_deneyi')
r = pd.read_parquet(P/'e6c4/observations.parquet'); tz = pd.read_parquet(K/'aday/observations_temiz.parquet')
c = pd.read_csv(K/'veri/karasal_temiz.csv'); t = read_terrestrial('/home/user/bitirme/data/raw/Colorado_gravity_data.dat'); n = len(t)
assert len(c) == n and np.allclose(r.lat[:n], t.lat) and np.allclose(c.lat, t.lat) and np.allclose(tz.lat, r.lat) and (r.kind[:n] == 'terrestrial').all()
o = tz.copy()                                   # airborne rows stay as cleaned (line offsets removed)
o.loc[:n-1, 'res_mgal'] = r.res_mgal[:n].to_numpy() + c.arazi_duzeltme_mgal.to_numpy()
o['res'] = o.res_mgal*1e-5
o.loc[:n-1, 'grp'] = np.unique(t.survey.to_numpy(), return_inverse=True)[1]
# check: cleaned set = ours minus survey offsets
d = tz.res_mgal[:n].to_numpy() - o.res_mgal[:n].to_numpy() - c.anket_kayma_duzeltme_mgal.to_numpy(); k = ~o.outlier[:n].to_numpy()
assert np.abs(d[k]).max() < 2e-3, np.abs(d[k]).max()
(P/'e6c4_temiz2').mkdir(exist_ok=True); o.to_parquet(P/'e6c4_temiz2/observations.parquet', index=False)
print(len(o), int(o.outlier.sum()), o.grp[:n].nunique(), o.res_mgal[:n][k].std())
