"""Second check (protocol addendum 1): 194 GPS/levelling marks, same selection, N - zeta and 100 km blocks as gravite_deneyi/kod/gpsbm.py."""
import sys; sys.path.insert(0,'/home/user/geoid-pinn/src')
import numpy as np, pandas as pd
RAW='/home/user/geoid-pinn/data/raw'
m=pd.read_csv('/home/user/geoid-pinn/outputs/duyarlilik/gpsbm_marks_FINALea6c4.csv'); sep=m.sep_ngs.to_numpy(); use=np.isfinite(sep)
r0=m.base.to_numpy()-(m.N_obs.to_numpy()-sep); mad=1.4826*np.median(np.abs(r0[use]-np.median(r0[use]))); use&=np.abs(r0-np.median(r0[use]))<=5*mad
mm=m[use].reset_index(drop=True); la,lo,h=(mm[k].to_numpy() for k in ('lat','lon','h_ell'))
from pinngeoid import geoid as G
from pinngeoid.io.gravity import read_terrestrial
t=read_terrestrial(f'{RAW}/Colorado_gravity_data.dat'); z=np.load('/home/user/geoid-pinn/results/eksik_analizler/PINN_FINAL_EA_s0_grid.npz'); glat,glon=z['lat'],z['lon']%360
D=G.bouguer_grid(t.lat.to_numpy(float),np.mod(t.lon.to_numpy(float),360),G.bouguer_anomaly(t.lat,t.h_ortho,t.g_mgal),glat,glon)
e0=mm.base.to_numpy()+G.separation(la,h-mm.N_obs.to_numpy(),G.interp(glat,glon,D,la,lo))-mm.N_obs.to_numpy()
blk=np.floor(la*111.2/100).astype(int)*1000+np.floor(lo*111.2*np.cos(np.radians(37.5))/100).astype(int)
u,inv=np.unique(blk,return_inverse=True); ix=[np.flatnonzero(inv==i) for i in range(len(u))]; rng=np.random.default_rng(0); B=[np.concatenate([ix[j] for j in rng.integers(0,len(u),len(u))]) for _ in range(4000)]
sd=lambda v,i=slice(None):100*np.std(v[i],ddof=1); rows=[dict(cozum='taban',std_cm=sd(e0),fark_cm=0,lo=0,hi=0,n=len(mm),blok=len(u))]
for n in ('U1','U2','U3','U4'):
    E=[e0+np.load(f'/home/user/work/uz/final/{n}_s{s}.npz')['marks'][use] for s in range(5)]; f=lambda i=slice(None):np.mean([sd(e,i) for e in E])
    q=np.percentile([f(i)-sd(e0,i) for i in B],[2.5,97.5]); rows.append(dict(cozum=n,std_cm=f(),fark_cm=f()-sd(e0),lo=q[0],hi=q[1],n=len(mm),blok=len(u)))
o=pd.DataFrame(rows); print(o.round(2).to_string(index=False)); o.to_csv('/mnt/project-files/katki_29aralik/pinn_uzun_dalga/sonuc/gpsbm_denetimi.csv',index=False)
