import sys; sys.path.insert(0,'/home/user/geoid-pinn/src')
import numpy as np, pandas as pd
m=pd.read_csv('/home/user/geoid-pinn/outputs/duyarlilik/gpsbm_marks_FINALea6c4.csv'); sep=m.sep_ngs.to_numpy(); use=np.isfinite(sep)
r0=m.base.to_numpy()-(m.N_obs.to_numpy()-sep); mad=1.4826*np.median(np.abs(r0[use]-np.median(r0[use]))); use&=np.abs(r0-np.median(r0[use]))<=5*mad
mm=m[use].reset_index(drop=True); la,lo,h=(mm[k].to_numpy() for k in ('lat','lon','h_ell'))
from pinngeoid import geoid as G
from pinngeoid.io.gravity import read_terrestrial
t=read_terrestrial('/home/user/bitirme/data/raw/Colorado_gravity_data.dat'); z=np.load('/home/user/geoid-pinn/results/eksik_analizler/PINN_FINAL_EA_s0_grid.npz'); glat,glon=z['lat'],z['lon']%360
D=G.bouguer_grid(t.lat.to_numpy(float),np.mod(t.lon.to_numpy(float),360),G.bouguer_anomaly(t.lat,t.h_ortho,t.g_mgal),glat,glon)
mm['sm']=G.separation(la,h-mm.N_obs.to_numpy(),G.interp(glat,glon,D,la,lo)); mm.to_csv('marks.csv',index=False); print(len(mm))
