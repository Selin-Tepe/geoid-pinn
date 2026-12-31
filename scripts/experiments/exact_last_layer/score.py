"""The single GSVS17 look: U1-U4 (5 seeds each). Refuses to run twice."""
import sys, glob, os; sys.path.insert(0,'/home/user/geoid-pinn/src')
import numpy as np, pandas as pd
OUT='/mnt/project-files/katki_29aralik/pinn_uzun_dalga/sonuc'; R='/home/user/geoid-pinn/outputs/rerun/runs'
assert not os.path.exists(f'{OUT}/gsvs17_adaylar.csv'),'already scored'
rec=[pd.read_csv(f) for f in sorted(glob.glob(f'{R}/PINN_A_nall_s*_FINALea6c4_pinn_s*/gsvs17_stations.csv'))]; assert len(rec)==10
ddn=[pd.read_csv(f) for f in sorted(glob.glob(f'{R}/DDN_A_nall_s*_FINALea6c4_ddn_s*/gsvs17_stations.csv'))]; assert len(ddn)==10
la,lo,ob,base=(rec[0][k].to_numpy() for k in ('lat','lon','zeta_obs','zeta_base'))
k2=pd.read_csv('/mnt/project-files/katki_29aralik/gravite_deneyi/sonuc/gsvs17_istasyon.csv'); assert np.allclose(k2.lat,la)
M={'taban':[base],'kayitli PINN (10 tohum)':[r.zeta_pred.to_numpy() for r in rec],'kayitli DDN (10 tohum)':[r.zeta_pred.to_numpy() for r in ddn],
   'K2':[k2[[c for c in k2 if c.startswith('K2')][0]].to_numpy()]}
for u in ('U1','U2','U3','U4'):
    f=[np.load(f'/home/user/work/uz/final/{u}_s{s}.npz')['corr'] for s in range(5)]; M[u]=[base+x for x in f]
E={k:np.array(v)-ob for k,v in M.items()}                             # [seed, station]
blk=np.floor(la*111.2/50).astype(int)*1000+np.floor(lo*111.2*np.cos(np.radians(37.5))/50).astype(int)
u,inv=np.unique(blk,return_inverse=True); ix=[np.flatnonzero(inv==i) for i in range(len(u))]
rng=np.random.default_rng(0); B=[np.concatenate([ix[j] for j in rng.integers(0,len(u),len(u))]) for _ in range(5000)]
sd=lambda e,i=slice(None):100*np.std(e[:,i],axis=1,ddof=1)
boot={k:np.array([sd(e,i).mean() for i in B]) for k,e in E.items()}
rows=[]
def cmp(a,b):
    d=sd(E[a]).mean()-sd(E[b]).mean(); q=np.percentile(boot[a]-boot[b],[2.5,97.5]); return d,*q
for k,e in E.items():
    s=sd(e); rows.append(dict(model=k,std_cm=s.mean(),tohum_sapma=s.std(ddof=1) if len(s)>1 else np.nan,tohumlar=' '.join(f'{v:.2f}' for v in s),duzeltme_std_cm=100*(np.array(M[k])-base).std(axis=1).mean()))
t=pd.DataFrame(rows); print(t.round(3).to_string()); t.to_csv(f'{OUT}/gsvs17_adaylar.csv',index=False)
c=[]
for a,b in (('U1','kayitli PINN (10 tohum)'),('U1','taban'),('U1','U2'),('U1','U3'),('U1','U4'),('U1','K2'),('U2','kayitli DDN (10 tohum)'),('U4','kayitli PINN (10 tohum)'),('K2','kayitli PINN (10 tohum)')):
    d,l,h=cmp(a,b); c.append(dict(a=a,b=b,fark_cm=d,lo=l,hi=h))
c=pd.DataFrame(c); print(len(u),'blok'); print(c.round(3).to_string()); c.to_csv(f'{OUT}/gsvs17_farklar.csv',index=False)
print('BASARI (U1 - kayitli PINN):',bool(c.fark_cm[0]<=-0.10 and c.hi[0]<0))
pd.DataFrame(dict(lat=la,lon=lo,zeta_obs=ob,**{k.split(' (')[0]:np.mean(v,0) for k,v in M.items()})).to_csv(f'{OUT}/gsvs17_istasyon.csv',index=False)
