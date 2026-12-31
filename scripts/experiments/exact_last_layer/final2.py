"""Frozen candidates U1-U4 (last layer solved exactly). final2.py yapay | gercek   (no observed geoid value is read)"""
import sys,warnings,time,os; warnings.filterwarnings('ignore'); sys.path.insert(0,'/home/user/work/uz')
from kk import *; import pandas as pd
from pinngeoid.pipeline import load_region, load_train_region
from pinngeoid.splits import cell_average
from pinngeoid import conventions as C
OUT='/mnt/project-files/katki_29aralik/pinn_uzun_dalga/sonuc/'; W='/home/user/work/'
NET=dict(M=6000,act='azal',q=-2.,lmin=20.,kz=2.5)
CAND=dict(U1=('pd_temiz','sert+',100.,30.),U2=('pd_temiz','sert+',0.,300.),U3=('pd_temiz','yok',100.,30.),U4=('pd','sert+',100.,30.))
reg=load_train_region(load_region('colorado'),W+'pd'); G=C.normal_gravity_at_height
if __name__=='__main__':
    mode=sys.argv[1]; seeds=range(5); rows=[]
    Z=np.load(W+'uz/synth2.npz'); st=(Z['slat'],Z['slon'],Z['sh']); ar=(Z['GA'],Z['GO'],Z['GH'])
    if mode=='yapay':
        cells=pd.read_parquet(W+'uz/synth_cells2.parquet'); keys=[k[2:] for k in Z.files if k.startswith('y_')]; Y=np.column_stack([Z['y_'+k] for k in keys])*1e5
        zs,za=(np.column_stack([Z[p+k] for k in keys]) for p in ('zs_','za_'))
        rows=[dict(aday='taban',tohum=-1,**{k:50*(zs[:,i].std()+za[:,i].std()) for i,k in enumerate(keys)})]
        for s in seeds:
            for kor in ('sert+','yok'):
                m=KK(cells,reg,Net(**NET,seed=s),nc=6000,seed=s,koruma=kor); Ps,Pa=m.pot(*st),m.pot(*ar)
                for n in (('U1','U2') if kor=='sert+' else ('U3',)):
                    a=m.solve(Y,CAND[n][2],CAND[n][3]); e=50*(np.std(Ps@a/G(st[0],st[2])[:,None]-zs,0)+np.std(Pa@a/G(ar[0],ar[2])[:,None]-za,0)); rows.append(dict(aday=n,tohum=s,**dict(zip(keys,e))))
                del m
            t=pd.DataFrame(rows); t['ort']=t[keys].mean(1); t.to_csv(OUT+'sentetik_bagimsiz.csv',index=False)
        print(t.groupby('aday')[keys+['ort']].mean().round(2)); print(t.groupby('aday').ort.std().round(3))
    else:
        os.makedirs(W+'uz/final',exist_ok=True)
        mk=pd.read_csv('/home/user/geoid-pinn/outputs/duyarlilik/gpsbm_marks_FINALea6c4.csv',usecols=['lat','lon','h_ell']); mk=tuple(mk[k].to_numpy() for k in ('lat','lon','h_ell'))
        for s in seeds:
            for ds,kor,ns in (('pd_temiz','sert+',('U1','U2')),('pd_temiz','yok',('U3',)),('pd','sert+',('U4',))):
                o=pd.read_parquet(W+ds+'/observations.parquet'); cells=cell_average(o[~o.outlier].reset_index(drop=True)); Y=cells.res.to_numpy()[:,None]*1e5
                m=KK(cells,reg,Net(**NET,seed=s),nc=6000,seed=s,koruma=kor); P=[m.pot(*x) for x in (st,mk,ar)]
                for n in ns:
                    t0=time.time(); a=m.solve(Y,CAND[n][2],CAND[n][3])[:,0]; z=[p@a/G(x[0],x[2]) for p,x in zip(P,(st,mk,ar))]
                    np.savez(W+f'uz/final/{n}_s{s}.npz',corr=z[0],marks=z[1],area=z[2],coef=m.c[:,0])
                    rows.append(dict(aday=n,tohum=s,uyum_mgal=float(m.fit[0]),duzeltme_alan_std_cm=100*z[2].std(),coz_s=time.time()-t0)); print(rows[-1],flush=True)
                del m,P
        pd.DataFrame(rows).to_csv(OUT+'egitim_kosulari.csv',index=False)
