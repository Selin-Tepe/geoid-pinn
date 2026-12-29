"""Independent re-score: observations and baseline from the thesis's recorded run file, corrections from the saved npz. Imports nothing of ours."""
import glob, numpy as np, pandas as pd
ref = pd.read_csv(sorted(glob.glob('/home/user/geoid-pinn/outputs/rerun/runs/PINN_*alldata_FINALea6c4_pinn_s0_*/gsvs17_stations.csv'))[0])
e0 = (ref.zeta_base - ref.zeta_obs).to_numpy(); n = len(ref)
std = lambda e: 100*float(np.std(e, ddof=1))
print('n', n, 'no network %.3f' % std(e0))
F = sorted(glob.glob('/home/user/geoid-pinn/outputs/rerun/runs/PINN_*alldata_FINALea6c4_*/gsvs17_stations.csv'))
print('thesis PINN %.3f (%d seeds, same lat order: %s)' % (np.mean([std(t.zeta_pred-t.zeta_obs) for t in map(pd.read_csv, F)]), len(F), all(np.allclose(pd.read_csv(f).lat, ref.lat) for f in F)))
for m in ('pinn', 'ddn'):
    c = [np.load(f'/home/user/w/final3/{m}_s{s}.npz')['corr'] for s in range(5)]
    print(m, 'new %.3f' % np.mean([std(e0+x) for x in c]), [round(std(e0+x), 2) for x in c])
new = np.mean([np.load(f'/home/user/w/final3/pinn_s{s}.npz')['corr'] for s in range(5)], 0)
twin = np.mean([np.load(f'/home/user/w/final3/ddn_s{s}.npz')['corr'] for s in range(5)], 0)
th = np.mean([(t.zeta_pred - t.zeta_base).to_numpy() for t in map(pd.read_csv, F)], 0)
k = np.load('/mnt/project-files/katki_29aralik/gravite_deneyi/aday/K2d.npz')['st']
cl = np.load('/home/user/w/final3/classic_corr_st.npy')
print('correction shape along the line (no observations used): correlation with new PINN, rms cm')
for name, v in (('new PINN', new), ('twin', twin), ('thesis PINN', th), ('classical unfiltered', cl), ('classical <400 km (K2d)', k)):
    print('  %-26s r=%.2f rms(mean removed)=%.2f' % (name, np.corrcoef(new, v)[0, 1], std(v)))
