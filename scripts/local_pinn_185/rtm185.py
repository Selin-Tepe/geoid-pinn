"""Consistent RTM (reference surface = DEM sharply low-passed at 360/2190 = 18.5 km, fixed by theory).
Same construction as inceleme/v9_betikler/rtm2.py. GSVS17 file is read for station positions/heights only."""
import sys, time
sys.path.insert(0, '/home/user/geoid-pinn/src')
import numpy as np, pandas as pd
from scipy import fft
from pinngeoid import rtm as R
from pinngeoid.residuals import RefbField, _gamma_h
from pinngeoid.io.gsvs import read_gsvs17
from pinngeoid import conventions as C

RAW = '/home/user/geoid-pinn/data/raw/'; E = '/mnt/project-files/veri_e6c4/'; LAM = 18.5
z, a0, b0, d = R.read_dem_grd(RAW + 'Colorado_dem.grd')

def lowpass(zz):
    k = 10; ni, nj = zz.shape[0]//k, zz.shape[1]//k
    c = zz[:ni*k, :nj*k].reshape(ni, k, nj, k).mean((1, 3), dtype=float); m = c.mean()
    P = 240; q = np.pad(c - m, P, mode='reflect')
    dy = k*d*111.2; dx = k*d*111.32*np.cos(np.radians(37.5))
    K = np.hypot(fft.fftfreq(q.shape[0], dy)[:, None], fft.rfftfreq(q.shape[1], dx)[None])*LAM
    r = (fft.irfft2(fft.rfft2(q)*(K <= 1), s=q.shape)[P:-P, P:-P] + m).astype(np.float32)
    ii = (np.arange(zz.shape[0]) - (k-1)/2)/k; jj = (np.arange(zz.shape[1]) - (k-1)/2)/k
    i0 = np.clip(np.floor(ii).astype(int), 0, ni-2); u = np.clip(ii - i0, 0, 1).astype(np.float32)
    j0 = np.clip(np.floor(jj).astype(int), 0, nj-2); v = np.clip(jj - j0, 0, 1).astype(np.float32)
    rowi = r[i0]*(1-u)[:, None] + r[i0+1]*u[:, None]
    return rowi[:, j0]*(1-v) + rowi[:, j0+1]*v

def model(consistent):
    if consistent:
        orig = R.uniform_filter; R.uniform_filter = lambda a, size, mode: lowpass(a)
    m = R.RtmModel(z, a0, b0, d, R.RtmConfig(rho=2400, ref_window_arcmin=7.5))
    if consistent: R.uniform_filter = orig
    return m

o = pd.read_parquet(E + 'observations.parquet')
T = (o.kind == 'terrestrial').to_numpy()
la, lo, h = (o[k].to_numpy(float) for k in ('lat', 'lon', 'h_ell'))
f = RefbField.load(E + 'refb_levels.npz')
ZR = f.eval(la[T], lo[T], h[T] + 18)[0] / _gamma_h(la[T], h[T] + 18)

def gravity(m, idx):
    r = np.empty(len(idx)); t = T[idx]; ti = np.cumsum(T) - 1
    H = h[idx][t] - ZR[ti[idx][t]]
    r[t] = m.gravity(la[idx][t], lo[idx][t], m.station_height(la[idx][t], lo[idx][t], H), kind='anomaly', height='orthometric')*1e5
    r[~t] = m.gravity(la[idx][~t], lo[idx][~t], h[idx][~t], kind='disturbance')*1e5
    return r

if sys.argv[1] == 'check':       # does the recomputed thesis RTM reproduce the stored column?
    idx = np.arange(0, len(o), 997); t0 = time.time()
    r = gravity(model(False), idx)
    print('recomputed thesis RTM mGal std', r.std(), 'res std', o.res_mgal.to_numpy()[idx].std())
    pass
    print(f'{len(idx)} pts {time.time()-t0:.0f}s')
    sys.exit()

t0 = time.time(); idx = np.arange(len(o))
old = gravity(model(False), idx); print('old done', time.time()-t0, flush=True)
m = model(True); new = gravity(m, idx); print('new done', time.time()-t0, flush=True)
q = o.copy(); q['res_mgal'] = o.res_mgal + old - new; q['res'] = q.res_mgal*C.MGAL
np.save('rtm_old.npy', old); np.save('rtm_new.npy', new)
q.to_parquet('observations_185.parquet')
# restore term at GSVS17 stations and GPS/levelling marks
g = read_gsvs17(RAW + 'GSVS17_FieldData.xlsx')
gl, gn, GH = (g[k].to_numpy(float) for k in ('lat', 'lon', 'H_ortho'))
zs_new = m.zeta(gl, gn, m.station_height(gl, gn, GH), height='orthometric')
mo = model(False)
zs_old = mo.zeta(gl, gn, mo.station_height(gl, gn, GH), height='orthometric')
k = pd.read_csv('/mnt/project-files/katki_29aralik/pinn_yerel_ag/d2190/marks640.csv')
a, b, H = k.lat.to_numpy(), k.lon.to_numpy(), k.H.to_numpy()
mz_new = m.zeta(a, b, m.station_height(a, b, H), height='orthometric')
mz_old = mo.zeta(a, b, mo.station_height(a, b, H), height='orthometric')
np.savez('restore_185.npz', zs_new=zs_new, zs_old=zs_old, mz_new=mz_new, mz_old=mz_old)
rs = pd.read_parquet(E + 'gsvs17_rtm_zeta.parquet').zeta_rtm.to_numpy()
print('stored station zeta_rtm vs recomputed, max mm', 1000*np.abs(rs - zs_old).max())
ok = ~o.outlier.to_numpy()
for n, v in (('thesis', o.res_mgal.to_numpy()), ('consistent', q.res_mgal.to_numpy())):
    print(n, 'terr std %.2f air std %.2f' % (v[T & ok].std(), v[~T & ok].std()))
