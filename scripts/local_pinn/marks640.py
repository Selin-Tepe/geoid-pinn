import sys; sys.path.insert(0, '/home/user/geoid-pinn/src')
import numpy as np, pandas as pd
from pinngeoid import coords, geoid as G
from pinngeoid.residuals import RefbField
from pinngeoid.rtm import RtmConfig, RtmModel
from pinngeoid.io.gravity import read_terrestrial
B = '/home/user/bitirme/data/'
def h_igs(lat, lon, h):
    X = np.column_stack(coords.geodetic_to_ecef(lat, lon, h))
    T = np.array([0.99343, -1.90331, -0.52655]); mas = np.pi/180/3600/1000; rx, ry, rz = np.array([25.91467, 9.42645, 11.59935])*mas; s = 1.71504e-9
    R = np.array([[1+s, rz, -ry], [-rz, 1+s, rx], [ry, -rx, 1+s]]); Y = np.linalg.solve(R, (X-T).T).T
    a = 6378137.0; f = 1/298.257222101; e2 = f*(2-f); p = np.hypot(Y[:, 0], Y[:, 1]); phi = np.arctan2(Y[:, 2], p*(1-e2))
    for _ in range(6):
        N = a/np.sqrt(1-e2*np.sin(phi)**2); hh = p/np.cos(phi)-N; phi = np.arctan2(Y[:, 2], p*(1-e2*N/(N+hh)))
    return hh
rec = pd.read_csv('/home/user/geoid-pinn/outputs/duyarlilik/gpsbm_marks_FINALea6c4.csv')
g = pd.ExcelFile('dl/g18.xlsx').parse('Sheet1'); g['lat'] = g.NAD83_2011_Latitude; g['lon'] = g.NAD83_2011_Longitude % 360
box = g[g.lat.between(35, 40) & g.lon.between(250, 258)].reset_index(drop=True)
box['h'] = h_igs(box.lat.to_numpy(), box.lon.to_numpy(), box.NAD83_2011_Height.to_numpy())
c = box.merge(rec[['pid', 'h_ell']], left_on='PID', right_on='pid'); off = float(np.median(c.h_ell-c.h))
new = box[~box.PID.isin(rec.pid)].copy(); new['h'] += off
T = pd.concat([pd.DataFrame(dict(pid=rec.pid, lat=rec.lat, lon=rec.lon % 360, h=rec.h_ell, H=rec.h_ell-rec.N_obs, N_obs=rec.N_obs, src='colorado')),
               pd.DataFrame(dict(pid=new.PID, lat=new.lat, lon=new.lon, h=new.h, H=new.OrthometricHeight, N_obs=new.h-new.OrthometricHeight, src='ngs_ek'))], ignore_index=True)
la, lo, h, H = (T[k].to_numpy(float) for k in ('lat', 'lon', 'h', 'H'))
for tag, proc, win in (('e6c4', 'e6c4', 7.5), ('e1080', 'e1080', 10)):
    field = RefbField.load(B + f'processed/{proc}/refb_levels.npz'); rtm = RtmModel.from_dem(B + 'raw/Colorado_dem.grd', RtmConfig(rho=2400, ref_window_arcmin=win))
    T[f'base_{tag}'] = field.zeta(la, lo, h) + rtm.zeta(la, lo, rtm.station_height(la, lo, H), height='orthometric')
t = read_terrestrial(B + 'raw/Colorado_gravity_data.dat'); z = np.load('/home/user/geoid-pinn/results/eksik_analizler/PINN_FINAL_EA_s0_grid.npz'); glat, glon = z['lat'], z['lon'] % 360
Dg = G.bouguer_grid(t.lat.to_numpy(float), np.mod(t.lon.to_numpy(float), 360), G.bouguer_anomaly(t.lat, t.h_ortho, t.g_mgal), glat, glon)
T['sm'] = G.separation(la, h-T.N_obs.to_numpy(), G.interp(glat, glon, Dg, la, lo))
r = (T.base_e6c4 + T.sm - T.N_obs).to_numpy(); mad = 1.4826*np.nanmedian(np.abs(r-np.nanmedian(r))); T['use'] = np.abs(r-np.nanmedian(r)) <= 5*mad
m194 = pd.read_csv('marks.csv'); T['old194'] = T.pid.isin(m194.pid)
T.to_csv('marks640.csv', index=False)
print('nokta', len(T), 'kullanilan', int(T.use.sum()), 'yeni', int((T.use & ~T.old194).sum()), 'eski', int((T.use & T.old194).sum()), 'sabit', round(off, 4))
