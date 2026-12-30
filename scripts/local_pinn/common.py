"""Shared data for the degree-1080 experiment. GSVS17 observations are NEVER read here (positions only)."""
import sys
from pathlib import Path
import os
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / 'src'))
from pinngeoid import conventions as C, coords                      # noqa
from pinngeoid.residuals import RefbField                           # noqa
from pinngeoid.splits import cell_average, spatial_block_split      # noqa
from pinngeoid.io.gsvs import read_gsvs17                           # noqa

LAT0, LON0, H0 = 37.5, 254.0, 2200.0
PROC = os.environ.get('PROC', 'e1080')


class _Lazy1080:
    """EIGEN-6C4 degree-1080 field, loaded on first use (the degree-2190 main result does not need it)."""
    _f = None

    def __getattr__(self, name):
        if _Lazy1080._f is None:
            _Lazy1080._f = RefbField.load(ROOT / 'data/processed/e1080/refb_levels.npz')
        return getattr(_Lazy1080._f, name)


F1080 = _Lazy1080()


def dem_ceiling():
    """Terrain ceiling written by prepare.py (the same for every processed set)."""
    for name in (PROC, 'e6c4', 'e1080'):
        p = ROOT / f'data/processed/{name}/dem_ceiling.npz'
        if p.exists():
            return np.load(p)
    raise FileNotFoundError('dem_ceiling.npz not found; run scripts/prepare.py first')

def raw_obs():
    o = pd.read_parquet(ROOT / f'data/processed/{PROC}/observations.parquet')
    return o[~o.outlier].reset_index(drop=True)

def real_split(block=0.0, seed=0):
    """(train, val) cell averages. block=0 -> all data, val=None."""
    o = raw_obs()
    if not block:
        return cell_average(o, 0.05), None
    tr, va = spatial_block_split(o, block, 0.2, seed)
    return cell_average(tr, 0.05), cell_average(va, 0.05)

_c = np.array(coords.geodetic_to_ecef(LAT0, LON0, H0), float)
def _rot():
    la, lo = np.radians(LAT0), np.radians(LON0)
    return np.array([[-np.sin(lo), np.cos(lo), 0],
                     [-np.sin(la)*np.cos(lo), -np.sin(la)*np.sin(lo), np.cos(la)],
                     [np.cos(la)*np.cos(lo), np.cos(la)*np.sin(lo), np.sin(la)]])
R = _rot()

def enu(lat, lon, h):
    """Rigid rotation of ECEF about the region centre: (p [N,3] m, radial unit vector in the same frame, r)."""
    x = np.column_stack(coords.geodetic_to_ecef(np.asarray(lat, float), np.asarray(lon, float), np.asarray(h, float)))
    r = np.linalg.norm(x, axis=1)
    return (x - _c) @ R.T, (x / r[:, None]) @ R.T, r

def stations():
    """GSVS17 station positions ONLY (lat, lon, h_ell)."""
    g = read_gsvs17(ROOT / 'data/raw/GSVS17_FieldData.xlsx')[['lat', 'lon', 'h_ell']]
    return g.lat.to_numpy(), g.lon.to_numpy(), g.h_ell.to_numpy()

def area_points(n=4000, seed=5, h=H0):
    rng = np.random.default_rng(seed)
    return rng.uniform(36.0, 39.0, n), rng.uniform(251.5, 256.5, n), np.full(n, h)

def band_truth(lat, lon, h):
    """Synthetic truth: EIGEN-6C4 degrees 1081..2190 as (T, dT/dr)."""
    f = RefbField.load(ROOT / 'data/processed/e6c4/refb_levels.npz') if not hasattr(band_truth, 'f') else band_truth.f
    band_truth.f = f
    lon = np.mod(np.asarray(lon, float), 360.0)
    T2, d2 = f.eval(lat, lon, h); T1, d1 = F1080.eval(lat, lon, h)
    return T2 - T1, d2 - d1

def synthetic(tr, va, seed=0, noise_t=2.5, noise_a=2.0, off=1.5):
    """Replace observed residuals by truth + white noise + one offset per terrestrial survey group."""
    rng = np.random.default_rng(100 + seed)
    offs = rng.normal(0, off, 80)
    out = []
    for d in (tr, va):
        if d is None:
            out.append(None); continue
        d = d.copy()
        T, dT = band_truth(d.lat, d.lon, d.h_ell)
        _, _, r = enu(d.lat, d.lon, d.h_ell)
        terr = (d.kind == 'terrestrial').to_numpy()
        g = np.where(terr, -dT - 2*T/r, -dT) / C.MGAL
        g = g + rng.normal(0, 1, len(d)) * np.where(terr, noise_t, noise_a)
        g = g + np.where(terr, offs[np.clip(d.grp.to_numpy() + 1, 0, 79)], 0.0)
        d['res_mgal'] = g; d['res'] = g * C.MGAL
        out.append(d)
    return out

# ---- degree-2190 synthetic worlds (same recipe as gravite_deneyi/kod/synth.py: flat-earth harmonic random field) ----
_DX, _NG, _Z0 = 2.0, 512, 2000.0                       # km, cells, m
_ZL = np.arange(0.5, 8.51, 0.5)*1000
_KXD, _KYD = 111.2*np.cos(np.radians(37.5)), 111.2
_kx = 2*np.pi*np.fft.rfftfreq(_NG, _DX*1000); _ky = 2*np.pi*np.fft.fftfreq(_NG, _DX*1000)
_K = np.hypot(_ky[:, None], _kx[None, :]); _LAM = 2*np.pi/np.maximum(_K, 1e-12)/1000.0

def _band(rng, lo, hi):
    W = np.fft.rfft2(rng.standard_normal((_NG, _NG)))
    return W*np.where((_LAM >= lo) & (_LAM <= hi), 1.0/np.maximum(_K, 1e-12), 0.0)

def truth2190(scen, seed=0):
    """Spectrum of dg at 2 km [m/s^2]. KISA: 10-100 km, 3 mGal. KARISIK: + 100-400 km, 2 cm of zeta. BOS: nothing."""
    rng = np.random.default_rng(1000*('KISA', 'KARISIK', 'BOS').index(scen) + seed)
    G = np.zeros((_NG, _NG//2+1), complex)
    if scen != 'BOS':
        s = _band(rng, 10, 100); G += s*3e-5/np.fft.irfft2(s, s=(_NG, _NG)).std()
    if scen == 'KARISIK':
        L = _band(rng, 100, 400); z = np.where(_K > 0, L/(9.796*np.maximum(_K, 1e-12)), 0)
        G += L*0.02/np.fft.irfft2(z, s=(_NG, _NG)).std()
    return G

def sample2190(G, lat, lon, h, kind):
    from scipy.ndimage import map_coordinates
    S = G if kind == 'dg' else np.where(_K > 0, G/np.maximum(_K, 1e-12), 0)
    stack = np.stack([np.fft.irfft2(S*np.exp(-_K*(z-_Z0)), s=(_NG, _NG)) for z in _ZL])
    ix = (np.mod(lon, 360)*_KXD - (254.0*_KXD - _NG*_DX/2))/_DX; iy = (np.asarray(lat)*_KYD - (37.5*_KYD - _NG*_DX/2))/_DX
    iz = np.interp(h, _ZL, np.arange(len(_ZL)))
    return map_coordinates(stack, [iz, np.asarray(iy), np.asarray(ix)], order=1, mode='nearest')

def synthetic2190(tr, va, scen, seed=0, noise_t=1.6, noise_a=1.0, off=1.2):
    G = truth2190(scen, seed); rng = np.random.default_rng(100+seed); offs = rng.normal(0, off, 80); out = []
    for d in (tr, va):
        if d is None:
            out.append(None); continue
        d = d.copy(); _, _, r = enu(d.lat, d.lon, d.h_ell)
        terr = (d.kind == 'terrestrial').to_numpy()
        la, lo, h = d.lat.to_numpy(), d.lon.to_numpy(), d.h_ell.to_numpy()
        g = sample2190(G, la, lo, h, 'dg'); T = sample2190(G, la, lo, h, 'T')
        g = np.where(terr, g - 2*T/r, g)/C.MGAL
        g = g + rng.normal(0, 1, len(d))*np.where(terr, noise_t, noise_a)
        g = g + np.where(terr, offs[np.clip(d.grp.to_numpy()+1, 0, 79)], 0.0)
        d['res_mgal'] = g; d['res'] = g*C.MGAL; out.append(d)
    return out + [G]
