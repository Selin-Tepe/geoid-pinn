"""Independent point-mass least-squares solver for checking the thesis' classical comparison."""
import sys, time, json
import numpy as np, pandas as pd
from scipy.linalg import cho_factor, cho_solve
from scipy.interpolate import RegularGridInterpolator
sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parents[2] / 'src'))
from pinngeoid import coords, conventions as C
from pinngeoid.residuals import RefbField
from pinngeoid.splits import cell_average, spatial_block_split
from pinngeoid.io.gsvs import read_gsvs17
P = 'data/e6c4/'
o = pd.read_parquet(P+'observations.parquet'); o = o[~o.outlier].reset_index(drop=True)
dem = np.load(P+'dem_ceiling.npz')
ground = RegularGridInterpolator((dem['lat'], dem['lon']), dem['z'], bounds_error=False, fill_value=None)
def ecef(la, lo, h): return np.column_stack(coords.geodetic_to_ecef(np.asarray(la, float), np.asarray(lo, float), np.asarray(h, float)))
def sources(spacing, depth):
    la = np.arange(34.7, 40.3+1e-9, spacing); lo = np.arange(249.7, 258.3+1e-9, spacing)
    la, lo = (v.ravel() for v in np.meshgrid(la, lo, indexing='ij'))
    return ecef(la, lo, ground(np.column_stack([la, lo])) - depth)
def split(block):
    if not block: return cell_average(o, 0.05).reset_index(drop=True), None
    tr, va = spatial_block_split(o, block, 0.2, 0)
    return cell_average(tr, 0.05).reset_index(drop=True), cell_average(va, 0.05).reset_index(drop=True)

def amat(d, S, scale):
    """rows: -dT/dr (disturbance), or -dT/dr - 2T/r (terrestrial anomaly)"""
    x = ecef(d.lat, d.lon, d.h_ell); terr = (d.kind == 'terrestrial').to_numpy()
    A = np.empty((len(x), len(S)), np.float64)
    S2 = (S*S).sum(1)
    for i in range(0, len(x), 2000):
        xi = x[i:i+2000]; r = np.linalg.norm(xi, axis=1); u = xi/r[:, None]
        d2 = (xi*xi).sum(1)[:, None] + S2[None, :] - 2*xi@S.T
        inv = 1/np.sqrt(d2)
        radial = r[:, None] - u@S.T            # (x - s).u
        A[i:i+2000] = (radial*inv**3 - (terr[i:i+2000]*2/r)[:, None]*inv)*scale
    return A

class Solver:
    def __init__(self, tr, depth=5000.0, spacing=0.1, verbose=False):
        self.S = sources(spacing, depth); self.sc = depth**2; m = self.m = len(self.S)
        gg = tr.grp.to_numpy(); G = self.G = int(gg.max())+1; terr = (tr.kind == 'terrestrial').to_numpy()
        B = np.zeros((len(tr), 1+G))
        B[:, 0] = terr & (gg == -1)
        for q in range(G): B[:, 1+q] = gg == q
        A = np.hstack([amat(tr, self.S, self.sc), B]); y = tr.res.to_numpy()
        self.parts = {}
        for k, mask in (('t', terr), ('a', ~terr)):
            Ak = A[mask]; self.parts[k] = (Ak.T@Ak, Ak.T@y[mask])
    def solve(self, w_air=10.0, lam=0.1):
        m = self.m
        N = self.parts['t'][0] + w_air*self.parts['a'][0]; b = self.parts['t'][1] + w_air*self.parts['a'][1]
        md = np.trace(N[:m, :m])/m
        N[np.arange(m), np.arange(m)] += lam*md
        N[np.diag_indices_from(N)] += 1e-9*md
        c = cho_solve(cho_factor(N, overwrite_a=True, check_finite=False), b, check_finite=False)
        self.coef, self.off = c[:m]*self.sc, c[m:]
        return self
    def T(self, la, lo, h):
        x = ecef(la, lo, h); out = []
        for i in range(0, len(x), 2000):
            d = x[i:i+2000, None, :] - self.S[None, :, :]
            out.append((1/np.sqrt((d*d).sum(2)))@self.coef)
        return np.concatenate(out)

def misfit(s, va, A):
    gg = va.grp.to_numpy(); terr = (va.kind == 'terrestrial').to_numpy()
    offv = np.where(gg >= 0, s.off[np.clip(gg+1, 0, len(s.off)-1)], s.off[0])
    pred = A@(s.coef/s.sc) + np.where(terr, offv, 0.0)
    r = (va.res.to_numpy()-pred)/1e-5; z = va.res.to_numpy()/1e-5
    rt, ra = np.sqrt(np.mean(r[terr]**2)), np.sqrt(np.mean(r[~terr]**2))
    zt, za = np.sqrt(np.mean(z[terr]**2)), np.sqrt(np.mean(z[~terr]**2))
    return float(rt), float(ra), float(0.5*(rt/zt + ra/za)), float(zt), float(za)

# --- GSVS17 restore (used only for scoring) ---
g = read_gsvs17('data/raw/GSVS17_FieldData.xlsx')
la, lo, h, ob = (g[k].to_numpy(float) for k in ('lat', 'lon', 'h_ell', 'zeta_obs'))
rz = pd.read_parquet(P+'gsvs17_rtm_zeta.parquet'); assert np.allclose(rz.lat, la)
base = RefbField.load(P+'refb_levels.npz').zeta(la, lo, h) + rz.zeta_rtm.to_numpy()
gam = C.normal_gravity_at_height(la, h)
def corr(s): return s.T(la, lo, h)/gam
def std(c): return float(100*np.std(base + c - ob, ddof=1))
