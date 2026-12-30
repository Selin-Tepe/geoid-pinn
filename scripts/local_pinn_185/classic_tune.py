"""Classical point-mass tuning with the same held-out score as the networks (splits 0, 1). No GSVS17 observations."""
import json, numpy as np, time
from common import *
from classic import predict_g
from pinngeoid import rbf
from scipy.interpolate import RegularGridInterpolator
Z = json.load(open('zero.json'))
z = np.load(ROOT/'data/processed/e1080/dem_ceiling.npz'); f = RegularGridInterpolator((z['lat'], z['lon']), z['z'], bounds_error=False, fill_value=None)
def normal(tr, depth, w_air, spacing=0.1):
    x = rbf.ecef(tr.lat.to_numpy(), tr.lon.to_numpy(), tr.h_ell.to_numpy()); terr = (tr.kind == 'terrestrial').to_numpy()
    src = rbf.source_grid((35.0, 40.0), (250.0, 258.0), spacing, 0.3, depth, lambda la, lo: f(np.column_stack([la, lo]))); m = len(src)
    gg = tr.grp.to_numpy(); G = int(gg.max()) + 1; cols = 1 + G; y = tr.res.to_numpy()
    N = np.zeros((m+cols, m+cols)); b = np.zeros(m+cols)
    for i in range(0, len(tr), 4000):
        k = np.arange(i, min(i+4000, len(tr))); A = np.zeros((len(k), m+cols), np.float32)
        for j in range(0, len(k), 500):
            s = k[j:j+500]; A[j:j+500, :m] = rbf.gravity_matrix(x[s], src, terr[s])*depth**2
        A[:, m] = terr[k] & (gg[k] == -1)
        for q in range(G): A[:, m+1+q] = gg[k] == q
        w = np.where(terr[k], 1.0, w_air).astype(np.float32); A *= np.sqrt(w)[:, None]
        N += A.T @ A; b += A.T @ (np.sqrt(w)*y[k].astype(np.float32))
    return src, m, N, b
def solve(src, m, N, b, depth, lam):
    md = np.trace(N[:m, :m])/m; M = N.copy(); M[np.arange(m), np.arange(m)] += lam*md; M[np.diag_indices_from(M)] += 1e-8*md
    c = np.linalg.solve(M, b); return src, c[:m]*depth**2, c[m:]
if __name__ == '__main__':
    import sys
    DEPTHS = [float(a) for a in sys.argv[1].split(',')]; WAIRS = [float(a) for a in sys.argv[2].split(',')]
    sp = {s: real_split(0.1, s) for s in (0, 1)}
    for depth in DEPTHS:
        for w_air in WAIRS:
            rows = {}
            for s, (tr, va) in sp.items():
                t0 = time.time(); src, m, N, b = normal(tr, depth, w_air)
                for lam in (0.01, 0.03, 0.1, 0.3, 1.0, 3.0):
                    _, coef, off = solve(src, m, N, b, depth, lam)
                    res = (va.res.to_numpy() - predict_g(src, coef, off, va))/1e-5; t = (va.kind == 'terrestrial').to_numpy()
                    a, c = float(np.sqrt(np.mean(res[t]**2))), float(np.sqrt(np.mean(res[~t]**2)))
                    rows.setdefault(lam, []).append((0.5*(a/Z[str(s)][0] + c/Z[str(s)][1]), a, c))
            for lam, v in rows.items():
                mv = np.mean(v, 0)
                print(json.dumps(dict(depth=depth, w_air=w_air, lam=lam, score=mv[0], va_t=mv[1], va_a=mv[2])), flush=True)
