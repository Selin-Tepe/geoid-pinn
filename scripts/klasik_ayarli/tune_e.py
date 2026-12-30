"""Denser source grids, accumulated in chunks to fit memory."""
import sys, gc, time
from pm import *
tr, va = split(0.1)
rng = np.random.default_rng(0)
pla, plo = rng.uniform(35, 40, 6000), rng.uniform(250, 258, 6000)
ph = rng.uniform(ground(np.column_stack([pla, plo])), 8000.0)
def normal(tr, S, sc, w_air, mu):
    gg = tr.grp.to_numpy(); G = int(gg.max())+1; terr = (tr.kind == 'terrestrial').to_numpy()
    m = len(S); n = m+1+G; N = np.zeros((n, n)); b = np.zeros(n); y = tr.res.to_numpy()
    w = np.where(terr, 1.0, w_air)
    for i in range(0, len(tr), 4000):
        d = tr.iloc[i:i+4000]; g = gg[i:i+4000]; tt = terr[i:i+4000]
        B = np.zeros((len(d), 1+G)); B[:, 0] = tt & (g == -1)
        for q in range(G): B[:, 1+q] = g == q
        A = np.hstack([amat(d, S, sc), B])*np.sqrt(w[i:i+4000])[:, None]
        N += A.T@A; b += A.T@(y[i:i+4000]*np.sqrt(w[i:i+4000]))
    md = np.trace(N[:m, :m])/m
    if mu:
        x = ecef(pla, plo, ph); S2 = (S*S).sum(1); PtP = np.zeros((m, m))
        for i in range(0, 6000, 1000):
            d2 = (x[i:i+1000]**2).sum(1)[:, None] + S2[None, :] - 2*x[i:i+1000]@S.T
            P = sc/np.sqrt(d2); PtP += P.T@P
        PtP *= mu*md/(np.trace(PtP)/m); N[:m, :m] += PtP; del PtP
    return N, b, md, m
def fit(spacing, depth, w_air, mu, lams):
    t0 = time.time(); S = sources(spacing, depth*1000.0); sc = (depth*1000.0)**2
    N, b, md, m = normal(tr, S, sc, w_air, mu); Av = amat(va, S, sc)
    class s: pass
    s.sc = sc
    out = []
    for lam in lams:
        M = N.copy(); M[np.arange(m), np.arange(m)] += lam*md; M[np.diag_indices_from(M)] += 1e-9*md
        c = cho_solve(cho_factor(M, overwrite_a=True, check_finite=False), b, check_finite=False); del M
        s.coef, s.off = c[:m]*sc, c[m:]
        rt, ra, score, _, _ = misfit(s, va, Av)
        r = dict(spacing=spacing, depth_km=depth, mu=mu, w_air=w_air, lam=lam, va_terr=rt, va_air=ra, score=score, n_src=m)
        out.append(r); print(r, f'{time.time()-t0:.0f}s', flush=True)
        pd.DataFrame([r]).to_csv('tune2190e.csv', mode='a', header=False, index=False)
    return out
if __name__ == '__main__':
    fit(float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), [float(a) for a in sys.argv[5:]])
