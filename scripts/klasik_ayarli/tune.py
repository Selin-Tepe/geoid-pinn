"""Tune the classical point masses on the SAME withheld gravity as the local PINN (0.1 deg blocks, 20 %, seed 0).
No GSVS17 value is used in this script."""
from pm import *
import pm
tr, va = split(0.1)
rng = np.random.default_rng(0)
pla, plo = rng.uniform(35, 40, 6000), rng.uniform(250, 258, 6000)
ph = rng.uniform(ground(np.column_stack([pla, plo])), 8000.0)
rows = []
for depth in (3, 5, 8, 12, 20, 35):
    s = Solver(tr, depth*1000.0); Av = amat(va, s.S, s.sc); m = s.m
    Pm = np.empty((6000, m))
    x = ecef(pla, plo, ph)
    for i in range(0, 6000, 1000):
        d2 = (x[i:i+1000]**2).sum(1)[:, None] + (s.S**2).sum(1)[None, :] - 2*x[i:i+1000]@s.S.T
        Pm[i:i+1000] = s.sc/np.sqrt(d2)
    PtP = Pm.T@Pm
    base_parts = s.parts
    for mu in (0.0, 0.01, 0.1, 1.0):                # prior that keeps T small (counterpart of the PINN's w_T)
        for w_air in (1.0, 3.0, 10.0):
            for lam in (1e-3, 1e-2, 1e-1, 1.0, 10.0):
                N = base_parts['t'][0] + w_air*base_parts['a'][0]; b = base_parts['t'][1] + w_air*base_parts['a'][1]
                md = np.trace(N[:m, :m])/m
                if mu: N[:m, :m] += mu*md/(np.trace(PtP)/m)*PtP
                N[np.arange(m), np.arange(m)] += lam*md
                N[np.diag_indices_from(N)] += 1e-9*md
                c = cho_solve(cho_factor(N, overwrite_a=True, check_finite=False), b, check_finite=False)
                s.coef, s.off = c[:m]*s.sc, c[m:]
                rt, ra, sc, zt, za = misfit(s, va, Av)
                rows.append(dict(depth_km=depth, mu=mu, w_air=w_air, lam=lam, va_terr=rt, va_air=ra, score=sc))
        pd.DataFrame(rows).to_csv('tune2190.csv', index=False)
        b0 = min((r for r in rows if r['depth_km'] == depth and r['mu'] == mu), key=lambda r: r['score'])
        print(b0, flush=True)
d = pd.DataFrame(rows).sort_values('score'); print(d.head(12).to_string(index=False))
