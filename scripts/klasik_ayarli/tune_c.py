from pm import *
import pm
tr, va = split(0.1)
rng = np.random.default_rng(0)
pla, plo = rng.uniform(35, 40, 6000), rng.uniform(250, 258, 6000)
ph = rng.uniform(ground(np.column_stack([pla, plo])), 8000.0); x = ecef(pla, plo, ph)
rows = []
def run(tag, spacing, depth, mus, wairs, lams):
    s = Solver(tr, depth*1000.0, spacing); Av = amat(va, s.S, s.sc); m = s.m
    Pm = np.empty((6000, m))
    for i in range(0, 6000, 500):
        d2 = (x[i:i+500]**2).sum(1)[:, None] + (s.S**2).sum(1)[None, :] - 2*x[i:i+500]@s.S.T
        Pm[i:i+500] = s.sc/np.sqrt(d2)
    PtP = Pm.T@Pm
    for mu in mus:
        for w_air in wairs:
            for lam in lams:
                N = s.parts['t'][0] + w_air*s.parts['a'][0]; b = s.parts['t'][1] + w_air*s.parts['a'][1]
                md = np.trace(N[:m, :m])/m
                if mu: N[:m, :m] += mu*md/(np.trace(PtP)/m)*PtP
                N[np.arange(m), np.arange(m)] += lam*md
                N[np.diag_indices_from(N)] += 1e-9*md
                c = cho_solve(cho_factor(N, overwrite_a=True, check_finite=False), b, check_finite=False)
                s.coef, s.off = c[:m]*s.sc, c[m:]
                rt, ra, sc, zt, za = misfit(s, va, Av)
                rows.append(dict(spacing=spacing, depth_km=depth, mu=mu, w_air=w_air, lam=lam, va_terr=rt, va_air=ra, score=sc))
                print(rows[-1], flush=True)
                pd.DataFrame(rows).to_csv(f'tune2190{tag}.csv', index=False)
run('c', 0.1, 8, (0.3, 1.0, 3.0), (30.0, 100.0), (0.003, 0.01, 0.03))
run('c', 0.1, 12, (1.0,), (30.0,), (0.003, 0.01, 0.03))
