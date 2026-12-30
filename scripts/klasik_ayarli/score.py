"""One-time GSVS17 and GPS/levelling scoring of the settings frozen in frozen.md. All gravity data."""
import sys, gc, time, json
from tune_e import *
tr, _ = split(0)
def full(spacing, depth, w_air, mu, lam):
    import tune_e
    S = sources(spacing, depth*1000.0); sc = (depth*1000.0)**2
    N, b, md, m = tune_e.normal(tr, S, sc, w_air, mu)
    N[np.arange(m), np.arange(m)] += lam*md; N[np.diag_indices_from(N)] += 1e-9*md
    c = cho_solve(cho_factor(N, overwrite_a=True, check_finite=False), b, check_finite=False)
    class s: pass
    s.S, s.coef, s.off = S, c[:m]*sc, c[m:]
    del N; gc.collect()
    return s
def T(s, a, o_, hh):
    x = ecef(a, o_, hh); out = []
    for i in range(0, len(x), 200):
        d2 = (x[i:i+200]**2).sum(1)[:, None] + (s.S**2).sum(1)[None, :] - 2*x[i:i+200]@s.S.T
        out.append((1/np.sqrt(d2))@s.coef)
    return np.concatenate(out)
M = pd.read_csv('/mnt/project-files/katki_29aralik/pinn_yerel_ag/d2190/marks640.csv'); M = M[M.use].reset_index(drop=True)
mla, mlo, mh, mN, msm, mbase = (M[k].to_numpy(float) for k in ('lat', 'lon', 'h', 'N_obs', 'sm', 'base_e6c4'))
mgam = C.normal_gravity_at_height(mla, mh); old = M.old194.to_numpy()
todo = dict(primary=(0.05, 5, 10, 0.3, 0.3), t_mu01_w10=(0.05, 5, 10, 0.1, 0.3), t_mu01_w30=(0.05, 5, 30, 0.1, 0.3),
            t_mu03_w30=(0.05, 5, 30, 0.3, 0.3), coarse01=(0.1, 8, 30, 1.0, 0.03))
for name in sys.argv[1:]:
    s = full(*todo[name])
    c = T(s, la, lo, h)/gam; np.save(f'corr_{name}.npy', c)
    cm = T(s, mla, mlo, mh)/mgam; np.save(f'marks_{name}.npy', cm)
    e = mbase + msm - mN + cm
    print(name, 'GSVS17 %.3f' % std(c), '| marks 446 %.2f 194 %.2f all %.2f' % tuple(100*np.std(e[k], ddof=1) for k in (~old, old, np.ones(len(e), bool))),
          '| baseline marks', ' '.join('%.2f' % (100*np.std((mbase+msm-mN)[k], ddof=1)) for k in (~old, old, np.ones(len(e), bool))), flush=True)
