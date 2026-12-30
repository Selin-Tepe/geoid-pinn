exec(open('tg.py').read())
todo = dict(e1080=[(0.05, 12, 10, 1.0, 0.01), (0.05, 12, 10, 0.3, 0.01), (0.05, 8, 10, 0.3, 0.1)],
            SGG=[(0.05, 5, 10, 0.3, 0.3), (0.05, 5, 30, 0.3, 0.3)], WHU=[(0.05, 5, 30, 0.3, 0.3)])
name = os.environ['DATA'].split('/')[1]; tr, _ = split(0)
def T_(S, coef, a, o_, hh):
    x = ecef(a, o_, hh)
    return np.concatenate([(1/np.sqrt((x[i:i+200]**2).sum(1)[:, None] + (S**2).sum(1)[None, :] - 2*x[i:i+200]@S.T))@coef for i in range(0, len(x), 200)])
M = pd.read_csv('/mnt/project-files/katki_29aralik/pinn_yerel_ag/d2190/marks640.csv'); M = M[M.use].reset_index(drop=True)
mla, mlo, mh = (M[k].to_numpy(float) for k in ('lat', 'lon', 'h')); mgam = C.normal_gravity_at_height(mla, mh); old = M.old194.to_numpy()
for k, (sp, dp, wa, mu, lam) in enumerate(todo[name]):
    s = Set(tr, sp, dp); coef, off = s.solve(wa, mu, lam); S = s.S; del s; gc.collect()
    c = T_(S, coef, la, lo, h)/gam; np.save(f'corr_{name}_{k}.npy', c)
    msg = f'{name} #{k} GSVS17 {std(c):.3f}'
    if name == 'e1080':
        cm = T_(S, coef, mla, mlo, mh)/mgam; np.save(f'marks_{name}_{k}.npy', cm)
        e = M.base_e1080.to_numpy() + M.sm.to_numpy() - M.N_obs.to_numpy() + cm
        msg += ' | marks 446 %.2f 194 %.2f all %.2f' % tuple(100*np.std(e[q], ddof=1) for q in (~old, old, np.ones(len(e), bool)))
    if k == 0:   # also a correction grid at 2200 m for the wavelength numbers
        LA, LO = np.meshgrid(np.arange(36.0, 39.001, 1/40), np.arange(251.5, 256.501, 1/40), indexing='ij')
        np.save(f'grid_{name}.npy', (T_(S, coef, LA.ravel(), LO.ravel(), np.full(LA.size, 2200.0))/9.8).reshape(LA.shape))
    print(msg, flush=True)
