"""Classical point-mass + survey-offset solution (the thesis comparison, depth 5 km) on the same splits/worlds."""
import sys, json
import numpy as np
from common import *
from pinngeoid import rbf

def solve(tr, depth=5000.0, w_air=10.0, lam=0.1, spacing=0.1):
    x = rbf.ecef(tr.lat.to_numpy(), tr.lon.to_numpy(), tr.h_ell.to_numpy()); terr = (tr.kind == 'terrestrial').to_numpy()
    z = np.load(ROOT/'data/processed/e1080/dem_ceiling.npz')
    from scipy.interpolate import RegularGridInterpolator
    f = RegularGridInterpolator((z['lat'], z['lon']), z['z'], bounds_error=False, fill_value=None)
    src = rbf.source_grid((35.0, 40.0), (250.0, 258.0), spacing, 0.3, depth, lambda la, lo: f(np.column_stack([la, lo]))); m = len(src)
    gg = tr.grp.to_numpy(); G = int(gg.max()) + 1; cols = 1 + G; y = tr.res.to_numpy()
    N = np.zeros((m+cols, m+cols), np.float64); b = np.zeros(m+cols)
    for i in range(0, len(tr), 2000):
        k = np.arange(i, min(i+2000, len(tr)))
        A = np.zeros((len(k), m+cols), np.float32)
        for j in range(0, len(k), 500):
            s = k[j:j+500]; A[j:j+500, :m] = rbf.gravity_matrix(x[s], src, terr[s])*depth**2
        A[:, m] = terr[k] & (gg[k] == -1)
        for q in range(G): A[:, m+1+q] = gg[k] == q
        w = np.where(terr[k], 1.0, w_air).astype(np.float32)
        Aw = A*np.sqrt(w)[:, None]
        N += Aw.T @ Aw; b += Aw.T @ (np.sqrt(w)*y[k].astype(np.float32))
    md = np.trace(N[:m, :m])/m
    N[np.arange(m), np.arange(m)] += lam*md
    c = np.linalg.solve(N + 1e-8*np.eye(len(N))*md, b)
    return src, c[:m]*depth**2, c[m:]

def predict_g(src, coef, off, d):
    x = rbf.ecef(d.lat.to_numpy(), d.lon.to_numpy(), d.h_ell.to_numpy()); terr = (d.kind == 'terrestrial').to_numpy()
    g = np.concatenate([rbf.gravity_matrix(x[i:i+1000], src, terr[i:i+1000]) @ coef for i in range(0, len(x), 1000)])
    gg = d.grp.to_numpy(); o = np.where(gg >= 0, off[np.clip(gg+1, 0, len(off)-1)], off[0])
    return g + np.where(terr, o, 0.0)

def T_at(src, coef, lat, lon, h):
    x = rbf.ecef(lat, lon, h)
    return np.concatenate([rbf.potential_matrix(x[i:i+1000], src) @ coef for i in range(0, len(x), 1000)])

if __name__ == '__main__':
    for world, block in [('syn', 0), ('real', 0.1), ('real', 0.25), ('syn', 0.1)]:
        tr, va = real_split(block)
        if world == 'syn': tr, va = synthetic(tr, va)
        src, coef, off = solve(tr)
        r = dict(world=world, block=block)
        for name, d in (('tr', tr.sample(6000, random_state=0)), ('va', va)):
            if d is None: continue
            res = (d.res.to_numpy() - predict_g(src, coef, off, d))/1e-5; t = (d.kind == 'terrestrial').to_numpy()
            r[name+'_t'] = float(np.sqrt(np.mean(res[t]**2))); r[name+'_a'] = float(np.sqrt(np.mean(res[~t]**2)))
            if name == 'va':
                z = d.res.to_numpy()/1e-5; r['zero_va_t'] = float(np.sqrt(np.mean(z[t]**2))); r['zero_va_a'] = float(np.sqrt(np.mean(z[~t]**2)))
        if world == 'syn':
            for nm, (la, lo, hh) in (('z_st', stations()), ('z_ar', area_points(3000))):
                e = (T_at(src, coef, la, lo, hh) - band_truth(la, lo, hh)[0])/C.normal_gravity_at_height(la, hh)
                r[nm] = float(100*np.std(e, ddof=1)); r['zero_'+nm] = float(100*np.std(band_truth(la, lo, hh)[0]/C.normal_gravity_at_height(la, hh), ddof=1))
        print(json.dumps(r), flush=True)
        if block == 0: np.savez('classic_syn.npz', coef=coef)
