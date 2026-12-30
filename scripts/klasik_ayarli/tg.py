"""Classical point masses for any reference model: DATA=data/<name>.  Reuses the normal matrices for all settings of one source set."""
import os, sys, gc, json, time
import numpy as np, pandas as pd
src = open('pm.py').read().replace("P = 'data/e6c4/'", "P = os.environ['DATA'] + '/'")
exec(src)
rng = np.random.default_rng(0)
pla, plo = rng.uniform(35, 40, 6000), rng.uniform(250, 258, 6000)
ph = rng.uniform(ground(np.column_stack([pla, plo])), 8000.0)
class Set:
    """Normal matrices of one (data split, spacing, depth)."""
    def __init__(self, d, spacing, depth, prior=True):
        self.S = sources(spacing, depth*1000.0); self.sc = (depth*1000.0)**2; m = self.m = len(self.S)
        gg = d.grp.to_numpy(); G = int(gg.max())+1; terr = (d.kind == 'terrestrial').to_numpy(); y = d.res.to_numpy()
        n = m+1+G; self.N = {k: np.zeros((n, n), order='F') for k in 'ta'}; self.b = {k: np.zeros(n) for k in 'ta'}
        for k, idx in (('t', np.flatnonzero(terr)), ('a', np.flatnonzero(~terr))):
            for i in range(0, len(idx), 4000):
                j = idx[i:i+4000]; dd = d.iloc[j]; g = gg[j]
                B = np.zeros((len(j), 1+G)); B[:, 0] = terr[j] & (g == -1)
                for q in range(G): B[:, 1+q] = g == q
                A = np.hstack([amat(dd, self.S, self.sc), B])
                self.N[k] += A.T@A; self.b[k] += A.T@y[j]
        self.P = None
        if prior:
            x = ecef(pla, plo, ph); S2 = (self.S*self.S).sum(1); P = np.zeros((m, m), np.float32)
            for i in range(0, 6000, 1000):
                A = (self.sc/np.sqrt((x[i:i+1000]**2).sum(1)[:, None] + S2[None, :] - 2*x[i:i+1000]@self.S.T)).astype(np.float32)
                P += A.T@A
            self.P = P
    def solve(self, w_air, mu, lam):
        m = self.m
        M = self.N['a']*w_air; M += self.N['t']; b = self.b['t'] + w_air*self.b['a']
        md = np.trace(M[:m, :m])/m
        if mu:
            f = mu*md/(float(np.trace(self.P, dtype=np.float64))/m)
            for i in range(0, m, 2000): M[:m, i:min(i+2000, m)] += f*self.P[:, i:min(i+2000, m)]
        M[np.arange(m), np.arange(m)] += lam*md; M[np.diag_indices_from(M)] += 1e-9*md
        c = cho_solve(cho_factor(M, overwrite_a=True, check_finite=False), b, check_finite=False); del M
        return c[:m]*self.sc, c[m:]
