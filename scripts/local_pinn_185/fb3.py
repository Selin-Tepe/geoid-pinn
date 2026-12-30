"""Finite-basis PINN: overlapping local tanh networks blended with C2 partition-of-unity windows.
Soft Laplace penalty as in the thesis PINN; value, gradient and Laplacian are propagated analytically."""
import math, time
import numpy as np, torch
from common import *

torch.set_num_threads(1); torch.set_flush_denormal(True)

class FB:
    def __init__(self, H=60e3, width=32, omega=4.0, seed=0, ext=(-390e3, 390e3, -310e3, 310e3), chunk=None, out_scale=1.0):
        chunk = chunk or (64 if H >= 45e3 else 32)
        g = torch.Generator().manual_seed(seed)
        self.H, self.K, self.out_scale = float(H), chunk, out_scale
        self.e0, self.n0 = ext[0], ext[2]
        self.ne = int(math.ceil((ext[1]-ext[0])/H)) + 1
        self.nn = int(math.ceil((ext[3]-ext[2])/H)) + 1
        S = self.S = self.ne*self.nn
        ei = self.e0 + H*torch.arange(self.ne, dtype=torch.float32); nj = self.n0 + H*torch.arange(self.nn, dtype=torch.float32)
        E, N = torch.meshgrid(ei, nj, indexing='ij')
        self.c = torch.stack([E.ravel(), N.ravel(), -(E.ravel()**2+N.ravel()**2)/(2*6.378e6)], 1)
        u = lambda *s: (torch.rand(*s, generator=g)*2-1)
        self.p = [torch.randn(S, 3, width, generator=g)*omega, u(S, 1, width)*math.pi,
                  u(S, width, width)*math.sqrt(6/(2*width)), torch.zeros(S, 1, width),
                  torch.zeros(S, width, 1)]                      # zero output layer: T = 0 at the start
        for q in self.p: q.requires_grad_(True)

    def prepare(self, p):
        """Index structure for points p [N,3] (global rotated frame): which subdomains, window values."""
        H = self.H
        fe = (p[:, 0]-self.e0)/H; fn = (p[:, 1]-self.n0)/H
        ie = fe.floor().long().clamp(0, self.ne-2); jn = fn.floor().long().clamp(0, self.nn-2)
        def win(t):   # t = distance to node in units of H, |t|<=1
            a = t.abs().clamp(max=1.0); sg = torch.sign(t)
            w = 1 - a**3*(10-15*a+6*a*a); d = -sg*30*a*a*(1-a)**2; dd = -60*a*(1-a)*(1-2*a)
            return w, d/H, dd/H**2
        sid, W, dWe, dWn, lW = [], [], [], [], []
        for di in (0, 1):
            we, de, dde = win(fe - ie - di)
            for dj in (0, 1):
                wn, dn, ddn = win(fn - jn - dj)
                sid.append((ie+di)*self.nn + (jn+dj)); W.append(we*wn); dWe.append(de*wn); dWn.append(we*dn); lW.append(dde*wn + we*ddn)
        sid = torch.cat(sid); N = len(p)
        X = (p.repeat(4, 1) - self.c[sid])/H
        order = torch.argsort(sid, stable=True)
        cnt = torch.bincount(sid, minlength=self.S)
        start = torch.cumsum(cnt, 0) - cnt
        nch = (cnt + self.K - 1)//self.K
        chst = torch.cumsum(nch, 0) - nch
        ssort = sid[order]
        rank = torch.arange(4*N) - start[ssort]
        slot = torch.empty(4*N, dtype=torch.long)
        slot[order] = (chst[ssort] + rank//self.K)*self.K + rank % self.K
        nc = int(nch.sum())
        chunk_s = torch.repeat_interleave(torch.arange(self.S), nch)
        Xp = torch.zeros(nc*self.K, 3, dtype=X.dtype); Xp[slot] = X
        return dict(N=N, X=Xp.view(nc, self.K, 3), s=chunk_s, slot=slot, W=torch.stack(W), dWe=torch.stack(dWe), dWn=torch.stack(dWn), lW=torch.stack(lW))

    def __call__(self, pr, lap=True):
        """T [N], grad T [N,3], Laplacian [N] (None if lap=False)."""
        W1, b1, W2, b2, W3 = [q.index_select(0, pr['s']) for q in self.p]
        X = pr['X']; K = self.K; nc, _, h = W1.shape[0], None, W1.shape[2]
        z = torch.bmm(X, W1) + b1
        v = torch.sin(z); c = torch.cos(z)
        parts = [v] + [c*W1[:, i:i+1, :] for i in range(3)]
        if lap:
            parts.append(-v*(W1*W1).sum(1, keepdim=True))
        Z = torch.bmm(torch.cat(parts, 1), W2)
        m = 5 if lap else 4
        Z = Z.view(nc, m, K, h)
        t = torch.tanh(Z[:, 0] + b2); d = 1 - t*t
        J = [d*Z[:, i] for i in (1, 2, 3)]
        out = [t] + J
        if lap:
            L = d*Z[:, 4] - 2*t*d*(Z[:, 1]**2 + Z[:, 2]**2 + Z[:, 3]**2)
            out.append(L)
        O = torch.bmm(torch.cat(out, 1), W3).view(nc, m, K).transpose(1, 2).reshape(-1, m)
        O = O.index_select(0, pr['slot']).view(4, pr['N'], m)*self.out_scale
        N, H = O[..., 0], self.H
        W_, de, dn = pr['W'], pr['dWe'], pr['dWn']
        T = (W_*N).sum(0)
        G = torch.stack([(W_*O[..., 1]/H + de*N).sum(0), (W_*O[..., 2]/H + dn*N).sum(0), (W_*O[..., 3]/H).sum(0)], 1)
        Lp = None
        if lap:
            Lp = (pr['lW']*N + 2*(de*O[..., 1] + dn*O[..., 2])/H + W_*O[..., 4]/H**2).sum(0)
        return T, G, Lp

    def T_np(self, p, chunk=20000):
        out = []
        with torch.no_grad():
            for i in range(0, len(p), chunk):
                out.append(self(self.prepare(p[i:i+chunk]), lap=False)[0])
        return torch.cat(out).numpy()

def tensors(df):
    p, rh, r = enu(df.lat, df.lon, df.h_ell)
    t = lambda a: torch.tensor(np.asarray(a), dtype=torch.float32)
    return dict(p=t(p), rh=t(rh), r=t(r), y=t(df.res.to_numpy()), terr=torch.tensor((df.kind == 'terrestrial').to_numpy()),
                gi=torch.tensor(np.clip(df.grp.to_numpy()+1, 0, None)))

def predict_g(m, d, idx):
    T, G, _ = m(m.prepare(d['p'][idx]), lap=False)
    dist = -(G*d['rh'][idx]).sum(1)
    return torch.where(d['terr'][idx], dist - 2*T/d['r'][idx], dist), T

def resid(m, d, off):
    res = []
    with torch.no_grad():
        for i in range(0, len(d['y']), 20000):
            idx = torch.arange(i, min(i+20000, len(d['y'])))
            g, _ = predict_g(m, d, idx)
            g = g + torch.where(d['terr'][idx], off[d['gi'][idx]], torch.zeros(len(idx)))
            res.append(d['y'][idx]-g)
    r = torch.cat(res).numpy()/1e-5
    t = d['terr'].numpy()
    return r[t], r[~t]

def terrain_floor():
    z = np.load(ROOT/'data/processed/e1080/dem_ceiling.npz')
    from scipy.interpolate import RegularGridInterpolator
    f = RegularGridInterpolator((z['lat'], z['lon']), z['z'], bounds_error=False, fill_value=None)
    return lambda lat, lon: f(np.column_stack([lat, lon]))

def colloc_pool(n, seed):
    rng = np.random.default_rng(seed)
    lat = rng.uniform(35, 40, n); lon = rng.uniform(250, 258, n)
    lo = terrain_floor()(lat, lon); h = rng.uniform(lo, 8000.0)
    return torch.tensor(enu(lat, lon, h)[0], dtype=torch.float32)

class SOAP:
    """SOAP (Vyas et al. 2024): Adam in the eigenbasis of Shampoo preconditioners. Leading dim = subdomain."""
    def __init__(self, params, lr, betas=(0.95, 0.95), eps=1e-8, every=10):
        self.p, self.lr, self.b, self.eps, self.every, self.k = params, lr, betas, eps, every, 0
        self.param_groups = [dict(lr=lr)]
        self.st = [None]*len(params)
    def zero_grad(self, set_to_none=True):
        for p in self.p: p.grad = None
    @torch.no_grad()
    def step(self):
        b1, b2 = self.b; self.k += 1; lr = self.param_groups[0]['lr']
        for i, p in enumerate(self.p):
            G = p.grad
            if self.st[i] is None:
                S, a, b = G.shape
                self.st[i] = dict(m=torch.zeros_like(G), v=torch.zeros_like(G), P=G @ G.transpose(1, 2), Q=G.transpose(1, 2) @ G,
                                  UP=torch.eye(a).expand(S, a, a).clone(), UQ=torch.eye(b).expand(S, b, b).clone())
                st = self.st[i]; st['UP'] = torch.linalg.eigh(st['P'])[1]; st['UQ'] = torch.linalg.eigh(st['Q'])[1]
                continue
            st = self.st[i]
            UP, UQ = st['UP'], st['UQ']
            Gr = UP.transpose(1, 2) @ G @ UQ
            st['m'].mul_(b1).add_(G, alpha=1-b1); st['v'].mul_(b2).addcmul_(Gr, Gr, value=1-b2)
            mr = UP.transpose(1, 2) @ st['m'] @ UQ
            t = self.k - 1
            upd = (mr/(1-b1**t)) / ((st['v']/(1-b2**t)).sqrt() + self.eps)
            p.sub_(UP @ upd @ UQ.transpose(1, 2), alpha=lr)
            st['P'].mul_(b2).add_(G @ G.transpose(1, 2), alpha=1-b2); st['Q'].mul_(b2).add_(G.transpose(1, 2) @ G, alpha=1-b2)
            if self.k % self.every == 0:
                st['UP'] = torch.linalg.eigh(st['P'])[1]; st['UQ'] = torch.linalg.eigh(st['Q'])[1]

def train(tr, H=60e3, width=32, omega=4.0, w_L=10.0, w_d=10.0, w_T=0.01, alpha_T=3.0, steps=3000, lr=5e-3, batch=2048, ncol=1024,
          seed=0, fit_bias=True, scale=None, curve=None, every=500, log=False, out_scale=1.0, opt_name='adam', wL_warm=0, w_off=0.0, huber=0.0):
    torch.manual_seed(seed)
    d = tensors(tr)
    scale = scale or float(d['y'].std())
    m = FB(H=H, width=width, omega=omega, seed=seed, out_scale=out_scale)
    off = torch.zeros(int(d['gi'].max())+1 + 50, requires_grad=bool(fit_bias))
    if opt_name == 'soap':
        opt = SOAP(m.p, lr); opt_off = torch.optim.Adam([off], lr=0.1) if fit_bias else None
    else:
        opt = torch.optim.Adam(m.p, lr=lr); opt_off = torch.optim.Adam([off], lr=0.1) if fit_bias else None
    gam_lr = 0.02**(1/steps)
    pool = colloc_pool(200000, seed)
    n = len(d['y']); hist = []; t0 = time.time()
    for step in range(1, steps+1):
        idx = torch.randint(0, n, (min(batch, n),))
        g, _ = predict_g(m, d, idx)
        offv = off*scale*0.1                                      # off is in units of scale/10
        g = g + torch.where(d['terr'][idx], offv[d['gi'][idx]], torch.zeros(len(idx)))
        r = (g - d['y'][idx])/scale; t = d['terr'][idx]
        rho = (lambda e: torch.where(e.abs() < huber, e*e, 2*huber*e.abs() - huber*huber)) if huber > 0 else (lambda e: e*e)
        data = rho(r[t]).mean() + (w_d*rho(r[~t]).mean() if (~t).any() else 0.0)
        loss = data; lapl = 0.0
        if w_off > 0 and fit_bias:                                 # prior on survey offsets (MAP form)
            loss = loss + w_off*((offv/scale)**2).sum()/max(1, int(d['terr'].sum()))
        if w_L > 0 or w_T > 0:
            ci = torch.randint(0, len(pool), (ncol,))
            T, _, L = m(m.prepare(pool[ci]), lap=w_L > 0)
            if w_L > 0:
                lapl = ((L/1e-8)**2).mean(); loss = loss + w_L*min(1.0, step/wL_warm if wL_warm else 1.0)*lapl
            if w_T > 0: loss = loss + w_T*((T/alpha_T)**2).mean()
        opt.zero_grad(set_to_none=True)
        if opt_off: opt_off.zero_grad()
        loss.backward(); opt.step()
        if opt_off: opt_off.step()
        for gr in opt.param_groups: gr['lr'] *= gam_lr
        if curve is not None and (step % every == 0 or step == steps):
            row = dict(step=step, loss=float(loss.detach()), data=float(data.detach()), lapl=float(lapl.detach()) if w_L > 0 else 0.0, **curve(m, (off*scale*0.1).detach()))
            hist.append(row)
            if log: print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in row.items()}, f'{time.time()-t0:.0f}s', flush=True)
    return m, (off*scale*0.1).detach(), hist
