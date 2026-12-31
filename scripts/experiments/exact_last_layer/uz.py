"""PINN / DDN whose correction cannot change the long wavelengths (> 400 km) of the reference model.

Same network, data terms, survey offsets, Laplace penalty and T prior as pinngeoid.train; three protections are available:
  koruma = "yok"    nothing (reference)
           "ceza"   penalty on the long-wavelength part of T at 2200 m (scale ALPHA_LW)
           "sert"   the long-wavelength part is projected out of the network output, at every training step
           "sert+"  as "sert", plus a long-wavelength gravity field (nuisance) that absorbs long data errors and is dropped at prediction
Derivatives are propagated forward through the MLP (value, radial derivative or gradient + Laplacian); this is the same
mathematics as the nested autograd of pinngeoid.physics, only faster (checked in test_uz.py).
"""
import sys
sys.path.insert(0, "/home/user/geoid-pinn/src")
import numpy as np, torch
from pinngeoid import coords
from pinngeoid.train import _new_model, build_features, DEFAULTS

LAT0, LAT1, LON0, LON1 = 35.0, 40.0, 250.0, 258.0
KY = 111.2; KX = 111.2 * np.cos(np.radians(37.5))          # km per degree
LX, LY = (LON1 - LON0) * KX, (LAT1 - LAT0) * KY
H0 = 2200.0                                                 # m, height at which the long part is defined (as in K2)
LAMC = 400.0                                                # km, transition 0.8..1.2 LAMC (as in K2)
ALPHA_LW = 0.10                                             # m^2/s^2 = 1 cm: size allowed to the long part ("ceza")

FINAL = {**DEFAULTS, "w_L": 1000.0, "w_T": 1.0, "steps": 3000, "patience": 50, "val_every": 3000, "local_feat": 1, "fit_bias": 2}

ARCH = {"A": {}, "C": dict(fourier_sigma=4.0, local_feat=0, w_L=10.0, w_d=10.0)}      # recorded FINAL_EA / FINAL_EA1080 settings


class LongModes:
    """Cosine modes (mirror boundary, the same filter as the FFT with mirror padding of K2) with wavelength > 0.8 LAMC."""
    def __init__(self, lamc=LAMC):
        k = [(m, n) for m in range(0, 12) for n in range(0, 12)]
        kap = np.array([np.hypot(m / LX, n / LY) / 2 for m, n in k])                    # cycles / km
        lam = np.where(kap > 0, 1 / np.maximum(kap, 1e-12), 1e12)
        t = np.clip((np.log(lam) - np.log(0.8 * lamc)) / (np.log(1.2) - np.log(0.8)), 0, 1)
        w = 0.5 - 0.5 * np.cos(np.pi * t); s = w > 0
        self.m = np.array([a for a, _ in k])[s]; self.n = np.array([b for _, b in k])[s]
        self.w = w[s]; self.kap = 2 * np.pi * kap[s] / 1000.0                           # rad / m
        self.norm = np.where(self.m > 0, 2.0, 1.0) * np.where(self.n > 0, 2.0, 1.0)     # 1 / mean(phi^2)

    def horiz(self, lat, lon):
        x = (np.asarray(lon) - LON0) * KX; y = (np.asarray(lat) - LAT0) * KY
        return np.cos(np.pi * np.outer(x, self.m) / LX) * np.cos(np.pi * np.outer(y, self.n) / LY)

    def at(self, lat, lon, h):
        """phi_k * exp(-kappa (h - H0)): potential of unit coefficient; -d/dh of it is kappa times the value."""
        return self.horiz(lat, lon) * np.exp(-np.outer(np.asarray(h) - H0, self.kap))


MODES = LongModes()


def geodetic(xyz):
    from numpy import arctan2, hypot, degrees, sin, cos, sqrt
    a, e2 = 6378137.0, 0.00669438002290
    x, y, z = xyz.T; p = hypot(x, y); la = arctan2(z, p * (1 - e2))
    for _ in range(6):
        N = a / sqrt(1 - e2 * sin(la) ** 2); h = p / cos(la) - N; la = arctan2(z, p * (1 - e2 * N / (N + h)))
    return degrees(la), degrees(arctan2(y, x)) % 360.0, h


def inputs(model, rel):
    """First-layer input of the MLP (function of position only, no trainable parameter); rel in double."""
    m = model
    u = (rel - m.centre.double()) / m.span.double()
    ex = m._features(rel) if m.n_feat else None
    if m.B is not None:
        p = 2 * np.pi * (u @ m.B.double()); u = torch.cat([torch.sin(p), torch.cos(p)], 1)
    return torch.cat([u, ex.double()], 1) if ex is not None else u


def jet1(model, rel, d):
    """input and its derivative along d (unit vectors)."""
    return torch.func.jvp(lambda r: inputs(model, r), (rel,), (d,))


def jet2(model, rel):
    """input, gradient [3, N, C], Laplacian [N, C]."""
    J, L = [], 0.0
    for i in range(3):
        e = torch.zeros_like(rel); e[:, i] = 1.0
        f = lambda r: torch.func.jvp(lambda q: inputs(model, q), (r,), (e,))[1]
        g, gg = torch.func.jvp(f, (rel,), (e,)); J.append(g); L = L + gg
    return inputs(model, rel), torch.stack(J), L


def prop(net, v, J=None, L=None):
    """Forward propagation of value v, derivatives J [K, N, C] and Laplacian L through Linear/Tanh layers."""
    for lay in net:
        if isinstance(lay, torch.nn.Linear):
            W = lay.weight.t(); v = v @ W + lay.bias
            if J is not None: J = J @ W
            if L is not None: L = L @ W
        else:
            v = torch.tanh(v)
            if J is not None:
                s1 = 1 - v * v
                if L is not None: L = s1 * L - 2 * v * s1 * (J * J).sum(0)
                J = s1 * J
    return v, J, L


class Trainer:
    def __init__(self, cells, region, cfg, koruma="yok", y=None):
        """cells: DataFrame lat, lon, h_ell, res, kind, grp (already cell-averaged)."""
        c = self.c = {**FINAL, **cfg}; self.koruma = koruma; self.region = region
        torch.manual_seed(c["seed"]); self.rng = np.random.default_rng(c["seed"])
        centre = np.asarray(region["centre"], float); self.centre = centre
        res = cells["res"].to_numpy() if y is None else y
        self.scale = float(np.std(res, ddof=1))
        fkw = {}
        if c["local_feat"]:
            G, box, lat_hi = build_features(cells, region, int(c["local_feat"]), region["dem"])
            fkw = dict(feat_shape=G.shape, feat_box=(box[0], lat_hi, box[2], box[3]), abs_centre=centre)
        self.model = m = _new_model(c, region["span"], fkw)
        if fkw:
            m.feat_grid.copy_(torch.as_tensor(G))
        self.S = m.output_scale
        la, lo, h = (cells[k].to_numpy() for k in ("lat", "lon", "h_ell"))
        xyz = np.column_stack(coords.geodetic_to_ecef(la, lo, h)); self.r = np.linalg.norm(xyz, axis=1)
        f = lambda a: torch.as_tensor(np.asarray(a), dtype=torch.float32)
        rel = torch.as_tensor(xyz - centre); rh = torch.as_tensor(xyz / self.r[:, None])
        v, d = jet1(m, rel, rh); self.v, self.d = v.float(), d.float()[None]
        with torch.no_grad():
            a, b, _ = prop(m.net0, self.v, self.d); self.v0, self.d0 = a[:, 0], b[0, :, 0]
        self.y = f(res); self.r_t = f(self.r)
        self.terr = torch.as_tensor((cells["kind"] == "terrestrial").to_numpy())
        self.gi = torch.as_tensor(np.clip(cells["grp"].to_numpy() + 1, 0, None))
        # long modes at the data points: potential and disturbance (-d/dh) per unit coefficient
        P = MODES.at(la, lo, h); self.P, self.Pg = f(P), f(P * MODES.kap)
        self.w = f(MODES.w); self.norm = f(MODES.norm)
        # projection grid (mid-point rule, 1280 nodes)
        gy, gx = LAT0 + (np.arange(32) + 0.5) / 32 * 5.0, LON0 + (np.arange(40) + 0.5) / 40 * 8.0
        A, O = (q.ravel() for q in np.meshgrid(gy, gx, indexing="ij"))
        gr = torch.as_tensor(np.column_stack(coords.geodetic_to_ecef(A, O, np.full(len(A), H0))) - centre)
        self.gv = inputs(m, gr).float()
        with torch.no_grad(): self.gv0 = prop(m.net0, self.gv)[0][:, 0]
        self.Q = f(MODES.horiz(A, O) * MODES.norm / len(A))                         # T on the grid -> coefficients
        # nuisance field: per-mode disturbance amplitude at H0 in units of the data scale; constant for the airborne data
        self.nz = torch.as_tensor(np.flatnonzero(MODES.kap > 0)); self.kap = f(MODES.kap)

    def coef(self):
        """Coefficients w_k c_k of the long part of the raw network output at H0."""
        t = self.S * (prop(self.model.net, self.gv)[0][:, 0] - self.gv0)
        return self.w * (t @ self.Q)

    def colloc(self):
        reg, n = self.region, self.c["n_colloc"]; rng = self.rng
        lat = rng.uniform(*reg["lat"], n); lon = rng.uniform(*reg["lon"], n)
        h = rng.uniform(reg["h_lo"](lat, lon), reg["h_hi"])
        rel = torch.as_tensor(np.column_stack(coords.geodetic_to_ecef(lat, lon, h)) - self.centre)
        lapl = self.c["w_L"] > 0
        if lapl:
            v, J, L = (q.float() for q in jet2(self.model, rel))
        else:
            v, J, L = inputs(self.model, rel).float(), None, None
        with torch.no_grad():
            a, _, l = prop(self.model.net0, v, J, L)
        # the modes are harmonic up to the curvature of the Earth (Laplacian ~ 2 dT/dr / r); that part is kept
        P = MODES.at(lat, lon, h); r = 6371000.0 + h
        lapP = torch.as_tensor(-2 * MODES.kap * P / r[:, None], dtype=torch.float32)
        return v, J, L, a[:, 0], (l[:, 0] if lapl else None), torch.as_tensor(P, dtype=torch.float32), lapP

    def run(self, log=None):
        c, m, S = self.c, self.model, self.S; n = len(self.y)
        nb = int(self.gi.max()) + 1
        b = torch.zeros(nb, requires_grad=True); q = torch.zeros(len(self.nz) + 1, requires_grad=True)
        params = [p for p in m.net.parameters()]
        groups = [dict(params=params), dict(params=[b], lr=10 * c["lr"])]
        plus = self.koruma == "sert+"; sert = self.koruma.startswith("sert")
        if plus: groups.append(dict(params=[q], lr=10 * c["lr"]))
        opt = torch.optim.AdamW(groups, lr=c["lr"], weight_decay=0.0)
        sch = torch.optim.lr_scheduler.ExponentialLR(opt, (c["lr_final"] / c["lr"]) ** (1.0 / c["steps"]))
        self.hist = []
        for step in range(1, c["steps"] + 1):
            idx = torch.randint(0, n, (min(c["batch"], n),))
            v, d, _ = prop(m.net, self.v[idx], self.d[:, idx])
            t = S * (v[:, 0] - self.v0[idx]); g = -S * (d[0, :, 0] - self.d0[idx])
            if self.koruma != "yok": k = self.coef()
            if sert:
                t = t - self.P[idx] @ k; g = g - self.Pg[idx] @ k
            it = self.terr[idx]
            pred = torch.where(it, g - 2 * t / self.r_t[idx] + self.scale * b[self.gi[idx]], g)
            if plus:
                a = q[:-1] * self.scale
                gl = self.Pg[idx][:, self.nz] @ (a / self.kap[self.nz])
                pred = pred + gl + torch.where(it, torch.zeros(()), q[-1] * self.scale)
            r = (pred - self.y[idx]) / self.scale
            loss = (r[it] ** 2).mean() + c["w_d"] * (r[~it] ** 2).mean(); ld = loss
            if step % c["resample_every"] == 1: col = self.colloc()
            cv, cJ, cL, a0, l0, cP, cLP = col
            tv, _, tl = prop(m.net, cv, cJ, cL)
            tc = S * (tv[:, 0] - a0)
            if sert: tc = tc - cP @ k
            if c["w_L"] > 0:
                lap = S * (tl[:, 0] - l0)
                if sert: lap = lap - cLP @ k
                loss = loss + c["w_L"] * ((lap / c["alpha_L"]) ** 2).mean()
            loss = loss + c["w_T"] * ((tc / c["alpha_T"]) ** 2).mean()
            if self.koruma == "ceza":
                loss = loss + (k ** 2 / self.norm).sum() / ALPHA_LW ** 2
            if not torch.isfinite(loss): raise RuntimeError("non-finite loss")
            opt.zero_grad(set_to_none=True); loss.backward()
            torch.nn.utils.clip_grad_norm_(m.parameters(), 10.0)
            opt.step(); sch.step()
            if step % 500 == 0:
                self.hist.append((step, float(ld.detach()), float(loss.detach())))
                if log: log(*self.hist[-1])
        with torch.no_grad(): self.k = self.coef()
        self.b = b.detach(); self.q = q.detach()
        return self

    @torch.no_grad()
    def potential(self, lat, lon, h, long_only=False):
        rel = torch.as_tensor(np.column_stack(coords.geodetic_to_ecef(lat, lon, h)) - self.centre)
        L = MODES.at(lat, lon, h) @ self.k.double().numpy()
        if long_only: return L
        v = inputs(self.model, rel).float()
        t = self.S * (prop(self.model.net, v)[0][:, 0] - prop(self.model.net0, v)[0][:, 0]).double().numpy()
        return t - L if self.koruma.startswith("sert") else t
