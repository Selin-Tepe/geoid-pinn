"""Control experiment for Jiang et al. (2026): how much of a degree-1080 result comes from the labels (the global model
itself) and how much from measured gravity?  Protocol written before any result (Turkish): see the project notes.

    python scripts/jiang_control.py select      # all settings by cross-validation on the fitted data; no GSVS17 value used
    python scripts/jiang_control.py score       # frozen settings, one GSVS17 score per configuration and seed

Needs data/processed/e1080w75 (EIGEN-6C4 to degree 1080, RTM 2400 kg/m^3, 7.5' window) and data/processed/e6c4 (for the band
1081-2190).  The 7.5' window is the one that goes with degree 2190: with the usual degree-1080 window (10') the labels and the
RTM would both carry the topography above degree 1080.
Models are harmonic by construction (point masses): exact linear solution, and an MLP that produces the source strengths.
G = measured gravity only, L = synthetic potential labels only, GL = both (the recipe of the paper).
"""
import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from scipy.linalg import cho_factor, cho_solve

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from pinngeoid import conventions as C, rbf                                      # noqa: E402
from pinngeoid.io.gsvs import read_gsvs17                                        # noqa: E402
from pinngeoid.models.mlp import PotentialNet                                    # noqa: E402
from pinngeoid.pipeline import load_observations, load_region, load_train_region  # noqa: E402
from pinngeoid.residuals import RefbField                                        # noqa: E402
import rbf_solve as S                                                            # noqa: E402

PROC, FULL = ROOT / "data" / "processed" / "e1080w75", ROOT / "data" / "processed" / "e6c4"
OUT = ROOT / "outputs" / "jiang_control"
W_AIR = 10.0
DEPTHS = (5000.0, 10000.0, 20000.0)
LAMS = (1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1.0)
ALPHAS = (0.1, 1.0, 10.0, 100.0)                  # weight of the label misfit relative to the gravity misfit
NS, SEEDS, NET_SEEDS = (500, 1000, 2000, 4000), (0, 1, 2, 3, 4), (0, 1, 2)
BOX = ((35.5, 38.5), (250.5, 256.5))              # the paper's 36-38 N, 109-104 W with a 0.5 degree buffer
AIR_FRACTION = 3596 / (33880 + 3596)              # the paper's terrestrial : airborne mix
NET_SIGMA, NET_LR, NET_STEPS, BATCH = 16.0, 1e-3, 3000, 4096      # frozen from the earlier closed-loop selection


def observations():
    """Non-outlier gravity points of the degree-1080 set. `grp` (survey offset group) comes from prepare.py, which assigns it
    before the outliers are dropped; matching the raw file by row number afterwards would shift the survey numbers."""
    return load_observations(PROC)


def cell_means(o):
    """0.05 degree cell means (terrestrial cells per survey group); surveys with >= 300 points get their own offset."""
    o = o.assign(ci=np.floor(o["lat"] / 0.05).astype(int), cj=np.floor(o["lon"] / 0.05).astype(int))
    d = o.groupby(["kind", "grp", "ci", "cj"], sort=False)[["lat", "lon", "h_ell", "res"]].mean().reset_index()
    return d, int(o["grp"].max()) + 1


def labels(d, full, low):
    """Potential of the EIGEN-6C4 band 1081-2190 at the observation positions (m^2/s^2)."""
    lat, lon, h = (d[k].to_numpy() for k in ("lat", "lon", "h_ell"))
    return full.eval(lat, lon, h)[0] - low.eval(lat, lon, h)[0]


def sample_points(o, n, seed):
    """n gravity points inside the paper's area with the paper's terrestrial : airborne mix."""
    inside = o["lat"].between(*BOX[0]) & o["lon"].between(*BOX[1])
    rng = np.random.default_rng(1000 + seed)
    n_air = int(round(n * AIR_FRACTION))
    idx = []
    for kind, k in (("terrestrial", n - n_air), ("airborne", n_air)):
        pool = np.flatnonzero((inside & (o["kind"] == kind)).to_numpy())
        idx.append(rng.choice(pool, size=k, replace=False))
    return o.iloc[np.concatenate(idx)].reset_index(drop=True)


class Data:
    """Design matrices for one data set and one source depth. Rows are gravity (G) and potential labels (T)."""

    def __init__(self, d, T, n_groups, depth, box=((35.0, 40.0), (250.0, 258.0))):
        self.depth = depth
        self.src = rbf.source_grid(box[0], box[1], 0.1, 0.3, depth, S.surface_fn(PROC))
        x = rbf.ecef(d["lat"].to_numpy(), d["lon"].to_numpy(), d["h_ell"].to_numpy())
        terr = (d["kind"] == "terrestrial").to_numpy()
        n, m = len(d), len(self.src)
        self.Ag, self.At = np.empty((n, m), np.float32), np.empty((n, m), np.float32)
        for j in range(0, n, 500):
            self.Ag[j:j + 500] = rbf.gravity_matrix(x[j:j + 500], self.src, terr[j:j + 500]) * depth ** 2
            self.At[j:j + 500] = rbf.potential_matrix(x[j:j + 500], self.src) * depth ** 2
        cols = []
        if n_groups:
            gg = d["grp"].to_numpy()
            cols = [terr & (gg == -1)] + [gg == q for q in range(n_groups)]
        self.B = np.column_stack(cols).astype(np.float64) if cols else np.zeros((n, 0))
        self.g = d["res"].to_numpy(np.float64)
        self.T = np.asarray(T, np.float64)
        self.w = np.where(terr, 1.0, W_AIR)
        self.sg, self.st = float(self.g.std()), float(self.T.std())

    def normals(self, rows, chunk=2000):
        """(N, b) of the gravity part and of the label part, both in data-variance units."""
        m, k = self.Ag.shape[1], self.B.shape[1]
        Ng, bg = np.zeros((m + k, m + k)), np.zeros(m + k)
        Nt, bt = np.zeros((m, m)), np.zeros(m)
        for j in range(0, len(rows), chunk):
            i = rows[j:j + chunk]
            sw = np.sqrt(self.w[i]) / self.sg
            a = np.hstack([self.Ag[i].astype(np.float64), self.B[i]]) * sw[:, None]
            Ng += a.T @ a
            bg += a.T @ (self.g[i] * sw)
            a = self.At[i].astype(np.float64) / self.st
            Nt += a.T @ a
            bt += a.T @ (self.T[i] / self.st)
        return Ng, bg, Nt, bt


def solve(Ng, bg, Nt, bt, config, alpha, lam):
    """Ridge solution for G, L or GL. lam is relative to the mean source diagonal of the data normal matrix."""
    m = len(bt)
    if config == "L":
        N, b = alpha * Nt, alpha * bt
    else:
        N, b = Ng.copy(), bg.copy()
        if config == "GL":
            N[:m, :m] += alpha * Nt
            b[:m] += alpha * bt
    N = N.copy()
    md = np.trace(N[:m, :m]) / m
    N[np.arange(m), np.arange(m)] += lam * md
    N[np.arange(len(b)), np.arange(len(b))] += 1e-10 * md      # offsets of groups absent from a fold stay at zero
    return cho_solve(cho_factor(N, overwrite_a=True, check_finite=False), b, check_finite=False)


def cross_validate(D, fold, configs):
    """Held-out RMS for every (config, alpha, lam) at this depth: labels (m^2/s^2) for L and GL, gravity (m/s^2) for G."""
    parts = [D.normals(np.flatnonzero(fold == f)) for f in range(5)]
    total = [sum(p[q] for p in parts) for q in range(4)]
    out = {}
    for f in range(5):
        rows = np.flatnonzero(fold == f)
        train = [total[q] - parts[f][q] for q in range(4)]
        At = D.At[rows]
        for cfg in configs:
            for alpha in (ALPHAS if cfg == "GL" else (1.0,)):
                for lam in LAMS:
                    try:
                        u = solve(*train, cfg, alpha, lam)
                        if cfg == "G":            # no labels in G, so it is validated on held-out gravity
                            m = At.shape[1]
                            r = D.Ag[rows] @ u[:m] + D.B[rows] @ u[m:] - D.g[rows]
                            sse = float((D.w[rows] * r * r).sum() / D.w.mean())
                        else:
                            sse = float(((At @ u[:At.shape[1]] - D.T[rows]) ** 2).sum())
                    except np.linalg.LinAlgError:
                        sse = np.inf
                    out[(cfg, alpha, lam)] = out.get((cfg, alpha, lam), 0.0) + sse
    return {k: float(np.sqrt(v / len(D.T))) for k, v in out.items()}


def choose(table):
    """Smallest held-out label RMS over depth, alpha, lam for one configuration."""
    cfg_depth_alpha_lam = min(table, key=table.get)
    depth, alpha, lam = cfg_depth_alpha_lam
    return dict(depth=depth, alpha=alpha, lam=lam, cv_rms=table[cfg_depth_alpha_lam])


def select_one(d, T, n_groups, fold, configs, box):
    tables = {c: {} for c in configs}
    for depth in DEPTHS:
        D = Data(d, T, n_groups, depth, box)
        for (cfg, alpha, lam), v in cross_validate(D, fold, configs).items():
            tables[cfg][(depth, alpha, lam)] = v
        del D
    return {c: choose(t) for c, t in tables.items()}


def net_strengths(D, sel, config, region, seed):
    """The harmonic network: an MLP of the source position produces the source strengths (same objective as `solve`)."""
    torch.manual_seed(seed)
    At = torch.from_numpy(D.At) / float(D.st)
    Ag = torch.from_numpy(D.Ag) / float(D.sg)
    B = torch.from_numpy((D.B / D.sg).astype(np.float32))
    g = torch.from_numpy((D.g / D.sg).astype(np.float32))
    T = torch.from_numpy((D.T / D.st).astype(np.float32))
    w = torch.from_numpy(D.w.astype(np.float32))
    m, n = At.shape[1], len(g)
    alpha, lam = sel["alpha"], sel["lam"]
    diag = alpha * float((At.double() ** 2).sum())
    if config == "GL":
        diag += float(((Ag.double() ** 2) * w.double()[:, None]).sum())
    ridge = lam * diag / m
    kappa = 1.0 / float(np.sqrt(float((At.double() ** 2).sum(1).mean())))      # unit random strengths -> label-sized signal
    rel = torch.as_tensor(D.src - region["centre"], dtype=torch.float32)
    net = PotentialNet(np.zeros(3), region["span"], hidden=128, layers=4, activation="tanh", fourier_sigma=NET_SIGMA,
                       fourier_features=64, output_scale=1.0, seed=seed)
    off = torch.zeros(B.shape[1], requires_grad=True)
    groups = [dict(params=[p for p in net.parameters() if p.requires_grad])]
    if B.shape[1] and config == "GL":
        groups.append(dict(params=[off], lr=1e-2))
    opt = torch.optim.Adam(groups, lr=NET_LR)
    sch = torch.optim.lr_scheduler.ExponentialLR(opt, 0.01 ** (1.0 / NET_STEPS))
    gen = torch.Generator().manual_seed(seed)
    At_k, Ag_k = At * kappa, Ag * kappa
    for _ in range(NET_STEPS):
        i = torch.randint(0, n, (min(BATCH, n),), generator=gen)
        v = net(rel).reshape(-1)
        loss = alpha * ((At_k[i] @ v - T[i]) ** 2).mean()
        if config == "GL":
            r = Ag_k[i] @ v - g[i]
            if B.shape[1]:
                r = r + B[i] @ off
            loss = loss + (w[i] * r * r).mean()
        loss = loss + ridge * kappa ** 2 * (v * v).sum() / n
        opt.zero_grad(set_to_none=True)
        loss.backward()
        opt.step()
        sch.step()
    with torch.no_grad():
        return net(rel).reshape(-1).numpy().astype(np.float64) * kappa


def stations():
    g = read_gsvs17(ROOT / "data" / "raw" / "GSVS17_FieldData.xlsx")
    return {k: g[k].to_numpy(float) for k in ("lat", "lon", "h_ell", "zeta_obs")}


def select(a):
    OUT.mkdir(parents=True, exist_ok=True)
    full, low = RefbField.load(FULL / "refb_levels.npz"), RefbField.load(PROC / "refb_levels.npz")
    o = observations()
    path = OUT / "selected.json"
    sel = json.loads(path.read_text()) if path.exists() else {}

    def save():
        path.write_text(json.dumps(sel, indent=1))

    if "full" not in sel:
        d, G = cell_means(o)
        T = labels(d, full, low)
        terr = (d["kind"] == "terrestrial").to_numpy()
        lat, lon, h = (d[k].to_numpy() for k in ("lat", "lon", "h_ell"))
        r = np.linalg.norm(rbf.ecef(lat, lon, h), axis=1)
        band = -(full.eval(lat, lon, h)[1] - low.eval(lat, lon, h)[1]) - terr * 2.0 * T / r
        info = dict(cells=len(d), groups=G, label_std=float(T.std()), corr_measured_vs_band=float(np.corrcoef(d["res"], band)[0, 1]),
                    measured_std_mgal=float(d["res"].std() / C.MGAL), band_std_mgal=float(band.std() / C.MGAL))
        print(info, flush=True)
        # random cells: the band (wavelengths 18-37 km) cannot be predicted inside an empty 0.5 degree block
        fold = np.random.default_rng(0).permutation(len(d)) % 5
        t = time.time()
        sel["full"] = select_one(d, T, G, fold, ("G", "L", "GL"), ((35.0, 40.0), (250.0, 258.0)))
        sel["full_info"] = info
        save()
        print("full", sel["full"], f"{time.time() - t:.0f} s", flush=True)
    for n in NS:
        for seed in SEEDS:
            key = f"n{n}_s{seed}"
            if key in sel:
                continue
            d = sample_points(o, n, seed)
            T = labels(d, full, low)
            fold = np.random.default_rng(seed).permutation(n) % 5
            t = time.time()
            res = select_one(d, T, 0, fold, ("GL", "L"), BOX)
            sel[key] = res
            save()
            print(key, res, f"{time.time() - t:.0f} s", flush=True)
    print("SELECT DONE", flush=True)


def score(a):
    full, low = RefbField.load(FULL / "refb_levels.npz"), RefbField.load(PROC / "refb_levels.npz")
    sel = json.loads((OUT / "selected.json").read_text())
    region = load_train_region(load_region("colorado"), PROC)
    st = stations()
    lat, lon, h, obs = st["lat"], st["lon"], st["h_ell"], st["zeta_obs"]
    rz = pd.read_parquet(PROC / "gsvs17_rtm_zeta.parquet")
    assert np.allclose(rz["lat"], lat)
    base = low.zeta(lat, lon, h) + rz["zeta_rtm"].to_numpy()
    gamma = C.normal_gravity_at_height(lat, h)
    x = rbf.ecef(lat, lon, h)
    band = (full.eval(lat, lon, h)[0] - low.eval(lat, lon, h)[0]) / gamma
    preds = pd.DataFrame(dict(lat=lat, lon=lon, zeta_obs=obs, zeta_base=base))
    rows = []

    def std_cm(e):
        return 100 * float(np.std(e, ddof=1))

    def one(name, pred, **kw):
        row = dict(model=name, **kw, gsvs17_std_cm=std_cm(pred - obs), vs_band_truth_cm=std_cm(pred - base - band))
        rows.append(row)
        preds[name + "".join(f"_{k}{v}" for k, v in kw.items())] = pred
        pd.DataFrame(rows).to_csv(OUT / f"gsvs17{a.tag}.csv", index=False)
        preds.to_csv(OUT / f"gsvs17_stations{a.tag}.csv", index=False)
        print(" ".join(f"{k}={v:.3f}" if isinstance(v, float) else f"{k}={v}" for k, v in row.items()), flush=True)

    def predict(D, u):
        T = np.empty(len(x))
        for j in range(0, len(x), 500):
            T[j:j + 500] = rbf.potential_matrix(x[j:j + 500], D.src) @ (u * D.depth ** 2)
        return base + T / gamma

    one("base1080", base)
    one("base2190", base + band)                     # no network at all, same RTM as the degree-1080 set
    o = observations()
    d, G = cell_means(o)
    T = labels(d, full, low)
    for cfg in a.full:
        s = sel["full"][cfg]
        D = Data(d, T, 0 if cfg == "L" else G, s["depth"])
        u = solve(*D.normals(np.arange(len(d))), cfg, s["alpha"], s["lam"])[:len(D.src)]
        one(f"{cfg}_exact", predict(D, u), n=0, seed=0)
        for seed in NET_SEEDS if cfg != "G" else ():
            one(f"{cfg}_net", predict(D, net_strengths(D, s, cfg, region, seed)), n=0, seed=seed)
        del D
    for n in () if a.skip_sparse else NS:
        for seed in SEEDS:
            d = sample_points(o, n, seed)
            T = labels(d, full, low)
            for cfg in ("GL", "L"):
                s = sel[f"n{n}_s{seed}"][cfg]
                D = Data(d, T, 0, s["depth"], BOX)
                u = solve(*D.normals(np.arange(n)), cfg, s["alpha"], s["lam"])[:len(D.src)]
                one(f"{cfg}_exact", predict(D, u), n=n, seed=seed)
                if cfg == "GL":
                    one("GL_net", predict(D, net_strengths(D, s, cfg, region, seed)), n=n, seed=seed)
    print("SCORE DONE", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["select", "score"])
    ap.add_argument("--full", nargs="*", default=["G", "L", "GL"], help="score: full-data configurations to run")
    ap.add_argument("--skip-sparse", action="store_true", help="score: leave out the sparse samples")
    ap.add_argument("--tag", default="", help="score: suffix of the output files (to run parts side by side)")
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    torch.set_num_threads(a.threads)
    {"select": select, "score": score}[a.stage](a)
