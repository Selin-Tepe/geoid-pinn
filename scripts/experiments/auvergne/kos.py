"""Frozen models for Auvergne. No job reads an observed zeta: each writes predictions only.

    python kos.py MODEL NMAX DATA SEED       MODEL base|A|C|pinn|ddn   DATA real|closed (closed: nmax 1080 only)
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch

import ortak as O
from pinngeoid import conventions as C, rbf
from pinngeoid.pipeline import load_observations, load_train_region, load_yaml
from pinngeoid.residuals import RefbField
from pinngeoid.splits import cell_average, spatial_block_split

DEPTH, LAM, SPACING, MARGIN = 5000.0, 0.1, 0.1, 0.3
C_LR, C_SIG, STEPS = 1e-3, 16.0, 3000                     # selected in the Colorado closed loop, frozen
CFG = O.WORK / "cfg"                                      # copies of the recorded Colorado config.json files


def synth(d, full, low):
    """Noise-free gravity of the band 1081-2190 at the observation positions (terrestrial: anomaly)."""
    lat, lon, h = (d[k].to_numpy() for k in ("lat", "lon", "h_ell"))
    r = np.linalg.norm(rbf.ecef(lat, lon, h), axis=1)
    T1, d1 = full.eval(lat, lon, h); T0, d0 = low.eval(lat, lon, h)
    return d.assign(res=-(d1 - d0) - 2.0 * (T1 - T0) / r)


def training_table(nmax, data):
    """All gravity, cell means, in the row order of train.py --all-data."""
    obs = load_observations(O.proc_dir(nmax))
    a, b = spatial_block_split(obs, O.RC["split"]["block_deg"], O.RC["split"]["val_frac"], O.RC["split"]["seed"])
    d = cell_average(pd.concat([a, b], ignore_index=True), 0.05)
    if data == "closed":
        d = synth(d, RefbField.load(O.proc_dir(2190) / "refb_levels.npz"), RefbField.load(O.proc_dir(1080) / "refb_levels.npz"))
    return d


def harmonic(d, nmax, offsets):
    src = rbf.source_grid(tuple(O.RC["lat"]), tuple(O.RC["lon"]), SPACING, MARGIN, DEPTH, O.surface_fn(O.proc_dir(nmax)))
    x = rbf.ecef(d["lat"].to_numpy(), d["lon"].to_numpy(), d["h_ell"].to_numpy())
    terr = np.ones(len(d), bool)
    A = np.empty((len(d), len(src)), np.float32)
    for j in range(0, len(d), 500):
        A[j:j + 500] = rbf.gravity_matrix(x[j:j + 500], src, terr[j:j + 500]) * DEPTH ** 2
    B = np.ones((len(d), 1), np.float32) if offsets else np.zeros((len(d), 0), np.float32)
    y = d["res"].to_numpy().astype(np.float64)
    md = float((A.astype(np.float64) ** 2).sum() / len(src))
    return src, A, B, y, md


def solve_exact(A, B, y, md):
    M = np.hstack([A, B]).astype(np.float64); m = A.shape[1]
    N = M.T @ M; b = M.T @ y
    N[np.arange(m), np.arange(m)] += LAM * md
    return np.linalg.solve(N + 1e-12 * np.eye(len(N)) * md, b)[:m]


def solve_net(src, A, B, y, md, seed, region):
    """Model C of katki_exp2.py: the PINN's MLP produces the source strengths (harmonic by construction)."""
    from pinngeoid.models.mlp import PotentialNet
    torch.manual_seed(seed)
    sy = float(y.std())
    At = torch.from_numpy(A); Bm = torch.from_numpy(B)
    yt = torch.from_numpy((y / sy).astype(np.float32))
    kappa = sy / float(np.sqrt((A.astype(np.float64) ** 2).sum(1).mean()))
    An = At * (kappa / sy)
    off = torch.zeros(Bm.shape[1], requires_grad=True)
    ridge = LAM * md * (kappa / sy) ** 2
    rel = torch.as_tensor(src - region["centre"], dtype=torch.float32)
    net = PotentialNet(np.zeros(3), region["span"], hidden=128, layers=4, activation="tanh", fourier_sigma=C_SIG,
                       fourier_features=64, output_scale=1.0, seed=seed)
    params = [p for p in net.parameters() if p.requires_grad]
    opt = torch.optim.Adam([dict(params=params), dict(params=[off], lr=1e-2)] if Bm.shape[1] else params, lr=C_LR)
    sch = torch.optim.lr_scheduler.ExponentialLR(opt, 0.01 ** (1.0 / STEPS))
    n = len(yt); g = torch.Generator().manual_seed(seed)
    for _ in range(STEPS):
        i = torch.randint(0, n, (min(4096, n),), generator=g)
        v = net(rel).reshape(-1)
        r = An[i] @ v - yt[i]
        if Bm.shape[1]:
            r = r + Bm[i] @ off
        loss = (r * r).mean() * n + ridge * (v * v).sum()
        opt.zero_grad(set_to_none=True); (loss / n).backward(); opt.step(); sch.step()
    with torch.no_grad():
        v = net(rel).reshape(-1).numpy().astype(np.float64)
        res = An.numpy() @ v + (B @ off.numpy() if Bm.shape[1] else 0) - yt.numpy()
    return v * kappa, float(np.sqrt((res ** 2).mean()))


def potential(src, c, p):
    x = rbf.ecef(p["lat"].to_numpy(), p["lon"].to_numpy(), p["h_ell"].to_numpy())
    out = np.empty(len(x))
    for j in range(0, len(x), 1000):
        out[j:j + 1000] = rbf.potential_matrix(x[j:j + 1000], src) @ (c * DEPTH ** 2)
    return out


def main():
    model, nmax, data, seed = sys.argv[1], int(sys.argv[2]), sys.argv[3], int(sys.argv[4])
    t0 = time.time()
    torch.set_num_threads(1 if model != "A" else 4)
    proc = O.proc_dir(nmax)
    O.OUT.mkdir(parents=True, exist_ok=True)
    name = f"{data}_{nmax}_{model}_s{seed}"
    region = load_train_region(O.RC, proc)
    pts = {"points": pd.read_csv(proc / "points_rtm.csv")}
    if data == "closed":
        pts["grid"] = pd.read_csv(proc / "grid.csv")
    info = dict(model=model, nmax=nmax, data=data, seed=seed)
    gam = {k: C.normal_gravity_at_height(p["lat"].to_numpy(), p["h_ell"].to_numpy()) for k, p in pts.items()}

    if model == "base":
        zres = {k: np.zeros(len(p)) for k, p in pts.items()}
    else:
        d = training_table(nmax, data)
        info["n_cells"] = len(d)
        if model in ("A", "C"):
            src, A, B, y, md = harmonic(d, nmax, offsets=data == "real")
            if model == "A":
                c = solve_exact(A, B, y, md)
                info["misfit_rel"] = float(np.std(A @ (c.astype(np.float32)) - y) / y.std())
            else:
                c, info["misfit_rel"] = solve_net(src, A, B, y, md, seed, region)
            zres = {k: potential(src, c, p) / gam[k] for k, p in pts.items()}
        else:
            from pinngeoid.predictors import NetPredictor
            from pinngeoid.train import build_model, train
            rec = json.loads((CFG / f"{nmax}_{model}.json").read_text())
            cfg = {**rec["cfg"], "seed": seed}
            if data == "closed":
                cfg["fit_bias"] = 0                          # synthetic data carry no offset, as in the Colorado closed loop
            info["cfg"] = cfg
            res, _ = train(d, d, region, cfg, device="cpu", log=None)
            assert res.state and not res.failed, "training failed"
            net = NetPredictor(build_model(res, region, "cpu"), region["centre"], None, name=name, device="cpu")
            zres = {k: net.zeta(p["lat"].to_numpy(), p["lon"].to_numpy(), p["h_ell"].to_numpy()) for k, p in pts.items()}
            info.update(misfit_rel=float(res.train_misfit), bias_mgal=res.bias * 1e5)

    low = RefbField.load(proc / "refb_levels.npz")
    for k, p in pts.items():
        la, lo, h = (p[c_].to_numpy() for c_ in ("lat", "lon", "h_ell"))
        out = p[["lat", "lon", "h_ell"]].copy()
        if data == "real":
            out["pred"] = low.zeta(la, lo, h) + p["zeta_rtm"].to_numpy() + zres[k]
        else:                                                # closed loop: residual field only, against the true band
            full = RefbField.load(O.proc_dir(2190) / "refb_levels.npz")
            out["pred"] = zres[k]
            out["truth"] = (full.eval(la, lo, h)[0] - low.eval(la, lo, h)[0]) / gam[k]
            out["err"] = out["pred"] - out["truth"]
        out.to_csv(O.OUT / f"{name}_{k}.csv", index=False)
    info["seconds"] = time.time() - t0
    (O.OUT / f"{name}.json").write_text(json.dumps(info, indent=1, default=str))
    msg = f"{name}: done in {info['seconds']:.0f} s, misfit {info.get('misfit_rel', float('nan')):.3f}"
    if data == "closed":
        msg += f", err points {100 * np.std(pd.read_csv(O.OUT / f'{name}_points.csv').err):.2f} cm, grid {100 * np.std(pd.read_csv(O.OUT / f'{name}_grid.csv').err):.2f} cm"
    print(msg, flush=True)


if __name__ == "__main__":
    main()
