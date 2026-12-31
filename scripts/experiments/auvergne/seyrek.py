"""Sparse-data extension (protocol addendum): 2000 terrestrial points, hold-out + early stopping, degree 2190.

    python seyrek.py pinn|ddn SEED
"""
import json
import sys
import time

import numpy as np
import pandas as pd
import torch

import kos
import ortak as O
from pinngeoid.pipeline import load_observations, load_train_region
from pinngeoid.predictors import NetPredictor
from pinngeoid.residuals import RefbField
from pinngeoid.splits import cell_average, spatial_block_split, subsample_terrestrial
from pinngeoid.train import build_model, train

model, seed = sys.argv[1], int(sys.argv[2])
t0 = time.time(); torch.set_num_threads(1)
proc = O.proc_dir(2190)
obs = load_observations(proc)
tr, va = spatial_block_split(obs, 1.5, 0.2, 0)
tr = subsample_terrestrial(tr, 2000, seed)
tr, va = cell_average(tr, 0.05), cell_average(va, 0.05)
rec = json.loads((kos.CFG / f"2190_{model}.json").read_text())
cfg = {**rec["cfg"], "seed": seed, "steps": 6000, "val_every": 20, "min_steps": 2000, "patience": 50}
region = load_train_region(O.RC, proc)
res, _ = train(tr, va, region, cfg, device="cpu", log=None)
assert res.state and not res.failed
p = pd.read_csv(proc / "points_rtm.csv")
net = NetPredictor(build_model(res, region, "cpu"), region["centre"], None, name=model, device="cpu")
la, lo, h = (p[c].to_numpy() for c in ("lat", "lon", "h_ell"))
low = RefbField.load(proc / "refb_levels.npz")
out = p[["lat", "lon", "h_ell"]].copy()
out["pred"] = low.zeta(la, lo, h) + p["zeta_rtm"].to_numpy() + net.zeta(la, lo, h)
name = f"sparse_2190_{model}_s{seed}"
out.to_csv(O.OUT / f"{name}_points.csv", index=False)
(O.OUT / f"{name}.json").write_text(json.dumps(dict(model=model, data="sparse", seed=seed, n_train=len(tr), n_val=len(va),
    misfit_rel=float(res.train_misfit), val_misfit=float(res.val_misfit), val_zero=float(res.val_zero),
    best_step=res.best_step, seconds=time.time() - t0)))
print(f"{name}: done in {time.time() - t0:.0f} s, best step {res.best_step}, val {res.val_misfit:.3f} (zero {res.val_zero:.3f})", flush=True)
