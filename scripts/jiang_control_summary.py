"""Tables and the pre-registered criteria of scripts/jiang_control.py (reads its saved scores; no new GSVS17 look).

    python scripts/jiang_control_summary.py
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs" / "jiang_control"
PAPER = {500: (3.5, 4.9), 1000: (3.0, 3.8), 2000: (3.0, 3.2), 4000: (2.4, 2.9), 0: (2.1, 2.9)}   # PINN, DDN (cm); 0 = all data


def block_bootstrap(a, b, dist_km, block=50.0, reps=2000, seed=0):
    """95 % interval of std(a) - std(b) (cm) resampling whole along-line blocks."""
    ids = (dist_km // block).astype(int)
    blocks = [np.flatnonzero(ids == k) for k in np.unique(ids)]
    rng = np.random.default_rng(seed)
    d = []
    for _ in range(reps):
        i = np.concatenate([blocks[k] for k in rng.integers(0, len(blocks), len(blocks))])
        d.append(100 * (np.std(a[i], ddof=1) - np.std(b[i], ddof=1)))
    return np.percentile(d, [2.5, 97.5])


def main():
    r = pd.read_csv(OUT / "gsvs17.csv")
    r["n"] = r["n"].fillna(0).astype(int) if "n" in r else 0
    t = r.groupby(["n", "model"], sort=False)[["gsvs17_std_cm", "vs_band_truth_cm"]].agg(["mean", "std", "count"])
    print(t.round(3).to_string())
    t.to_csv(OUT / "summary.csv")
    print("\nsparse, against the paper (PINN / DDN):")
    for n in (500, 1000, 2000, 4000):
        v = r[(r.n == n) & (r.model == "GL_exact")]["gsvs17_std_cm"]
        print(f"n={n}: S1 {v.mean():.2f} +- {v.std():.2f}  paper {PAPER[n][0]} / {PAPER[n][1]}  "
              f"passes={bool(v.mean() + v.std() <= PAPER[n][0] - 0.3)}")

    s = pd.read_csv(OUT / "gsvs17_stations.csv")
    lat, lon = np.radians(s["lat"].to_numpy()), np.radians(s["lon"].to_numpy())
    step = 6371.0 * np.hypot(np.diff(lat), np.diff(lon) * np.cos(lat[:-1]))
    dist = np.concatenate([[0.0], np.cumsum(step)])
    obs = s["zeta_obs"].to_numpy()
    err = {c: s[c].to_numpy() - obs for c in s.columns if c not in ("lat", "lon", "zeta_obs")}
    print("\n50 km block bootstrap, 95 % interval of the STD difference (cm):")
    pairs = [("GL_exact_n0_seed0", "base2190"), ("L_exact_n0_seed0", "GL_exact_n0_seed0"), ("G_exact_n0_seed0", "GL_exact_n0_seed0"), ("L_exact_n0_seed0", "base2190")]
    pairs += [(f"GL_net_n0_seed{k}", "base2190") for k in (0, 1, 2)]
    for a, b in pairs:
        lo, hi = block_bootstrap(err[a], err[b], dist)
        print(f"{a} - {b}: {100 * (err[a].std(ddof=1) - err[b].std(ddof=1)):+.3f}  [{lo:+.3f}, {hi:+.3f}]")


if __name__ == "__main__":
    main()
