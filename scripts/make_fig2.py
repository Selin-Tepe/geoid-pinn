"""Fig. 2: network correction at the GSVS17 stations (profile along the line, scatter vs base residual) + map (from the grid). English labels."""
import sys, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
d = np.load(ROOT / "results" / "eksik_analizler" / "A1_istasyon_duzeltme.npz"); g = np.load(ROOT / "results" / "eksik_analizler" / "PINN_FINAL_EA_s0_grid.npz")
lat, lon, eb = d["lat"], d["lon"], d["base_err"]; o = np.argsort(lon)
P = np.array([d[k] for k in d.files if k.startswith("pinn_s")]); D = np.array([d[k] for k in d.files if k.startswith("ddn_s")])
cm = lambda x: 100 * (x - x.mean(-1, keepdims=True))
fig = plt.figure(figsize=(13, 8.2)); gs = fig.add_gridspec(2, 2, height_ratios=[1.1, 1])
ax = fig.add_subplot(gs[0, :]); x = lon[o] - 360
ax.plot(x, cm(eb)[o], color="gray", lw=1, label="Base residual vs GSVS17 (EIGEN-6C4+RTM − observed)")
ax.fill_between(x, cm(P).min(0)[o], cm(P).max(0)[o], color="tab:red", alpha=0.3); ax.plot(x, cm(P).mean(0)[o], color="tab:red", lw=1.4, label="PINN correction c (mean, min–max of 10 seeds)")
ax.plot(x, cm(D).mean(0)[o], color="tab:blue", lw=1, label="DDN correction (mean of 10 seeds)")
ax.axhline(0, color="k", lw=0.4); ax.set_xlabel("Longitude [deg]"); ax.set_ylabel("cm (mean removed)"); ax.legend(fontsize=8, ncol=1, loc="upper right"); ax.grid(alpha=0.3)
ax.set_title(f"Network correction along the GSVS17 line: PINN std {cm(P).std(1).mean():.2f} cm, DDN std {cm(D).std(1).mean():.2f} cm; base residual std {cm(eb).std():.2f} cm", fontsize=10)
ax = fig.add_subplot(gs[1, 0]); ax.plot(cm(eb), cm(P).mean(0), ".", color="tab:red", label=f"PINN (r = {np.corrcoef(cm(eb), cm(P).mean(0))[0,1]:+.2f})")
ax.plot(cm(eb), cm(D).mean(0), ".", color="tab:blue", alpha=0.6, label=f"DDN (r = {np.corrcoef(cm(eb), cm(D).mean(0))[0,1]:+.2f})")
ax.set_xlabel("Base residual [cm]"); ax.set_ylabel("Network correction [cm]"); ax.legend(fontsize=8); ax.grid(alpha=0.3); ax.set_title("Correction vs base residual (a useful correction would lie on a line of slope −1)", fontsize=9)
ax = fig.add_subplot(gs[1, 1]); c = 100 * (g["corr"] - g["corr"].mean()); ext = [g["lon"].min() - 360, g["lon"].max() - 360, g["lat"].min(), g["lat"].max()]
im = ax.imshow(c, origin="lower", extent=ext, cmap="RdBu_r", vmin=-1.2, vmax=1.2, aspect=1 / np.cos(np.radians(37.5))); ax.plot(lon - 360, lat, "k-", lw=0.8)
plt.colorbar(im, ax=ax, label="cm"); ax.set_title(f"PINN correction map (seed 0): std {c.std():.2f} cm, max |c| {np.abs(c).max():.2f} cm", fontsize=9); ax.set_xlabel("Longitude [deg]"); ax.set_ylabel("Latitude [deg]")
fig.tight_layout(); fig.savefig(sys.argv[1], dpi=300, bbox_inches="tight")
