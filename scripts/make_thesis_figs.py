"""English-labelled thesis figures (PNG, 300 dpi) from the final matrix results (no new GSVS17 pass).
    python scripts/make_thesis_figs.py --out /mnt/project-files/tez_sekiller
"""
import argparse, re, sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parents[1]
ap = argparse.ArgumentParser(); ap.add_argument("--out", default=str(ROOT / "results" / "eksik_analizler" / "figures")); a = ap.parse_args()
out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
d = pd.read_parquet(ROOT / "results" / "kaggle_final_matrix" / "results.parquet")
d["cm"] = 100 * d["std_m"]
C = {"pinn": "tab:red", "ddn": "tab:blue"}
sv = lambda n: fig.savefig(out / n, dpi=300, bbox_inches="tight")

# (1) study area
obs = pd.read_parquet(ROOT / "data" / "processed" / "e6c4" / "observations.parquet"); obs = obs[~obs.outlier]
st = pd.read_csv(next((ROOT / "outputs" / "rerun" / "runs").glob("PINN*s0*/gsvs17_stations.csv")))
fig, ax = plt.subplots(figsize=(8, 5.2))
air = obs[obs.kind == "airborne"]; ter = obs[obs.kind == "terrestrial"]
ax.plot(ter.lon - 360, ter.lat, ".", ms=0.6, color="tab:orange", label="Terrestrial gravity", rasterized=True, zorder=1)
ax.plot(air.lon - 360, air.lat, ".", ms=0.3, color="tab:blue", alpha=0.5, label="Airborne gravity (GRAV-D)", rasterized=True, zorder=2)
ax.plot(st.lon - 360, st.lat, "k-", lw=1.8, label="GSVS17 line (222 stations)")
ax.set_xlabel("Longitude [deg]"); ax.set_ylabel("Latitude [deg]"); ax.legend(markerscale=12, loc="lower left"); ax.set_aspect(1 / np.cos(np.radians(37.5)))
ax.set_title("Study area and data coverage (Colorado)"); sv("fig1_study_area.png"); plt.close(fig)

# (3) sparse curve
sp = d[d.model.str.contains("FINALsp_")].copy()
sp["n"] = sp.model.str.extract(r"_n(\d+)_s\d+")[0].astype(int)
fig, ax = plt.subplots(figsize=(6, 4.2))
for m in ("pinn", "ddn"):
    g = sp[sp["mode"] == m]
    for n, gg in g.groupby("n"):
        ax.plot(np.full(len(gg), n) * (1.03 if m == "ddn" else 0.97), gg.cm, "o", ms=4, alpha=0.35, color=C[m])
    s = g.groupby("n").cm.agg(["mean", "std"])
    ax.errorbar(s.index * (1.03 if m == "ddn" else 0.97), s["mean"], s["std"], fmt="s-", color=C[m], capsize=3, label=m.upper() + " (mean ± sd, 5 seeds)")
ax.axhline(2.20, color="gray", ls="--", label="Reference + RTM, no network (2.20 cm)")
ax.set_xscale("log"); ax.set_xticks([500, 1000, 2000, 4000]); ax.set_xticklabels(["500", "1000", "2000", "4000"])
ax.set_xlabel("Terrestrial gravity points used"); ax.set_ylabel("GSVS17 ζ STD [cm]"); ax.legend(fontsize=8); ax.grid(alpha=0.3)
sv("fig3_sparse_curve.png"); plt.close(fig)

# (4) Laplace weight ablation (n=1000)
wl = d[d.model.str.contains("FINALwl_")].copy(); wl["w"] = wl.model.str.extract(r"_wl(\d+)_")[0].astype(float)
base1000 = sp[(sp.n == 1000)]
rows = [(0.0, base1000[base1000["mode"] == "ddn"].cm.to_numpy()), (1000.0, base1000[base1000["mode"] == "pinn"].cm.to_numpy())] + [(w, g.cm.to_numpy()) for w, g in wl.groupby("w")]
rows.sort(key=lambda r: r[0])
fig, ax = plt.subplots(figsize=(6, 4.2))
xs = [0.3 if w == 0 else w for w, _ in rows]
for x, (w, v) in zip(xs, rows):
    ax.plot(np.full(len(v), x), v, "o", color="gray", alpha=0.4, ms=4)
ax.errorbar(xs, [v.mean() for _, v in rows], [v.std(ddof=1) for _, v in rows], fmt="s-", color="tab:red", capsize=3)
ax.set_xscale("log"); ax.set_xticks(xs); ax.set_xticklabels(["0 (DDN)" if w == 0 else f"{w:g}" for w, _ in rows])
ax.axhline(2.20, color="gray", ls="--", label="No-network base (2.20 cm)"); ax.legend(fontsize=8)
ax.set_xlabel("Laplace weight $w_L$"); ax.set_ylabel("GSVS17 ζ STD [cm]"); ax.grid(alpha=0.3)
ax.set_title("Laplace-weight ablation, n = 1000 terrestrial points", fontsize=10); sv("fig4_laplace_ablation.png"); plt.close(fig)

# (5) spatial block test, in/out incl. base
bl = d[d.model.str.contains("FINALblk")].copy(); bl["band"] = bl.model.str.extract(r"FINALblk(\d+)_")[0].astype(int)
fig, ax = plt.subplots(1, 2, figsize=(10, 4.2), sharey=True)
bands = sorted(bl.band.unique()); lab = {252: "252–253°E", 253: "253–254°E", 254: "254–255.3°E"}
for k, (col, bcol, ttl) in enumerate((("std_in_cm", "base_in_cm", "GSVS17 stations inside the left-out band"), ("std_out_cm", "base_out_cm", "GSVS17 stations outside the band"))):
    w = 0.25
    for j, b in enumerate(bands):
        g = bl[bl.band == b]
        ax[k].bar(j - w, g[bcol].iloc[0], w, color="gray", label="Base (no network)" if j == 0 else None)
        for i, m in enumerate(("pinn", "ddn")):
            v = g[g["mode"] == m][col]
            ax[k].bar(j + i * w, v.mean(), w, yerr=v.std(ddof=1), capsize=3, color=C[m], label=m.upper() if j == 0 else None)
    ax[k].set_xticks(range(len(bands))); ax[k].set_xticklabels([lab[b] for b in bands]); ax[k].set_title(ttl, fontsize=10); ax[k].grid(alpha=0.3, axis="y")
ax[0].set_ylabel("ζ STD [cm]"); ax[0].legend(fontsize=8); fig.suptitle("Spatial leave-out test (all gravity data in the band removed; 3 seeds)", fontsize=10)
sv("fig5_block_test.png"); plt.close(fig)

# (6) model comparison
items = [("CGS (FFT)", 1.75, "classical"), ("NGS (SHAWG)", 2.47, "classical"), ("ITU LSMHA", 2.94, "classical"), ("ITU LSMSA", 3.05, "classical"),
         ("Ref. + RTM\n(no network)", 2.20, "base"), ("Harmonic\n(point-mass)", 2.55, "ml"),
         ("PINN", d[(d.model.str.contains("FINALea6c4")) & (d["mode"] == "pinn")].cm.mean(), "pinn"),
         ("DDN", d[(d.model.str.contains("FINALea6c4")) & (d["mode"] == "ddn")].cm.mean(), "ddn"),
         ("GBM + GPS/lev.\n(geometric data)", 1.97, "gps")]
colors = dict(classical="tab:green", base="gray", ml="tab:purple", pinn="tab:red", ddn="tab:blue", gps="white")
fig, ax = plt.subplots(figsize=(9, 4.4))
ea = d[d.model.str.contains("FINALea6c4")]
for i, (n, v, k) in enumerate(items):
    err = ea[ea["mode"] == k].cm.std(ddof=1) if k in ("pinn", "ddn") else 0
    ax.bar(i, v, yerr=err or None, capsize=3, color=colors[k], edgecolor="k", hatch="//" if k == "gps" else None)
    ax.text(i, v + 0.05, f"{v:.2f}", ha="center", fontsize=8)
ax.set_xticks(range(len(items))); ax.set_xticklabels([i[0] for i in items], fontsize=8); ax.set_ylabel("GSVS17 ζ STD [cm]"); ax.grid(alpha=0.3, axis="y")
ax.set_title("Model comparison on GSVS17 (222 stations); PINN/DDN: mean ± sd, 10 seeds", fontsize=10); sv("fig6_model_comparison.png"); plt.close(fig)
print("ok", sp.groupby(["mode", "n"]).cm.mean().round(2).to_dict())
