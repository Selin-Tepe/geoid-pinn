"""Fig. 7: train / validation data-misfit curves on the 2190 reference (FINAL_E: spatial block hold-out with early stopping), seeds 0-1."""
import sys, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
for a, mode, col in zip(ax, ("PINN", "DDN"), ("tab:red", "tab:blue")):
    for s, ls_a in ((0, 1.0), (1, 0.55)):
        d = next((ROOT / "outputs" / "rerun_e" / "runs").glob(f"{mode}_*FINALe6c4_{mode.lower()}_s{s}_*"))
        lg = pd.read_csv(d / "log.csv"); best = int(lg.step[lg.val_misfit.idxmin()])
        a.plot(lg.step, lg.train_misfit, color=col, alpha=ls_a, lw=1.2, label=f"train, seed {s}")
        a.plot(lg.step, lg.val_misfit, "--", color=col, alpha=ls_a, lw=1.2, label=f"validation, seed {s} (best step {best})")
        a.axvline(best, color=col, alpha=0.3 * ls_a, lw=0.8)
    a.axhline(1.0, color="gray", lw=0.8, ls=":"); a.set_title(mode); a.set_xlabel("Training step"); a.legend(fontsize=7); a.grid(alpha=0.3)
ax[0].set_ylabel("Gravity data misfit (scaled by training residual std)")
fig.suptitle("Training and validation misfit, EIGEN-6C4 (degree 2190) + RTM, spatial block hold-out", fontsize=10)
fig.tight_layout(); fig.savefig(sys.argv[1], dpi=300, bbox_inches="tight")
