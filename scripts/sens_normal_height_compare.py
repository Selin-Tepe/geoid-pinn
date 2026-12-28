"""Compare the retrained (normal-height anomalies) runs with the same seeds of the reported setting, at the GSVS17 stations.

    python scripts/sens_normal_height_compare.py

Runs: run_stage_to.py --stage FINAL_EA --out outputs/sens_nh --tagsuffix _nh --extra --processed data/processed/e6c4_nh
and the same stage without the last two options into outputs/sens_nh_ref (seed 0, to check that this machine reproduces outputs/rerun).
"""
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def sd(x):
    return 100 * float(np.std(x - x.mean(), ddof=1))


def stations(base, mode, seed, suffix=""):
    d = [p for p in (ROOT / base / "runs").glob(f"{mode.upper()}*FINALea6c4_{mode}_s{seed}{suffix}_*")]
    if len(d) != 1:
        raise SystemExit(f"{base}: {mode} s{seed}: {len(d)} runs")
    return pd.read_csv(d[0] / "gsvs17_stations.csv")


def main():
    rows = []
    for mode in ("pinn", "ddn"):
        for s in (0, 1, 2):
            a, b = stations("outputs/rerun", mode, s), stations("outputs/sens_nh", mode, s, "_nh")
            obs = a["zeta_obs"].to_numpy()
            d = (b["zeta_pred"] - a["zeta_pred"]).to_numpy()
            row = dict(mode=mode, seed=s, std_reported_cm=sd(a["zeta_pred"] - obs), std_normal_height_cm=sd(b["zeta_pred"] - obs),
                       prediction_change_std_cm=sd(d), prediction_change_mean_cm=100 * float(d.mean()))
            if s == 0:
                r = stations("outputs/sens_nh_ref", mode, 0)
                row["repeat_of_reported_std_cm"] = sd((r["zeta_pred"] - a["zeta_pred"]).to_numpy())
            rows.append(row)
    T = pd.DataFrame(rows)
    T.to_csv(ROOT / "outputs" / "duyarlilik" / "normal_yukseklik.csv", index=False)
    print(T.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
