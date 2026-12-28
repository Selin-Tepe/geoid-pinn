"""Sensitivity: DDN with a gradient penalty at n = 1000 terrestrial points (the sparse case where the unconstrained DDN is weak).

    python scripts/sens_gp.py

The weight is chosen on the hold-out blocks only (train.py --tune, GSVS17 not read); the chosen weight is then run with 5 seeds and the
FINAL_SPARSE n=1000 settings, and scored on GSVS17 once per seed.
"""
import os, re, subprocess, sys
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import tune_sweep as T                                   # noqa: E402

COMMON = [c for c in T.COMMON if c != "--tune"]
OUT = ROOT / "outputs" / "sens_gp"


def run(extra, tag, out, tune):
    cmd = [sys.executable, str(ROOT / "scripts" / "train.py"), *COMMON, *extra, "--tag", tag, "--out", str(out)] + (["--tune"] if tune else [])
    o = subprocess.run(cmd, capture_output=True, text=True, env={**os.environ, "PYTHONIOENCODING": "utf-8"})
    lines = [l for l in o.stdout.splitlines() if "GSVS17 zeta STD" in l or "val misfit" in l or "already done" in l]
    if o.returncode or not lines:
        raise SystemExit(f"{tag} failed: {o.stderr[-800:]}")
    print(f"[{tag}] {lines[-1].split(': ', 1)[-1]}", flush=True)
    return lines[-1]


def main():
    rows = []
    for w in (0.0, 0.01, 0.1, 1.0, 10.0):
        extra = T._fe("ddn", 1000, 0, *(["--w-gp", str(w)] if w else []))
        line = run(extra, f"gp_tune_{w:g}", OUT / "tune", tune=True)
        rows.append(dict(w_gp=w, val_misfit=float(re.search(r"val misfit ([0-9.]+)", line).group(1))))
    S = pd.DataFrame(rows)
    best = float(S[S.w_gp > 0].sort_values("val_misfit").iloc[0]["w_gp"])
    out = ROOT / "outputs" / "duyarlilik"; out.mkdir(parents=True, exist_ok=True)
    S.assign(chosen=S.w_gp == best).to_csv(out / "ddn_gradyan_cezasi_agirlik.csv", index=False)
    print("chosen w_gp", best, flush=True)
    for s in range(5):
        run(T._fe("ddn", 1000, s, "--w-gp", str(best)), f"SENS_GP_ddn_n1000_s{s}", OUT, tune=False)


if __name__ == "__main__":
    main()
