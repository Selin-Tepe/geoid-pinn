"""Sensitivity: terrestrial gravity anomalies with normal gravity at the normal height instead of the orthometric height.

    python scripts/sens_normal_height.py          # writes data/processed/e6c4_nh (input for a retraining run)

residuals.terrestrial_residual evaluates gamma at H (orthometric). The correct height is H* = H + (N - zeta), so the anomaly changes by
+0.3086 mGal/m * (N - zeta), with N - zeta from the simple Bouguer anomaly of the same point (same formula as for GSVS17).
"""
import shutil, sys
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from pinngeoid.io.gravity import read_terrestrial                  # noqa: E402
from pinngeoid.io.gsvs import ortho_normal_separation              # noqa: E402

SRC, DST = ROOT / "data" / "processed" / "e6c4", ROOT / "data" / "processed" / "e6c4_nh"

obs = pd.read_parquet(SRC / "observations.parquet")
raw = read_terrestrial(ROOT / "data" / "raw" / "Colorado_gravity_data.dat")
t = obs["kind"] == "terrestrial"
assert t.sum() == len(raw) and np.allclose(obs.loc[t, "lat"], raw["lat"]) and np.allclose(np.mod(obs.loc[t, "lon"], 360), np.mod(raw["lon"], 360))
sep = ortho_normal_separation(raw["lat"], raw["h_ortho"], raw["g_mgal"])
d = 0.3086 * sep                                                    # mGal
print(f"N - zeta at terrestrial points: mean {sep.mean():.3f} m, std {sep.std():.3f} m; anomaly change: mean {d.mean():.3f}, std {d.std():.3f} mGal")
obs.loc[t, "res_mgal"] += d
obs.loc[t, "res"] += 1e-5 * d
DST.mkdir(parents=True, exist_ok=True)
for f in SRC.iterdir():
    if f.name != "observations.parquet" and f.is_file():
        shutil.copy(f, DST / f.name)
obs.to_parquet(DST / "observations.parquet", index=False)
