"""Residual data with another RTM setting, from an already prepared set (same observations, flags and survey groups).

    python scripts/rtm_variants.py --name r200 --radius 200           # outer prism radius 200 km
    python scripts/rtm_variants.py --name sharp185 --cut 18.5         # sharp reference surface (Section 4.4)

Writes data/processed/<name>/{observations.parquet, gsvs17_rtm_zeta.parquet, refb_levels.npz, dem_ceiling.npz}.
GSVS17 positions and heights are read, its observed values are not.
"""
import argparse, shutil, sys, time
from pathlib import Path

import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(ROOT / "scripts"))
from pinngeoid import conventions as C                                              # noqa: E402
from pinngeoid.io.gravity import read_gravd, read_terrestrial                        # noqa: E402
from pinngeoid.io.gsvs import read_gsvs17                                            # noqa: E402
from pinngeoid.pipeline import load_region                                          # noqa: E402
from pinngeoid.residuals import RefbField, airborne_residual, terrestrial_residual   # noqa: E402
from pinngeoid.rtm import RtmConfig, RtmModel                                        # noqa: E402
from prepare import gsvs17_rtm_zeta                                                  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--name", required=True)
ap.add_argument("--base", default="e6c4")
ap.add_argument("--radius", type=float, default=60.0, help="outer radius of the prism integration [km]")
ap.add_argument("--cut", type=float, default=None, help="sharp reference surface, cut wavelength [km]")
ap.add_argument("--density", type=float, default=2400.0)
a = ap.parse_args()
t0 = time.time()
rc = load_region("colorado"); raw = ROOT / "data/raw"
base, out = ROOT / "data/processed" / a.base, ROOT / "data/processed" / a.name
out.mkdir(parents=True, exist_ok=True)
field = RefbField.load(base / "refb_levels.npz")
rtm = RtmModel.from_dem(raw / rc["raw_files"]["dem"],
                        RtmConfig(rho=a.density, ref_window_arcmin=7.5, r_far_m=1000.0 * a.radius, cut_km=a.cut))
obs = pd.read_parquet(base / "observations.parquet")
ter = read_terrestrial(raw / rc["raw_files"]["terrestrial"])
H = ter["h_ortho"].to_numpy()
ter["g_mgal"] = ter["g_mgal"] + 0.874 - 9.9e-5 * H + 3.56e-9 * H ** 2       # atmosphere, as in prepare.py
air = read_gravd(raw / rc["raw_files"]["airborne"])
air = air[air["lat"].between(*rc["lat"]) & air["lon"].between(*rc["lon"])]
r_t, h_t = terrestrial_residual(field, ter["lat"].to_numpy(), ter["lon"].to_numpy(), H,
                                ter["g_mgal"].to_numpy(), rtm=rtm)
r_a = airborne_residual(field, air["lat"].to_numpy(), air["lon"].to_numpy(),
                        air["h_ell"].to_numpy(), air["g_mgal"].to_numpy(), rtm=rtm)
assert len(obs) == len(ter) + len(air) and np.allclose(obs["lat"][:len(ter)], ter["lat"])
obs["res_mgal"] = np.r_[r_t, r_a]
obs["res"] = obs["res_mgal"] * C.MGAL
obs.to_parquet(out / "observations.parquet", index=False)
gs = read_gsvs17(raw / rc["raw_files"]["gsvs17"])
pd.DataFrame(dict(lat=gs["lat"], lon=gs["lon"], zeta_rtm=gsvs17_rtm_zeta(rtm, gs))).to_parquet(
    out / "gsvs17_rtm_zeta.parquet", index=False)
for f in ("refb_levels.npz", "dem_ceiling.npz"):
    shutil.copy(base / f, out / f)
ok = ~obs["outlier"]
for k, d in obs[ok].groupby("kind"):
    print(f"{k:12s} residual std {d['res_mgal'].std():.3f} mGal")
print(f"done in {time.time() - t0:.0f} s -> {out}")
