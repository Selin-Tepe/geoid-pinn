"""Synthesise the T / dT/dr level cache (same grid as the thesis) for another GGM. Usage: synth_field.py GFC OUT.npz
Zero-tide models are converted to tide-free by adding 4.1736e-9 to C20 (fully normalised; k20=0.3, IERS 2010)."""
import sys, time
sys.path.insert(0, "/home/user/geoid-pinn/src")
import numpy as np
from pinngeoid import ggm
from pinngeoid.pipeline import load_region
from pinngeoid.residuals import RefbField
gfc, out = sys.argv[1], sys.argv[2]
rc = load_region("colorado")
g = ggm.read_gfc(gfc, nmax=2190)
if g.tide_system == "zero-tide":
    g.cnm[2, 0] += 4.1736e-9; g.tide_system = "tide-free"
    print("converted zero-tide -> tide-free", flush=True)
lv = rc["levels"]; step = lv["grid_step_arcmin"] / 60.0
lats = np.arange(rc["lat"][0] - lv["lat_margin"], rc["lat"][1] + lv["lat_margin"] + 1e-9, step)
lons = np.arange(rc["lon"][0] - lv["lon_margin"], rc["lon"][1] + lv["lon_margin"] + 1e-9, step)
heights = np.arange(lv["h_min"], lv["h_max"] + 1e-9, lv["step"])
T = np.empty((len(heights), len(lats), len(lons))); dT = np.empty_like(T); t0 = time.time()
for i, h in enumerate(heights):
    T[i], dT[i] = ggm.synthesize_grid(g, lats, lons, h, nmax=2190, batch=100)
    print(f"{g.name} level {i+1}/{len(heights)} {time.time()-t0:.0f}s", flush=True)
RefbField(heights, lats, lons, T, dT, g.tide_system).save(out)
