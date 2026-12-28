"""Indirect check of whether EIGEN-6C4 already contains information from the terrestrial gravity used in training.

    python scripts/sens_eigen_overlap.py

EIGEN-6C4's surface data are not published point by point, so no overlap percentage can be computed. Two indirect tests, both against
GRAV-D airborne gravity (flown 2017, later than the model, so not in it):
 1) band test: how large is the model's own short-wavelength signal (n > 300, beyond what GOCE/GRACE resolve) along the flight lines,
    compared with the disagreement model - airborne there?
 2) residual test: terrestrial residual (obs - EIGEN - RTM), continued upward to flight height (planar FFT), against the airborne
    residual on the same points, block averaged.
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.ndimage import distance_transform_edt

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from pinngeoid import ggm                            # noqa: E402
from pinngeoid.io.gravity import read_terrestrial    # noqa: E402
from pinngeoid.residuals import RefbField            # noqa: E402

PROC = ROOT / "data" / "processed" / "e6c4"
OUT = ROOT / "outputs" / "duyarlilik"
STEP = 2 / 60
LAT0, LAT1, LON0, LON1 = 35.0, 40.0, 250.0, 258.0
NY, NX = 150, 240
DY, DX = 111.2 * STEP, 111.2 * STEP * np.cos(np.radians(37.5))          # km
MGAL = 1e-5


def cell(lat, lon):
    i = np.clip(((lat - LAT0) / STEP).astype(int), 0, NY - 1)
    j = np.clip(((np.mod(lon, 360) - LON0) / STEP).astype(int), 0, NX - 1)
    return i, j


def upward(grid, dz_km):
    pad = 60
    g = np.pad(grid, pad, mode="reflect")
    ky, kx = np.fft.fftfreq(g.shape[0], DY), np.fft.fftfreq(g.shape[1], DX)
    k = 2 * np.pi * np.hypot(ky[:, None], kx[None, :])
    return np.real(np.fft.ifft2(np.fft.fft2(g) * np.exp(-k * dz_km)))[pad:-pad, pad:-pad]


def block_means(lat, lon, size, *vals):
    key = (np.floor(lat / size).astype(int) * 100000 + np.floor(np.mod(lon, 360) / size).astype(int))
    u, inv, n = np.unique(key, return_inverse=True, return_counts=True)
    keep = n >= 20
    return [np.bincount(inv, weights=v)[keep] / n[keep] for v in vals]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    obs = pd.read_parquet(PROC / "observations.parquet")
    obs = obs[~obs["outlier"]]
    air, ter = obs[obs["kind"] == "airborne"], obs[obs["kind"] == "terrestrial"]
    la, lo, ha, ra = (air[k].to_numpy(float) for k in ("lat", "lon", "h_ell", "res_mgal"))

    # 1) band test
    field = RefbField.load(PROC / "refb_levels.npz")
    g300 = ggm.read_gfc(ROOT / "data" / "raw" / "EIGEN-6C4.gfc", nmax=300)
    hs = np.arange(5000.0, 8001.0, 500.0)
    lats, lons = np.arange(34.9, 40.11, 5 / 60), np.arange(249.9, 258.11, 5 / 60)
    T = np.empty((len(hs), len(lats), len(lons))); dT = np.empty_like(T)
    for i, h in enumerate(hs):
        T[i], dT[i] = ggm.synthesize_grid(g300, lats, lons, h)
    low = RefbField(hs, lats, lons, T, dT, g300.tide_system)
    lon360 = np.mod(lo, 360)
    hi_band = -(field.eval(la, lon360, ha)[1] - low.eval(la, lon360, ha)[1]) / MGAL          # disturbance, n > 300
    rows = []

    def sd(x):
        return float(np.std(x - x.mean()))
    rows.append(dict(test="band", quantity="EIGEN n>300 signal along flights", size="points", n=len(ra), std_mgal=sd(hi_band)))
    rows.append(dict(test="band", quantity="airborne - EIGEN - RTM", size="points", n=len(ra), std_mgal=sd(ra)))
    rows.append(dict(test="band", quantity="airborne - EIGEN(n<=300) - RTM", size="points", n=len(ra), std_mgal=sd(ra + hi_band)))

    # 2) residual test
    lt, ot, rt = (ter[k].to_numpy(float) for k in ("lat", "lon", "res_mgal"))
    ht = float(ter["h_ell"].mean())
    rt = rt - rt.mean()
    i, j = cell(lt, ot)
    s, n = np.zeros((NY, NX)), np.zeros((NY, NX))
    np.add.at(s, (i, j), rt); np.add.at(n, (i, j), 1)
    have = n > 0
    dist, (ii, jj) = distance_transform_edt(~have, sampling=(DY, DX), return_indices=True)
    grid = np.where(have, s / np.maximum(n, 1), 0.0)[ii, jj]
    dzs = np.arange(2.5, 6.01, 0.5)
    ups = np.array([upward(grid, dz) for dz in dzs])
    ai, aj = cell(la, lo)
    dz = np.clip((ha - ht) / 1000.0, dzs[0], dzs[-1])
    k = np.clip(((dz - dzs[0]) / 0.5).astype(int), 0, len(dzs) - 2)
    w = (dz - dzs[k]) / 0.5
    tup = (1 - w) * ups[k, ai, aj] + w * ups[k + 1, ai, aj]
    near = dist[ai, aj] <= 10.0
    print(f"airborne points within 10 km of terrestrial data: {near.mean():.1%}; mean height difference {dz.mean():.2f} km", flush=True)
    for size in (0.1, 0.25, 0.5, 1.0):
        t, a = block_means(la[near], lo[near], size, tup[near], ra[near])
        t, a = t - t.mean(), a - a.mean()
        for q, v in (("terrestrial residual, upward continued", t), ("airborne residual", a), ("airborne minus terrestrial", a - t)):
            rows.append(dict(test="residual", quantity=q, size=f"{size} deg", n=len(a), std_mgal=sd(v)))
        rows.append(dict(test="residual", quantity="correlation(terrestrial, airborne)", size=f"{size} deg", n=len(a), corr=float(np.corrcoef(t, a)[0, 1])))

    yr = read_terrestrial(ROOT / "data" / "raw" / "Colorado_gravity_data.dat")["year"]
    known = yr[yr != 9999]
    print(f"measurement year: {len(known)} points dated {known.min()}-{known.max()}, {int((yr == 9999).sum())} unknown (9999): "
          "no post-EGM2008 subset can be formed")
    print("terrestrial std at points (mGal):", round(sd(rt), 2), "| airborne point std:", round(sd(ra), 2))
    T_ = pd.DataFrame(rows); T_.to_csv(OUT / "eigen_ortusme.csv", index=False)
    print(T_.to_string(index=False))


if __name__ == "__main__":
    main()
