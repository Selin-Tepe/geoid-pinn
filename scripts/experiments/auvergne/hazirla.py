"""Remove step for Auvergne (mirrors scripts/prepare.py of the repository).

    python hazirla.py check             # scaled Legendre recursion == repository recursion
    python hazirla.py field NMAX        # reference field level cache
    python hazirla.py residuals NMAX    # RTM, residual gravity, outliers, terrain ceiling, RTM zeta at the control points
"""
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

import ortak as O
from pinngeoid import conventions as C, ggm
from pinngeoid.io.dem import coarsen_max
from pinngeoid.qc import local_outliers
from pinngeoid.residuals import RefbField, terrestrial_residual
from pinngeoid.rtm import RtmConfig, RtmModel

_G = {}


def check():
    orig = ggm.harmonic_sums
    g = ggm.read_gfc(O.RAW / "EIGEN-6C4.gfc", nmax=2190)
    for nmax, lats in ((2190, [35.0, 37.5]), (1080, [43.0, 46.0, 49.2])):
        lats = np.array(lats); lons = np.array([-1.0, 3.0, 7.0])
        ggm.harmonic_sums = orig
        a = ggm.synthesize_grid(g, lats, lons, 500.0, nmax=nmax)
        ggm.harmonic_sums = O.harmonic_sums_scaled
        b = ggm.synthesize_grid(g, lats, lons, 500.0, nmax=nmax)
        print(f"nmax={nmax} lats={lats.tolist()}: max |dT| {np.abs(a[0] - b[0]).max():.2e} m2/s2, "
              f"max |d(dT/dr)| {np.abs(a[1] - b[1]).max() / C.MGAL:.2e} mGal (T ~ {np.abs(a[0]).max():.0f})", flush=True)


def _init(nmax):
    O.use_scaled_legendre()
    _G["g"] = ggm.read_gfc(O.RAW / "EIGEN-6C4.gfc", nmax=nmax)


def _level(job):
    h, lats, lons, nmax = job
    return ggm.synthesize_grid(_G["g"], lats, lons, h, nmax=nmax, batch=100)


def field(nmax):
    t0 = time.time()
    rc = O.RC; lv = rc["levels"]; step = lv["grid_step_arcmin"] / 60.0
    lats = np.arange(rc["lat"][0] - lv["lat_margin"], rc["lat"][1] + lv["lat_margin"] + 1e-9, step)
    lons = np.arange(rc["lon"][0] - lv["lon_margin"], rc["lon"][1] + lv["lon_margin"] + 1e-9, step)
    heights = np.arange(lv["h_min"], lv["h_max"] + 1e-9, lv["step"])
    T = np.empty((len(heights), len(lats), len(lons))); dT = np.empty_like(T)
    tide = ggm.read_gfc(O.RAW / "EIGEN-6C4.gfc", nmax=2).tide_system
    with ProcessPoolExecutor(4, initializer=_init, initargs=(nmax,)) as ex:
        jobs = [(h, lats, lons - O.LON_SHIFT, nmax) for h in heights]           # synthesis at TRUE longitude
        for i, (a, b) in enumerate(ex.map(_level, jobs)):
            T[i], dT[i] = a, b
            print(f"level {i + 1}/{len(heights)} ({time.time() - t0:.0f} s)", flush=True)
    out = O.proc_dir(nmax); out.mkdir(parents=True, exist_ok=True)
    RefbField(heights, lats, lons, T, dT, tide).save(out / "refb_levels.npz")
    print("field done", nmax, tide)


def read_dem():
    path = O.RAW / "H_msl_cgiar_v3.dtm"
    with open(path, "rb", buffering=0) as f:
        lat_min, lat_max = map(float, f.readline().split())
        lon_min, lon_max = map(float, f.readline().split())
        f.readline()
        z = np.fromfile(f, sep=" ", dtype=np.float32)
    d = 1.0 / 1200.0
    nlat, nlon = int(round((lat_max - lat_min) / d)) + 1, int(round((lon_max - lon_min) / d)) + 1
    assert z.size == nlat * nlon, (z.size, nlat, nlon)
    z = z.reshape(nlat, nlon)[::-1].copy()
    print(f"DEM {z.shape}, min {z.min():.0f} max {z.max():.0f}", flush=True)
    z[z < -100] = 0.0                                   # void / sea codes
    return z, lat_min, lon_min + O.LON_SHIFT, d


def gravity():
    t = pd.read_csv(O.RAW / "GRAVI_V3.PTS", sep=r"\s+", header=None,
                    names=["id", "lat", "lon", "H_normal", "H", "h_ell", "g", "dg_fa"])
    t["lon"] = t["lon"] + O.LON_SHIFT
    t["g_mgal"] = t["g"] * 1e5
    return t


def residuals(nmax):
    t0 = time.time()
    out = O.proc_dir(nmax)
    fld = RefbField.load(out / "refb_levels.npz")
    z, lat0, lon0, d = read_dem()
    rtm = RtmModel(z, lat0, lon0, d, RtmConfig(rho=O.RHO, ref_window_arcmin=O.SETUPS[nmax]["window"], n_geoid_m=O.N_GEOID))
    ter = gravity()
    lat, lon, H = (ter[k].to_numpy(float) for k in ("lat", "lon", "H"))
    g = ter["g_mgal"].to_numpy() + 0.874 - 9.9e-5 * H + 3.56e-9 * H ** 2                 # atmosphere, as for Colorado
    r, h = terrestrial_residual(fld, lat, lon, H, g, rtm=rtm)
    dh = h - ter["h_ell"].to_numpy()
    print(f"check: h_used - h_file mean {dh.mean():.2f} m std {dh.std():.2f} m; |H - H_normal| max {np.abs(H - ter['H_normal']).max():.3f} m")
    obs = pd.DataFrame(dict(kind="terrestrial", lat=lat, lon=lon, h_ell=h, res_mgal=r))
    obs["res"] = obs["res_mgal"] * C.MGAL
    obs["rtm"] = "applied"
    obs["outlier"] = local_outliers(obs["lat"], obs["lon"], obs["res_mgal"])
    obs["grp"] = -1
    obs.to_parquet(out / "observations.parquet", index=False)
    q = obs.loc[~obs["outlier"], "res_mgal"]
    print(f"terrestrial n={len(obs)}, outliers {int(obs['outlier'].sum())}; residual mean {q.mean():+.2f} std {q.std():.2f} mGal")
    la, lo = lat0 + d * np.arange(z.shape[0]), lon0 + d * np.arange(z.shape[1])
    la2, lo2, zb = coarsen_max(la, lo, z, 20)
    np.savez_compressed(out / "dem_ceiling.npz", lat=la2, lon=lo2, z=zb)
    p = O.read_points()
    zt = rtm.zeta(p["lat"].to_numpy(), p["lon"].to_numpy(),
                  rtm.station_height(p["lat"].to_numpy(), p["lon"].to_numpy(), p["H"].to_numpy()), height="orthometric")
    p[["id", "lat", "lon", "h_ell"]].assign(zeta_rtm=zt).to_csv(out / "points_rtm.csv", index=False)
    # evaluation grid of the closed loop: target area, 0.15 deg, on the ground
    gla, glo = np.meshgrid(np.arange(45.05, 47.0, 0.15), np.arange(O.TARGET["lon"][0] + 0.05, O.TARGET["lon"][1], 0.15), indexing="ij")
    gla, glo = gla.ravel(), glo.ravel()
    gh = rtm.station_height(gla, glo, np.zeros_like(gla)) + O.N_GEOID
    pd.DataFrame(dict(lat=gla, lon=glo, h_ell=gh)).to_csv(out / "grid.csv", index=False)
    print(f"done in {time.time() - t0:.0f} s -> {out}")


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "check":
        check()
    else:
        {"field": field, "residuals": residuals}[cmd](int(sys.argv[2]))
