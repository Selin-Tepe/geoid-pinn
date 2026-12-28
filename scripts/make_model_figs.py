"""Modelling figures (English labels, 300 dpi): topography, RTM effect, EIGEN-6C4 contribution, residual gravity, produced quasi-geoid (2D + 3D),
differences to CGS/NGS/ITU, learned correction. Uses the grid written by make_grid.py (DRAFT = one seed until the 10-seed set is final).
    python scripts/make_model_figs.py --grid results/eksik_analizler/PINN_FINAL_EA_s0_grid.npz --out /mnt/project-files/tez_sekiller
"""
import argparse, sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import cm
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from pinngeoid.isg import read_isg                                  # noqa: E402
from pinngeoid.rtm import RtmConfig, RtmModel, read_dem_grd          # noqa: E402
ap = argparse.ArgumentParser(); ap.add_argument("--grid", required=True); ap.add_argument("--out", required=True); ap.add_argument("--suffix", default="")
ap.add_argument("--stations", default=None, help="gsvs17_stations.csv for the survey-line overlay")
a = ap.parse_args(); out = Path(a.out); out.mkdir(parents=True, exist_ok=True); S = a.suffix
g = np.load(a.grid); lat, lon = g["lat"], g["lon"] - 360; shape = g["zeta"].shape
ext = [lon.min(), lon.max(), lat.min(), lat.max()]
asp = 1 / np.cos(np.radians(37.5))
stn = pd.read_csv(a.stations) if a.stations else None
def line(ax):
    if stn is not None: ax.plot(stn.lon - 360, stn.lat, "k-", lw=1.0)
def fig_map(arr, title, label, name, cmap="viridis", sym=False, vmin=None, vmax=None):
    fig, ax = plt.subplots(figsize=(7.5, 5))
    if sym: vmax = vmax or np.nanpercentile(np.abs(arr), 99); vmin = -vmax
    im = ax.imshow(arr, origin="lower", extent=ext, cmap=cmap, vmin=vmin, vmax=vmax, aspect=asp); line(ax)
    plt.colorbar(im, ax=ax, label=label, shrink=0.85); ax.set_xlabel("Longitude [deg]"); ax.set_ylabel("Latitude [deg]"); ax.set_title(title, fontsize=10)
    fig.savefig(out / name, dpi=300, bbox_inches="tight"); plt.close(fig)

# DEM
z, lat0, lon0, d = read_dem_grd(ROOT / "data" / "raw" / "Colorado_dem.grd")
k = 8; zz = z[: z.shape[0] // k * k, : z.shape[1] // k * k].reshape(z.shape[0] // k, k, z.shape[1] // k, k).mean((1, 3))
la_d = lat0 + d * (np.arange(zz.shape[0]) * k + k / 2); lo_d = lon0 + d * (np.arange(zz.shape[1]) * k + k / 2) - 360
fig, ax = plt.subplots(figsize=(7.5, 5))
im = ax.imshow(zz, origin="lower", extent=[lo_d.min(), lo_d.max(), la_d.min(), la_d.max()], cmap="terrain", aspect=asp); line(ax)
plt.colorbar(im, ax=ax, label="Elevation [m] (SRTM)", shrink=0.85); ax.set_xlabel("Longitude [deg]"); ax.set_ylabel("Latitude [deg]"); ax.set_title("SRTM topography (3\" DEM, block-averaged)", fontsize=10)
fig.savefig(out / f"fig_topography{S}.png", dpi=300, bbox_inches="tight"); plt.close(fig)

# RTM zeta and EIGEN-6C4 contribution
cache = ROOT / "results" / "eksik_analizler" / "rtm_zeta_grid.npy"
LA, LO = np.meshgrid(lat, g["lon"], indexing="ij")
if cache.exists(): zr = np.load(cache)
else:
    from scipy.interpolate import RegularGridInterpolator
    rtm = RtmModel.from_dem(ROOT / "data" / "raw" / "Colorado_dem.grd", RtmConfig(rho=2400, ref_window_arcmin=7.5))
    f = RegularGridInterpolator((lat0 + d * np.arange(z.shape[0]), lon0 + d * np.arange(z.shape[1])), z.astype(float), bounds_error=False, fill_value=None)
    la, lo = LA.ravel(), LO.ravel(); H = f(np.column_stack([la, lo])); Hs = rtm.station_height(la, lo, H)
    zr = np.concatenate([rtm.zeta(la[i:i + 20000], lo[i:i + 20000], Hs[i:i + 20000], height="orthometric") for i in range(0, len(la), 20000)]).reshape(shape)
    np.save(cache, zr)
fig_map(100 * (zr - zr.mean()), "RTM height-anomaly effect ζ_RTM (ρ = 2400 kg/m³, 7.5′ reference surface; mean removed)", "cm", f"fig_rtm_effect{S}.png", cmap="RdBu_r", sym=True)
ze = g["base"] - zr
fig_map(ze, "EIGEN-6C4 (degree 2190) height anomaly at the terrain surface", "m", f"fig_eigen6c4_zeta{S}.png", cmap="viridis")

# residual gravity
obs = pd.read_parquet(ROOT / "data" / "processed" / "e6c4" / "observations.parquet"); obs = obs[~obs.outlier]
fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
for axx, kind, ttl, vm in zip(ax, ("terrestrial", "airborne"), ("Terrestrial", "Airborne (GRAV-D)"), (15, 8)):
    o = obs[obs.kind == kind]; sc = axx.scatter(o.lon - 360, o.lat, c=o.res_mgal, s=0.6, cmap="RdBu_r", vmin=-vm, vmax=vm, rasterized=True)
    plt.colorbar(sc, ax=axx, label="mGal"); axx.set_title(f"{ttl} residual gravity after removing EIGEN-6C4 + RTM (std {o.res_mgal.std():.1f} mGal)", fontsize=9)
    axx.set_xlabel("Longitude [deg]"); axx.set_aspect(asp)
ax[0].set_ylabel("Latitude [deg]"); fig.savefig(out / f"fig_residual_gravity{S}.png", dpi=300, bbox_inches="tight"); plt.close(fig)

# produced quasi-geoid 2D + 3D
zeta = g["zeta"]
fig_map(zeta, f"Produced PINN quasi-geoid ζ (1′ grid, tide-free){' - DRAFT, one seed' if S else ''}", "ζ [m]", f"fig_pinn_quasigeoid_2d{S}.png", cmap="viridis")
fig = plt.figure(figsize=(8.5, 6)); ax = fig.add_subplot(projection="3d")
st = 6; X, Y = np.meshgrid(lon[::st], lat[::st])
surf = ax.plot_surface(X, Y, zeta[::st, ::st], cmap="viridis", linewidth=0, antialiased=True, rcount=100, ccount=100)
ax.set_xlabel("Lon [deg]"); ax.set_ylabel("Lat [deg]"); ax.view_init(32, -62); ax.set_box_aspect((1.5, 1, 0.5))
fig.colorbar(surf, shrink=0.55, pad=0.1, label="ζ [m]"); ax.set_title("Produced PINN quasi-geoid, 3-D view", fontsize=10); fig.savefig(out / f"fig_pinn_quasigeoid_3d{S}.png", dpi=300, bbox_inches="tight"); plt.close(fig)

# learned correction
c = 100 * (g["corr"] - g["corr"].mean())
fig_map(c, f"Network correction ζ_PINN − ζ_base (mean removed; std {c.std():.2f} cm, max |c| {np.abs(c).max():.2f} cm)", "cm", f"fig_pinn_minus_base{S}.png", cmap="RdBu_r", sym=True)

# differences to published models on the common area
models = {"CGS (FFT)": "Colorado_2019_ColFFTDB-CGS2019_gravQ_20220518.isg", "NGS (SHAWG)": "Colorado_2019_ColSHAWG-NGS2019_gravQ_20220321.isg",
          "ITU LSMHA": "Colorado_2021_ColLSMHA2021_gravQ_20210420.isg", "ITU LSMSA": "Colorado_2020_ColLSMSA2020_gravQ_20210420.isg"}
V = {n: read_isg(ROOT / "data" / "raw" / f).sample(LA.ravel(), LO.ravel()).reshape(shape) for n, f in models.items()}
common = np.all([np.isfinite(v) for v in V.values()], axis=0)
rows = []; fig, axs = plt.subplots(2, 2, figsize=(12, 8.4))
for axx, (n, v) in zip(axs.ravel(), V.items()):
    for lab, arr in (("PINN", zeta), ("base", g["base"])):
        dd = (arr - v)[common]; dd = dd - dd.mean(); rows.append(dict(model=n, vs=lab, n_nodes=int(common.sum()), std_cm=100 * dd.std(), max_abs_cm=100 * np.abs(dd).max()))
    D = np.where(common, zeta - v, np.nan); D = 100 * (D - np.nanmean(D))
    r = [x for x in rows if x["model"] == n and x["vs"] == "PINN"][0]
    im = axx.imshow(D, origin="lower", extent=ext, cmap="RdBu_r", vmin=-10, vmax=10, aspect=asp); plt.colorbar(im, ax=axx, label="cm")
    axx.set_title(f"PINN − {n}: std {r['std_cm']:.2f} cm, max |Δ| {r['max_abs_cm']:.1f} cm", fontsize=9)
    if stn is not None: axx.plot(stn.lon - 360, stn.lat, "k-", lw=0.8)
fig.suptitle("Differences to published models (common area, means removed)" + (" - DRAFT, one seed" if S else ""), fontsize=11)
fig.savefig(out / f"fig_diff_vs_published{S}.png", dpi=300, bbox_inches="tight"); plt.close(fig)
pd.DataFrame(rows).to_csv(ROOT / "results" / "eksik_analizler" / f"B6_fark_ortak_alan{S}.csv", index=False)
print(pd.DataFrame(rows).round(2).to_string())
