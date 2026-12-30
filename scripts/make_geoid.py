"""Single-network geoid model N on a 1' grid, and every comparison in geoid height. (The grid of the main result, the
local PINN, is written by scripts/local_pinn/make_local_grid.py.)

    python scripts/make_geoid.py                       # recorded final runs (outputs/rerun/runs, seed 0 grid)
    python scripts/make_geoid.py --runs outputs/yeni/runs --grid results/eksik_analizler/PINN_FINAL_EA_s0_grid.npz

Needs the downloaded raw data, the height-anomaly grid written by make_grid.py, the recorded runs and the mark predictions
written by sens_gpsbm.py. Nothing is trained. Writes to results/geoid/:

    PINN_N_1arcmin.isg, N_grid.npz   geoid grid (PINN seed 0; N_base is the grid without the network)
    gsvs17_N.csv                     GSVS17 STD of N: converted at the station, from the geoid grids (ITU 2', others 1'), with
                                     the gridded anomaly, and with the Remmer-corrected control heights
    dalga_boyu_N.csv                 error variance along the line by wavelength band
    izgara_farklari_N.csv            PINN grid minus the published geoid grids
    gpsbm_N.csv                      the historical GPS/levelling marks
    belirsizlik_N.csv                the uncertainty components (uncertainty.py) against the published geoid grids
    N_haritasi.png, N_fark_haritasi.png

This reads GSVS17 (stored predictions and grids only): record it in outputs/gsvs17_bakis_kaydi.md.
"""
import argparse, sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from pinngeoid import geoid as G                                    # noqa: E402
from pinngeoid.io.gravity import read_terrestrial                   # noqa: E402
from pinngeoid.io.gsvs import read_gsvs17                           # noqa: E402
from pinngeoid.isg import read_isg                                  # noqa: E402
from pinngeoid.rtm import read_dem_grd                              # noqa: E402
from scipy.interpolate import RegularGridInterpolator               # noqa: E402

MODELS = {"CGS": "2019_ColFFTDB-CGS2019", "NGS": "2019_ColSHAWG-NGS2019", "ITU LSMHA": "2021_ColLSMHA2021", "ITU LSMSA": "2020_ColLSMSA2020"}
DATES = {"2019_ColFFTDB-CGS2019": "20220518", "2019_ColSHAWG-NGS2019": "20220321", "2021_ColLSMHA2021": "20210420", "2020_ColLSMSA2020": "20210420"}

ap = argparse.ArgumentParser()
ap.add_argument("--raw", default=str(ROOT / "data" / "raw"))
ap.add_argument("--runs", default=str(ROOT / "outputs" / "rerun" / "runs"))
ap.add_argument("--tag", default="FINALea6c4")
ap.add_argument("--grid", default=str(ROOT / "results" / "eksik_analizler" / "PINN_FINAL_EA_s0_grid.npz"))
ap.add_argument("--marks", default=str(ROOT / "outputs" / "duyarlilik" / "gpsbm_marks_FINALea6c4.csv"))
ap.add_argument("--out", default=str(ROOT / "results" / "geoid"))
a = ap.parse_args()
raw, out = Path(a.raw), Path(a.out)
out.mkdir(parents=True, exist_ok=True)
isg = lambda n, kind: raw / f"Colorado_{MODELS[n]}_grav{kind}_{DATES[MODELS[n]]}.isg"
std_cm = lambda x: 100 * np.std(x - x.mean(), ddof=1)

# 1) N - zeta on the grid nodes, and the geoid grid
z = np.load(a.grid)
glat, glon = z["lat"], z["lon"] % 360.0
t = read_terrestrial(raw / "Colorado_gravity_data.dat")
dg = G.bouguer_anomaly(t.lat, t.h_ortho, t.g_mgal)
D = G.bouguer_grid(t.lat.to_numpy(float), np.mod(t.lon.to_numpy(float), 360), dg, glat, glon)
dem, lat0, lon0, d = read_dem_grd(raw / "Colorado_dem.grd")
LA, LO = np.meshgrid(glat, glon, indexing="ij")
fdem = RegularGridInterpolator((lat0 + d * np.arange(dem.shape[0]), lon0 + d * np.arange(dem.shape[1])), dem.astype(float),
                               bounds_error=False, fill_value=None)
H = fdem(np.c_[LA.ravel(), LO.ravel()]).reshape(LA.shape)
sep = G.separation(LA, H, D)
N, N_base = z["zeta"] + sep, z["base"] + sep
np.savez_compressed(out / "N_grid.npz", lat=glat, lon=glon, N=N.astype(np.float32), N_base=N_base.astype(np.float32),
                    sep=sep.astype(np.float32))
G.write_geoid_isg(out / "PINN_N_1arcmin.isg", isg("CGS", "G"), N, "PINN_N_FINAL_EA_s0", "28/12/2026",
                  note=f"Geoid heights refer to W0 = U0 of GRS80. Add {G.IHRS_OFFSET_M:+.3f} m for the IHRS value W0 = 62636853.4 m2/s2.")
print(f"N grid {N.min():.2f} .. {N.max():.2f} m")

# 2) GSVS17 in geoid height. N_obs = h - H_ortho needs no conversion.
gs = read_gsvs17(raw / "GSVS17_FieldData.xlsx")
lat, lon = gs.lat.to_numpy(float), np.mod(gs.lon.to_numpy(float), 360)
H_st, sep_st, N_obs = gs.H_ortho.to_numpy(float), gs.sep_N_minus_zeta.to_numpy(float), gs.N_obs.to_numpy(float)
sep_grid_dg = G.separation(lat, H_st, G.interp(glat, glon, D, lat, lon))     # gridded anomaly: no gravity of the line
runs, base = {}, None
for f in sorted(Path(a.runs).glob(f"*{a.tag}_*/gsvs17_stations.csv")):
    r = pd.read_csv(f)
    assert np.allclose(r.lat, lat), f
    runs.setdefault(f.parent.name.split("_")[0], []).append(r.zeta_pred.to_numpy())
    base = r.zeta_base.to_numpy()
if not {"PINN", "DDN"} <= set(runs):
    raise SystemExit(f"no PINN and DDN runs tagged {a.tag} in {a.runs}")

own_grid = {"Ağsız taban": G.interp(glat, glon, N_base, lat, lon), "PINN": G.interp(glat, glon, N, lat, lon)}
# second orthometric height column of the GSVS17 file (with the Remmer refraction correction) as the control
gr = read_gsvs17(raw / "GSVS17_FieldData.xlsx", ortho="remmer")
sep_r, N_obs_r = gr.sep_N_minus_zeta.to_numpy(float), gr.N_obs.to_numpy(float)
# our model on the coarser 2' nodes of the ITU grids (N - zeta formed at those nodes), for a like-for-like grid comparison
itu = read_isg(isg("ITU LSMHA", "G"))
IA, IO = np.meshgrid(itu.lat, itu.lon % 360, indexing="ij")
H_2m = fdem(np.c_[IA.ravel(), IO.ravel()]).reshape(IA.shape)
D_2m = G.bouguer_grid(t.lat.to_numpy(float), np.mod(t.lon.to_numpy(float), 360), dg, itu.lat, itu.lon % 360)
N_2m = G.interp(glat, glon, z["zeta"], IA.ravel(), IO.ravel()).reshape(IA.shape) + G.separation(IA, H_2m, D_2m)
pinn_2m = std_cm(G.interp(itu.lat, itu.lon % 360, N_2m, lat, lon) - N_obs)
print(f"PINN grid on the 2' ITU nodes: {pinn_2m:.2f} cm")
rows, errors, grid_errors = [], {}, {}
for name, preds in (("Ağsız taban", [base]), ("PINN", runs["PINN"]), ("DDN", runs["DDN"])):
    errors[name] = [p + sep_st - N_obs for p in preds]
    s = np.array([std_cm(e) for e in errors[name]])
    rows.append(dict(cozum=name, istasyonda_cm=s.mean(), tohum_std_cm=s.std(ddof=1) if len(s) > 1 else np.nan, tohum=len(s),
                     izgara_cm=std_cm(own_grid[name] - N_obs) if name in own_grid else np.nan,
                     izgara_2dk_cm=pinn_2m if name == "PINN" else np.nan,
                     izgara_anomalisiyle_cm=np.mean([std_cm(p + sep_grid_dg - N_obs) for p in preds]),
                     remmer_cm=np.mean([std_cm(p + sep_r - N_obs_r) for p in preds])))
for name in MODELS:
    vQ, vG = read_isg(isg(name, "Q")).sample(lat, lon), read_isg(isg(name, "G")).sample(lat, lon)
    grid_errors[name] = [vG - N_obs]
    rows.append(dict(cozum=name, istasyonda_cm=std_cm(vQ + sep_st - N_obs), tohum_std_cm=np.nan, tohum=0,
                     izgara_cm=std_cm(vG - N_obs), izgara_2dk_cm=np.nan,
                     izgara_anomalisiyle_cm=std_cm(vQ + sep_grid_dg - N_obs), remmer_cm=std_cm(vQ + sep_r - N_obs_r)))
table = pd.DataFrame(rows)
table.to_csv(out / "gsvs17_N.csv", index=False, float_format="%.3f")
print(table.round(2).to_string(index=False))

# 3) wavelength content of the errors along the line
dist = np.r_[0.0, np.cumsum(111.2 * np.hypot(np.diff(lat), np.diff(lon) * np.cos(np.radians(lat[1:]))))]


def bands(err, step=1.2):
    x = np.arange(dist[0], dist[-1], step)
    e = np.interp(x, dist, err)
    F, f = np.fft.rfft(e - e.mean()), np.fft.rfftfreq(len(e), step)
    p = 2 * np.abs(F) ** 2 / len(e) ** 2
    if len(e) % 2 == 0:
        p[-1] /= 2
    p[0] = 0
    lam = np.r_[np.inf, 1 / f[1:]]
    return [1e4 * p[(lam > lo_) & (lam <= hi)].sum() for lo_, hi in ((100, np.inf), (30, 100), (10, 30), (0, 10))]


series = {**errors, **grid_errors, "PINN 1' ızgara": [own_grid["PINN"] - N_obs]}
psd = pd.DataFrame([[n, *(v := np.mean([bands(e) for e in es], 0)), v.sum()] for n, es in series.items()],
                   columns=["cozum", ">100 km", "30-100 km", "10-30 km", "<10 km", "toplam_cm2"])
psd.to_csv(out / "dalga_boyu_N.csv", index=False, float_format="%.3f")

# 4) PINN grid against the published geoid grids (nodes all of them cover, mean removed)
V = {n: read_isg(isg(n, "G")).sample(LA.ravel(), LO.ravel()).reshape(LA.shape) for n in MODELS}
common = np.all([np.isfinite(v) for v in V.values()], axis=0)
diffs, rows = {}, []
for n, v in V.items():
    for lab, arr in (("PINN", N), ("Ağsız taban", N_base)):
        dd = 100 * (arr - v)[common]
        dd -= dd.mean()
        rows.append(dict(model=n, cozum=lab, dugum=int(common.sum()), std_cm=dd.std(), maks_cm=np.abs(dd).max()))
    D_ = np.where(common, N - v, np.nan)
    diffs[n] = 100 * (D_ - np.nanmean(D_))
pd.DataFrame(rows).to_csv(out / "izgara_farklari_N.csv", index=False, float_format="%.2f")

# 5) historical GPS/levelling marks (not used in training): N at the marks with the gridded anomaly
m = pd.read_csv(a.marks)
ml, mo, No = m.lat.to_numpy(), np.mod(m.lon.to_numpy(), 360), m.N_obs.to_numpy()
Hm = m.h_ell.to_numpy() - No
sm = G.separation(ml, Hm, G.interp(glat, glon, D, ml, mo))
# gross marks: the same screen as sens_gpsbm.py (5 MAD of the no-network residual with the NGS grids), before any network
use = np.isfinite(m.sep_ngs.to_numpy())
r0 = m.base.to_numpy() - (No - m.sep_ngs.to_numpy())
mad = 1.4826 * np.median(np.abs(r0[use] - np.median(r0[use])))
use &= np.abs(r0 - np.median(r0[use])) < 5 * mad
idx = np.flatnonzero(use)
E = {k: np.array([m[c].to_numpy() + sm - No for c in m.columns if c.startswith(k + "_s")]) for k in ("PINN", "DDN")}
eb = m.base.to_numpy() + sm - No
rows = [dict(cozum="Ağsız taban", std_cm=std_cm(eb[idx]), n=len(idx))]
rows += [dict(cozum=k, std_cm=np.mean([std_cm(e[idx]) for e in E[k]]), n=len(idx)) for k in E]
for n in MODELS:
    v = read_isg(isg(n, "G")).sample(ml, mo)[idx] - No[idx]
    v = v[np.isfinite(v)]
    rows.append(dict(cozum=n, std_cm=std_cm(v), n=len(v)))
pd.DataFrame(rows).to_csv(out / "gpsbm_N.csv", index=False, float_format="%.3f")
print(pd.DataFrame(rows).round(2).to_string(index=False))

# 6) maps
ext = [glon.min() - 360, glon.max() - 360, glat.min(), glat.max()]
asp = 1 / np.cos(np.radians(37.5))
fig, ax = plt.subplots(figsize=(7.5, 5))
im = ax.imshow(N, origin="lower", extent=ext, cmap="viridis", aspect=asp)
ax.plot(lon - 360, lat, "k-", lw=1.0)
plt.colorbar(im, ax=ax, label="N [m]", shrink=0.85)
ax.set_xlabel("boylam"), ax.set_ylabel("enlem"), ax.set_title("PINN jeoit modeli N (1', tide-free); siyah: GSVS17", fontsize=10)
fig.savefig(out / "N_haritasi.png", dpi=200, bbox_inches="tight")
plt.close(fig)
fig, axs = plt.subplots(2, 2, figsize=(12, 8.4))
for ax, (n, v) in zip(axs.ravel(), diffs.items()):
    im = ax.imshow(v, origin="lower", extent=ext, cmap="RdBu_r", vmin=-10, vmax=10, aspect=asp)
    plt.colorbar(im, ax=ax, label="cm")
    ax.plot(lon - 360, lat, "k-", lw=0.8)
    ax.set_title(f"PINN − {n} (ort. çıkarılmış), STD {np.nanstd(v):.2f} cm", fontsize=9)
fig.savefig(out / "N_fark_haritasi.png", dpi=160, bbox_inches="tight")
plt.close(fig)

# 7) uncertainty components (uncertainty.py) in geoid height: the term N - zeta shifts the value, not the components
t = pd.read_csv(ROOT / "outputs" / "uncertainty" / "uncertainty_grid.csv")
ta, to, tH = t.lat.to_numpy(), t.lon.to_numpy() % 360, t.H.to_numpy()
t["N"] = t.pop("zeta") + G.separation(ta, tH, G.interp(glat, glon, D, ta, to))
Q = np.array([read_isg(isg(n, "G")).sample(ta, to) for n in MODELS])
Q = Q - np.nanmean(Q - t.N.to_numpy(), axis=1, keepdims=True)                 # datum offsets removed
t["s_classical"], t["d_classical"] = Q.std(0, ddof=1), t.N - Q.mean(0)
t.to_csv(out / "belirsizlik_N.csv", index=False, float_format="%.6f")
c = t.d_classical - t.d_classical.mean()
v = c.notna()
print(f"uncertainty: median total {100 * t.s_total.median():.2f} cm; all 4 grids on {v.mean():.2f} of nodes; "
      f"within 2 s_total {np.mean(np.abs(c[v]) < 2 * t.s_total[v]):.2f}, without the reference term "
      f"{np.mean(np.abs(c[v]) < 2 * np.hypot(t.s_net, t.s_rtm)[v]):.2f}")
