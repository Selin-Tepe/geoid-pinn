"""B6 + A1 map: write the PINN quasi-geoid on the 1' ISG grid, the learned correction field, and difference maps/stats vs the ready-made ISG models.

    python scripts/make_grid.py --run 'PINN_A_nall_s0_*FINALea6c4_pinn_s0*' [--runs outputs/rerun/runs] [--processed e6c4]
No GSVS17 involved (grid + other published models only).
"""
import argparse, sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(ROOT / "scripts"))
import torch                                                       # noqa: E402
from pinngeoid import conventions as C                              # noqa: E402
from pinngeoid.coords import geodetic_to_ecef                       # noqa: E402
from pinngeoid.isg import read_isg                                  # noqa: E402
from pinngeoid.rtm import RtmConfig, RtmModel                       # noqa: E402
import make_figures as MF                                           # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--run", required=True); ap.add_argument("--runs", default=str(ROOT / "outputs" / "rerun" / "runs"))
ap.add_argument("--processed", default="e6c4"); ap.add_argument("--out", default=str(ROOT / "results" / "eksik_analizler"))
ap.add_argument("--name", default="PINN_FINAL_EA_s0")
a = ap.parse_args()
out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
MF.RUNS = Path(a.runs)
proc = ROOT / "data" / "processed" / a.processed
pred = MF.load_net(MF.run_dir(a.run), proc, "cpu")
pred.rtm_zeta = None
ref = read_isg(ROOT / "data" / "raw" / "Colorado_2019_ColFFTDB-CGS2019_gravQ_20220518.isg")
lat, lon = ref.lat, ref.lon % 360.0
LA, LO = np.meshgrid(lat, lon, indexing="ij")
la, lo = LA.ravel(), LO.ravel()
rtm = RtmModel.from_dem(ROOT / "data" / "raw" / "Colorado_dem.grd", RtmConfig(rho=2400, ref_window_arcmin=7.5))
# ground height: DEM (orthometric) at the node; ellipsoidal height ~ H + zeta (zeta ~ -19 m here; 1 m error is irrelevant for zeta)
from pinngeoid.rtm import read_dem_grd
z, lat0, lon0, d = read_dem_grd(ROOT / "data" / "raw" / "Colorado_dem.grd")
from scipy.interpolate import RegularGridInterpolator
fdem = RegularGridInterpolator((lat0 + d * np.arange(z.shape[0]), lon0 + d * np.arange(z.shape[1])), z.astype(float), bounds_error=False, fill_value=None)
H = fdem(np.column_stack([la, lo]))
h = H - 19.0
print("grid", LA.shape, "H range", H.min(), H.max())
Hs = rtm.station_height(la, lo, H)
zr = np.concatenate([rtm.zeta(la[i:i + 20000], lo[i:i + 20000], Hs[i:i + 20000], height="orthometric") for i in range(0, len(la), 20000)])
base = np.concatenate([pred.field.eval(la[i:i + 20000], lo[i:i + 20000], h[i:i + 20000])[0] / C.normal_gravity_at_height(la[i:i + 20000], h[i:i + 20000]) for i in range(0, len(la), 20000)]) + zr
x, y, zz = geodetic_to_ecef(la, lo, h)
rel = torch.as_tensor(np.column_stack([x, y, zz]) - pred.centre, dtype=torch.float32)
with torch.no_grad():
    t = torch.cat([pred.model(rel[i:i + 20000]).reshape(-1) for i in range(0, len(rel), 20000)]).double().numpy()
corr = t / C.normal_gravity_at_height(la, h)
zeta = base + corr
shape = LA.shape
np.savez_compressed(out / f"{a.name}_grid.npz", lat=lat, lon=lon, zeta=zeta.reshape(shape), base=base.reshape(shape), corr=corr.reshape(shape))
# ISG writer (same grid definition as the CGS file)
txt = open(ROOT / "data" / "raw" / "Colorado_2019_ColFFTDB-CGS2019_gravQ_20220518.isg", encoding="latin-1").read()
head = txt[:txt.index("end_of_head")]
head = head.replace("model name     : ColFFTDB-CGS2019", f"model name     : {a.name}").replace("model year     : 2019", "model year     : 2026").replace("creation date  =  18/05/2022", "creation date  =  28/12/2026")
head = head.replace("ColFFTDB-CGS2019", a.name)
grid = zeta.reshape(shape)[::-1]            # N-to-S
body = "\n".join(" ".join(f"{v:10.4f}" for v in row) for row in grid)
(out / f"{a.name}_1arcmin.isg").write_text(head + "end_of_head ==================================================\n" + body + "\n", encoding="latin-1")
print("wrote ISG")

# difference to published models (mean removed, whole grid and inside the training window rows)
P = ["P", out]
rows = []
for nm, f in (("CGS_FFTDB", "Colorado_2019_ColFFTDB-CGS2019_gravQ_20220518.isg"), ("NGS_SHAWG", "Colorado_2019_ColSHAWG-NGS2019_gravQ_20220321.isg"),
              ("ITU_LSMHA", "Colorado_2021_ColLSMHA2021_gravQ_20210420.isg"), ("ITU_LSMSA", "Colorado_2020_ColLSMSA2020_gravQ_20210420.isg")):
    g = read_isg(ROOT / "data" / "raw" / f)
    v = g.sample(la, lo)
    ok = np.isfinite(v)
    for lab, arr in (("PINN", zeta), ("taban(EIGEN-6C4+RTM)", base)):
        dd = (arr - v)[ok]
        rows.append(dict(model=nm, vs=lab, n=int(ok.sum()), mean_cm=100 * dd.mean(), std_cm=100 * dd.std(), p99_abs_cm=100 * np.percentile(np.abs(dd - dd.mean()), 99)))
    if nm == "CGS_FFTDB":
        dcgs = (zeta - v).reshape(shape)
        dcgs = dcgs - np.nanmean(dcgs)
tab = pd.DataFrame(rows); tab.to_csv(out / "B6_ISG_fark_istatistik.csv", index=False)
print(tab.round(2).to_string())

# figures
ext = [lon.min() - 360, lon.max() - 360, lat.min(), lat.max()]
gs = pd.read_csv(next(Path(a.runs).glob(a.run.replace("*", "*") + "/gsvs17_stations.csv")))
c = 100 * (corr.reshape(shape) - np.mean(corr))
fig, ax = plt.subplots(1, 2, figsize=(13, 4.6))
im = ax[0].imshow(c, origin="lower", extent=ext, cmap="RdBu_r", vmin=-np.percentile(np.abs(c), 99), vmax=np.percentile(np.abs(c), 99), aspect="auto")
ax[0].plot(gs["lon"] - 360, gs["lat"], "k-", lw=0.8); plt.colorbar(im, ax=ax[0], label="cm"); ax[0].set_title(f"Ağın öğrendiği düzeltme c = ζ_PINN − ζ_taban (ort. çıkarılmış), STD {c.std():.2f} cm\nsiyah: GSVS17 hattı")
ax[0].set_xlabel("boylam"); ax[0].set_ylabel("enlem")
im = ax[1].imshow(100 * dcgs, origin="lower", extent=ext, cmap="RdBu_r", vmin=-10, vmax=10, aspect="auto")
plt.colorbar(im, ax=ax[1], label="cm"); ax[1].set_title("ζ_PINN − ζ_CGS (ort. çıkarılmış)"); ax[1].set_xlabel("boylam")
fig.tight_layout(); fig.savefig(out / "A1_duzeltme_haritasi.png", dpi=160)
# spectral content of c along the GSVS17 line is in analyze_stations; here: radial PSD of the correction field
from numpy.fft import fft2, fftshift
f = corr.reshape(shape) - np.mean(corr)
F = np.abs(fft2(f * np.outer(np.hanning(shape[0]), np.hanning(shape[1])))) ** 2
ky = np.fft.fftfreq(shape[0], d=1.0) * 1 ; kx = np.fft.fftfreq(shape[1], d=1.0)
km_per_arcmin = 1.852 * 1.0
KY, KX = np.meshgrid(ky, kx, indexing="ij"); K = np.hypot(KY, KX / np.cos(np.radians(37.5))) / km_per_arcmin     # cycles per km
bins = np.logspace(np.log10(1 / 400), np.log10(1 / 4), 14)
idx = np.digitize(K.ravel(), bins)
psd = [F.ravel()[idx == i].mean() if (idx == i).any() else np.nan for i in range(1, len(bins))]
pd.DataFrame(dict(wavelength_km=1 / np.sqrt(bins[:-1] * bins[1:]), psd=psd)).to_csv(out / "B3_duzeltme_psd.csv", index=False)
print("done")
