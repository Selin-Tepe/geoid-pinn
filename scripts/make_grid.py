"""Write the PINN height anomaly (the intermediate quantity) on the 1' ISG grid and the learned correction field.
make_geoid.py turns this grid into the geoid model N.

    python scripts/make_grid.py --run 'PINN_A_nall_s0_*FINALea6c4_pinn_s0*' [--runs outputs/rerun/runs] [--processed e6c4]
No GSVS17 score is computed (the line is only drawn on the map).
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

# figures
ext = [lon.min() - 360, lon.max() - 360, lat.min(), lat.max()]
gs = pd.read_csv(next(Path(a.runs).glob(a.run + "/gsvs17_stations.csv")))
c = 100 * (corr.reshape(shape) - np.mean(corr))
fig, ax = plt.subplots(figsize=(7, 4.6))
im = ax.imshow(c, origin="lower", extent=ext, cmap="RdBu_r", vmin=-np.percentile(np.abs(c), 99), vmax=np.percentile(np.abs(c), 99), aspect="auto")
ax.plot(gs["lon"] - 360, gs["lat"], "k-", lw=0.8); plt.colorbar(im, ax=ax, label="cm"); ax.set_title(f"Ağın öğrendiği düzeltme c = N_PINN − N_taban (ort. çıkarılmış), STD {c.std():.2f} cm\nsiyah: GSVS17 hattı", fontsize=10)
ax.set_xlabel("boylam"); ax.set_ylabel("enlem")
fig.tight_layout(); fig.savefig(out / "A1_duzeltme_haritasi.png", dpi=160)
# radial PSD of the correction field (exploratory, not used in the thesis)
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
