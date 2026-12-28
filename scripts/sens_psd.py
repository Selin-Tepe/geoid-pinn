"""Power by wavelength: GSVS17 errors along the line, and model differences on the grid. Nothing is selected from it.

    python scripts/sens_psd.py --runs outputs/rerun/runs --tag FINALea6c4

Line: errors resampled every 1.2 km, mean removed, variance split by Fourier band (the bands add up to the variance).
Grid: 36-39 N, 251-257 E (area all grids cover), plane removed, Hann window, radial bands of the 2-D spectrum, window-power normalised.
This replaces the exploratory, unnormalised results/eksik_analizler/B3_duzeltme_psd.csv.
"""
import argparse, sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np, pandas as pd, torch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(ROOT / "scripts"))
from pinngeoid import conventions as C               # noqa: E402
from pinngeoid.coords import geodetic_to_ecef        # noqa: E402
from pinngeoid.io.gsvs import read_gsvs17            # noqa: E402
from pinngeoid.isg import read_isg                   # noqa: E402
import make_figures as MF                            # noqa: E402

RAW = ROOT / "data" / "raw"
MODELS = {"CGS": "Colorado_2019_ColFFTDB-CGS2019_gravQ_20220518.isg", "NGS": "Colorado_2019_ColSHAWG-NGS2019_gravQ_20220321.isg",
          "ITU LSMHA": "Colorado_2021_ColLSMHA2021_gravQ_20210420.isg", "ITU LSMSA": "Colorado_2020_ColLSMSA2020_gravQ_20210420.isg"}
BANDS = (("> 100 km", 100.0, np.inf), ("30-100 km", 30.0, 100.0), ("10-30 km", 10.0, 30.0), ("< 10 km", 0.0, 10.0))


def line_bands(dist, err, step=1.2):
    x = np.arange(dist[0], dist[-1], step)
    e = np.interp(x, dist, err); e = e - e.mean()
    F = np.fft.rfft(e)
    f = np.fft.rfftfreq(len(e), step)
    p = 2 * np.abs(F) ** 2 / len(e) ** 2
    if len(e) % 2 == 0:
        p[-1] /= 2
    p[0] = 0
    lam = np.r_[np.inf, 1 / f[1:]]
    return {n: 1e4 * p[(lam > lo) & (lam <= hi)].sum() for n, lo, hi in BANDS}, (lam[1:], 1e4 * p[1:])


def grid_bands(field, lat, lon):
    A = np.c_[np.ones(field.size), np.repeat(lat, len(lon)), np.tile(lon, len(lat))]
    f = field.ravel() - A @ np.linalg.lstsq(A, field.ravel(), rcond=None)[0]
    f = f.reshape(field.shape)
    w = np.outer(np.hanning(len(lat)), np.hanning(len(lon)))
    P = np.abs(np.fft.fft2(f * w)) ** 2 / (f.size * (w ** 2).sum())          # sums to the (windowed) variance
    ky = np.fft.fftfreq(len(lat), 111.2 * (lat[1] - lat[0]))
    kx = np.fft.fftfreq(len(lon), 111.2 * np.cos(np.radians(lat.mean())) * (lon[1] - lon[0]))
    k = np.hypot(ky[:, None], kx[None, :])
    lam = np.where(k > 0, 1 / np.maximum(k, 1e-12), np.inf)
    P[0, 0] = 0
    return {n: 1e4 * P[(lam > lo) & (lam <= hi)].sum() for n, lo, hi in BANDS}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", default=str(ROOT / "outputs" / "rerun" / "runs"))
    ap.add_argument("--tag", default="FINALea6c4")
    ap.add_argument("--processed", default=str(ROOT / "data" / "processed" / "e6c4"))
    ap.add_argument("--grid", default=str(ROOT / "results" / "eksik_analizler" / "PINN_FINAL_EA_s0_grid.npz"))
    ap.add_argument("--out", default=str(ROOT / "outputs" / "duyarlilik"))
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)

    g = read_gsvs17(RAW / "GSVS17_FieldData.xlsx")
    lat, lon, obs = g["lat"].to_numpy(float), np.mod(g["lon"].to_numpy(float), 360), g["zeta_obs"].to_numpy(float)
    step = 111.2 * np.hypot(np.diff(lat), np.diff(lon) * np.cos(np.radians(lat[1:])))
    dist = np.r_[0.0, np.cumsum(step)]
    errs = {}
    for d in sorted(Path(a.runs).glob(f"*{a.tag}_*_s*")):
        f = d / "gsvs17_stations.csv"
        if f.exists():
            t = pd.read_csv(f)
            errs.setdefault("PINN" if d.name.startswith("PINN") else "DDN", []).append(t["zeta_pred"].to_numpy(float) - obs)
            base = t["zeta_base"].to_numpy(float)
    errs["base"] = [base - obs]
    for n, f in MODELS.items():
        errs[n] = [read_isg(RAW / f).sample(lat, lon) - obs]
    rows, curves = [], {}
    for n, es in errs.items():
        res = [line_bands(dist, e) for e in es]
        rows.append(dict(model=n, seeds=len(es), **{b: float(np.mean([r[0][b] for r in res])) for b, *_ in BANDS}))
        curves[n] = (res[0][1][0], np.mean([r[1][1] for r in res], axis=0))
    L = pd.DataFrame(rows); L["total_cm2"] = L[[b for b, *_ in BANDS]].sum(axis=1)
    L.to_csv(out / "psd_gsvs17_bantlar.csv", index=False)

    z = np.load(a.grid)
    glat, glon = z["lat"], z["lon"]
    proc = Path(a.processed)
    LA, LO = np.meshgrid(glat, glon, indexing="ij")
    h = z["base"].ravel() * 0.0
    from scipy.interpolate import RegularGridInterpolator
    from pinngeoid.rtm import read_dem_grd
    dem, lat0, lon0, dd = read_dem_grd(RAW / "Colorado_dem.grd")
    h = RegularGridInterpolator((lat0 + dd * np.arange(dem.shape[0]), lon0 + dd * np.arange(dem.shape[1])), dem.astype(float),
                                bounds_error=False, fill_value=None)(np.c_[LA.ravel(), LO.ravel()]) - 19.0
    fields = {"base": z["base"]}
    for mode in ("PINN", "DDN"):
        d = sorted(Path(a.runs).glob(f"{mode}*{a.tag}_{mode.lower()}_s0_*"))[0]
        net = MF.load_net(d, proc, "cpu")
        rel = torch.as_tensor(np.column_stack(geodetic_to_ecef(LA.ravel(), LO.ravel(), h)) - net.centre, dtype=torch.float32)
        with torch.no_grad():
            t = torch.cat([net.model(rel[i:i + 20000]).reshape(-1) for i in range(0, len(rel), 20000)]).double().numpy()
        fields[mode] = z["base"] + (t / C.normal_gravity_at_height(LA.ravel(), h)).reshape(LA.shape)
    print("check: PINN s0 grid minus stored grid, max |d| [mm] =", round(1000 * float(np.abs(fields["PINN"] - z["zeta"]).max()), 4))
    iy, ix = (glat >= 36) & (glat <= 39), (glon >= 251) & (glon <= 257)
    sub = lambda v: v[np.ix_(iy, ix)]
    for n, f in MODELS.items():
        q = read_isg(RAW / f).sample(LA.ravel(), LO.ravel()).reshape(LA.shape)
        if np.isfinite(sub(q)).all():
            fields[n] = q
        else:
            print(f"{n}: grid does not cover the whole box, skipped ({np.isfinite(sub(q)).mean():.1%})")
    pairs = [("PINN", "base"), ("DDN", "base"), ("PINN", "DDN"), ("PINN", "CGS"), ("base", "CGS"), ("PINN", "NGS"), ("base", "NGS"),
             ("PINN", "ITU LSMSA"), ("CGS", "NGS")]
    rows = []
    for p, q in pairs:
        if p in fields and q in fields:
            b = grid_bands(sub(fields[p] - fields[q]), glat[iy], glon[ix])
            rows.append(dict(difference=f"{p} - {q}", **b, total_cm2=sum(b.values())))
    G = pd.DataFrame(rows); G.to_csv(out / "psd_izgara_farklari.csv", index=False)
    pd.set_option("display.width", 200)
    print(L.round(3).to_string(index=False)); print(G.round(3).to_string(index=False))

    fig, ax = plt.subplots(figsize=(8, 4.8))
    for n in ("base", "PINN", "DDN", "CGS", "NGS"):
        lam, p = curves[n]
        k = 7                                                       # running mean over neighbouring frequencies, for reading only
        ax.loglog(lam[k // 2:-(k // 2)], np.convolve(p, np.ones(k) / k, "valid"), label=n, lw=1.2)
    ax.set_xlabel("dalga boyu (km)"); ax.set_ylabel("güç (cm², frekans başına)"); ax.invert_xaxis(); ax.legend()
    ax.set_title("GSVS17 farklarının (model − gözlem) spektrumu, 7 noktalık yumuşatma")
    fig.tight_layout(); fig.savefig(out / "psd_gsvs17.png", dpi=150)


if __name__ == "__main__":
    main()
