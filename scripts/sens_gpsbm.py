"""Sensitivity: second check of the final models on the historical GPS/levelling marks (not GSVS17, not used in training).

    python scripts/sens_gpsbm.py --runs outputs/rerun/runs --tag FINALea6c4

zeta_obs(mark) = h_ell - H_NAVD88 - (N - zeta), with N - zeta taken from the NGS grids (G - Q; 3x6 deg, as in the ML route) or from
the CGS grids (G - Q; whole region). Gross marks (5 MAD of the no-network residual) are dropped once, before any network is looked at.
From GSVS17 only the station POSITIONS are read (to drop marks near the line).
"""
import argparse, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(ROOT / "scripts"))
from pinngeoid.io.gpsbm import read_gpsbm            # noqa: E402
from pinngeoid.io.gsvs import read_gsvs17            # noqa: E402
from pinngeoid.isg import read_isg                   # noqa: E402
from pinngeoid.residuals import RefbField            # noqa: E402
from pinngeoid.rtm import RtmConfig, RtmModel        # noqa: E402
import make_figures as MF                            # noqa: E402

RAW = ROOT / "data" / "raw"
MODELS = {"CGS": "Colorado_2019_ColFFTDB-CGS2019_grav{}_20220518.isg", "NGS": "Colorado_2019_ColSHAWG-NGS2019_grav{}_20220321.isg",
          "ITU LSMHA": "Colorado_2021_ColLSMHA2021_grav{}_20210420.isg", "ITU LSMSA": "Colorado_2020_ColLSMSA2020_grav{}_20210420.isg"}


def sd(x):
    return 100 * float(np.std(x - x.mean(), ddof=1))


def detrend(x, lat, lon):
    A = np.c_[np.ones_like(lat), lat - lat.mean(), lon - lon.mean()]
    return x - A @ np.linalg.lstsq(A, x, rcond=None)[0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", default=str(ROOT / "outputs" / "rerun" / "runs"))
    ap.add_argument("--tag", default="FINALea6c4")
    ap.add_argument("--processed", default=str(ROOT / "data" / "processed" / "e6c4"))
    ap.add_argument("--out", default=str(ROOT / "outputs" / "duyarlilik"))
    ap.add_argument("--B", type=int, default=4000)
    a = ap.parse_args()
    proc, out = Path(a.processed), Path(a.out); out.mkdir(parents=True, exist_ok=True)
    gb = read_gpsbm(RAW / "Colorado_GPSBM_v2.2_08Feb18.txt")
    lat, lon, h = gb["lat"].to_numpy(float), np.mod(gb["lon"].to_numpy(float), 360), gb["h_ell"].to_numpy(float)
    N_obs = gb["N_obs"].to_numpy(float)
    field = RefbField.load(proc / "refb_levels.npz")
    rtm = RtmModel.from_dem(RAW / "Colorado_dem.grd", RtmConfig(rho=2400, ref_window_arcmin=7.5))
    zr = rtm.zeta(lat, lon, rtm.station_height(lat, lon, gb["H_navd88"].to_numpy(float)), height="orthometric")
    pred = {"base": field.zeta(lat, lon, h) + zr}
    MF.RUNS = Path(a.runs)
    nets = {}
    for d in sorted(Path(a.runs).glob(f"*{a.tag}_*_s*")):
        if not (d / "model.pt").exists():
            continue
        mode = "PINN" if d.name.startswith("PINN") else "DDN"
        seed = int(d.name.split(f"{a.tag}_")[1].split("_s")[1].split("_")[0])
        net = MF.load_net(d, proc, "cpu"); net.rtm_zeta = None
        nets[(mode, seed)] = net.zeta(lat, lon, h) + zr
    seeds = {m: sorted(s for (mm, s) in nets if mm == m) for m in ("PINN", "DDN")}
    print("runs:", seeds)
    cls_q = {n: read_isg(RAW / f.format("Q")).sample(lat, lon) for n, f in MODELS.items()}
    sep = {k: read_isg(RAW / MODELS[k].format("G")).sample(lat, lon) - cls_q[k] for k in ("NGS", "CGS")}
    gs = read_gsvs17(RAW / "GSVS17_FieldData.xlsx")          # positions only
    kx = lambda la, lo: np.c_[la * 111.2, np.mod(lo, 360) * 111.2 * np.cos(np.radians(37.5))]
    dist = cKDTree(kx(gs["lat"].to_numpy(float), gs["lon"].to_numpy(float))).query(kx(lat, lon))[0]

    marks = pd.DataFrame(dict(pid=gb["pid"], lat=lat, lon=lon, h_ell=h, N_obs=N_obs, sep_ngs=sep["NGS"], sep_cgs=sep["CGS"], km_to_gsvs17=dist, **pred))
    for (m, s), v in nets.items():
        marks[f"{m}_s{s}"] = v
    marks.to_csv(out / f"gpsbm_marks_{a.tag}.csv", index=False)

    rows, boot_rows = [], []
    rng = np.random.default_rng(0)
    cgs_in = np.where(np.isfinite(sep["NGS"]), sep["CGS"], np.nan)          # CGS separation on the NGS-grid marks only
    for sep_name, sv in (("NGS", sep["NGS"]), ("CGS_same_marks", cgs_in), ("CGS", sep["CGS"])):
        obs = N_obs - sv
        r0 = pred["base"] - obs
        ok = np.isfinite(r0)
        mad = 1.4826 * np.median(np.abs(r0[ok] - np.median(r0[ok])))
        gross = ok & (np.abs(r0 - np.median(r0[ok])) >= 5 * mad)
        common = ok & ~gross
        for sub, m in (("all", common), ("no_near_line_5km", common & (dist > 5.0))):
            for trend in (False, True):
                f = (lambda x: detrend(x, lat[m], lon[m])) if trend else (lambda x: x)
                stat = lambda z: sd(f(z[m] - obs[m]))
                row = dict(sep=sep_name, subset=sub, plane_removed=trend, n=int(m.sum()), n_gross=int(gross.sum()), base=stat(pred["base"]))
                for mode in ("PINN", "DDN"):
                    v = [stat(nets[(mode, s)]) for s in seeds[mode]]
                    row[mode], row[mode + "_sd"], row[mode + "_seeds"] = float(np.mean(v)), float(np.std(v, ddof=1)) if len(v) > 1 else np.nan, len(v)
                for n, v in cls_q.items():          # classical grids, on the marks they cover
                    mm = m & np.isfinite(v)
                    d_ = v[mm] - obs[mm]
                    row[n], row[n + "_n"] = sd(detrend(d_, lat[mm], lon[mm]) if trend else d_), int(mm.sum())
                rows.append(row)
            # paired spatial-block bootstrap (0.5 deg blocks), seed-mean STD differences, raw (plane not removed)
            idx = np.flatnonzero(m)
            key = np.floor(lat[idx] / 0.5).astype(int) * 10000 + np.floor(lon[idx] / 0.5).astype(int)
            blocks = [idx[key == k] for k in np.unique(key)]
            E = {mode: np.array([nets[(mode, s)] - obs for s in seeds[mode]]) for mode in ("PINN", "DDN")}
            eb = pred["base"] - obs

            def st(ii):
                sds = lambda X: (100 * np.std(X[:, ii] - X[:, ii].mean(1, keepdims=True), axis=1, ddof=1)).mean()
                return [sds(E["PINN"]) - sd(eb[ii]), sds(E["DDN"]) - sds(E["PINN"])]
            full = st(idx)
            B = np.array([st(np.concatenate([blocks[k] for k in rng.integers(0, len(blocks), len(blocks))])) for _ in range(a.B)])
            for j, name in enumerate(("PINN - base", "DDN - PINN")):
                lo_, hi_ = np.percentile(B[:, j], [2.5, 97.5])
                boot_rows.append(dict(sep=sep_name, subset=sub, n=int(m.sum()), n_blocks=len(blocks), diff=name, cm=full[j], lo95=lo_, hi95=hi_))
    # size of the network terms at the marks (std over marks, seed mean), on the NGS-grid marks
    m = np.isfinite(sep["NGS"])
    for mode in ("PINN", "DDN"):
        print(f"{mode} - base at the marks: std {np.mean([sd(nets[(mode, s)][m] - pred['base'][m]) for s in seeds[mode]]):.2f} cm")
    print(f"DDN - PINN at the marks (same seed): std {np.mean([sd(nets[('DDN', s)][m] - nets[('PINN', s)][m]) for s in seeds['PINN']]):.2f} cm")
    T = pd.DataFrame(rows); T.to_csv(out / f"gpsbm_std_{a.tag}.csv", index=False)
    Bt = pd.DataFrame(boot_rows); Bt.to_csv(out / f"gpsbm_bootstrap_{a.tag}.csv", index=False)
    pd.set_option("display.width", 250)
    print(T[["sep", "subset", "plane_removed", "n", "n_gross", "base", "PINN", "PINN_sd", "DDN", "DDN_sd", "CGS", "NGS", "ITU LSMHA", "ITU LSMSA"]].round(2).to_string(index=False))
    print(Bt.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
