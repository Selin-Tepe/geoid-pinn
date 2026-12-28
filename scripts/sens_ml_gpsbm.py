"""Sensitivity: the ML-on-GPS/levelling result with the marks near GSVS17 removed (same code path as ml_residual.py --route gpsbm).

    python scripts/sens_ml_gpsbm.py

--exclude 0 reproduces the reported setting; 5 drops marks within 5 km of any GSVS17 station. Nothing is appended to results.parquet.
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd, yaml
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(ROOT / "scripts"))
from pinngeoid import conventions as C                                   # noqa: E402
from pinngeoid.evaluate import std_after_mean_removal                    # noqa: E402
from pinngeoid.io.gpsbm import read_gpsbm                                # noqa: E402
from pinngeoid.io.gsvs import read_gsvs17                                # noqa: E402
from pinngeoid.predictors import GridPredictor                           # noqa: E402
from pinngeoid.residuals import RefbField                                # noqa: E402
from pinngeoid.rtm import RtmConfig, RtmModel                            # noqa: E402
from pinngeoid.splits import block_ids                                   # noqa: E402
from ml_residual import feats, select, RAW                               # noqa: E402

PROC = ROOT / "data" / "processed" / "e6c4"


def main():
    cfg = yaml.safe_load(open(ROOT / "configs/data_sources.yaml"))
    field = RefbField.load(PROC / "refb_levels.npz")
    gs = read_gsvs17(RAW / "GSVS17_FieldData.xlsx")
    lat, lon, h = (gs[k].to_numpy(float) for k in ("lat", "lon", "h_ell"))
    base = field.zeta(lat, lon, h) + pd.read_parquet(PROC / "gsvs17_rtm_zeta.parquet")["zeta_rtm"].to_numpy()
    gb = read_gpsbm(RAW / "Colorado_GPSBM_v2.2_08Feb18.txt")
    gb = gb[(gb.lat > 35.0) & (gb.lat < 40.0) & (gb.lon > 250.0) & (gb.lon < 258.0)].reset_index(drop=True)
    bl, bo, bh = (gb[k].to_numpy(float) for k in ("lat", "lon", "h_ell"))
    ngs = cfg["comparison_models"]["NGS_SHAWG"]
    sep = GridPredictor.from_file(RAW / Path(ngs["G"]).name, "G", "g").geoid(bl, bo, bh) - GridPredictor.from_file(RAW / Path(ngs["Q"]).name, "Q", "q").zeta(bl, bo, bh)
    rtm = RtmModel.from_dem(RAW / "Colorado_dem.grd", RtmConfig(rho=2400, ref_window_arcmin=7.5))
    r = gb.N_obs.to_numpy() - sep - (field.zeta(bl, bo, bh) + rtm.zeta(bl, bo, rtm.station_height(bl, bo, gb.H_navd88.to_numpy()), height="orthometric"))
    ok = np.isfinite(r)
    ok &= np.abs(r - np.median(r[ok])) < 5 * 1.4826 * np.median(np.abs(r[ok] - np.median(r[ok])))
    kx = lambda la, lo: np.c_[la * 111.2, np.mod(lo, 360) * 111.2 * np.cos(np.radians(37.5))]
    dist = cKDTree(kx(lat, lon)).query(kx(bl, bo))[0]
    rows = []
    for excl in (0.0, 5.0, 30.0):
        keep = ok & (dist > excl)
        print(f"exclude {excl} km: {int(keep.sum())} marks", flush=True)
        y = 100 * (r[keep] - r[keep].mean())
        models = select(feats(bl[keep], bo[keep], bh[keep]), y, block_ids(bl[keep], bo[keep], 0.5), n_gpr=2000)
        for name, m in models.items():
            zc = m.predict(feats(lat, lon, h)) / 100.0
            std = std_after_mean_removal(base + zc - gs["zeta_obs"].to_numpy())[0]
            rows.append(dict(exclude_km=excl, n_marks=int(keep.sum()), model=name, gsvs17_std_cm=100 * std, correction_std_cm=100 * zc.std(),
                             base_std_cm=100 * std_after_mean_removal(base - gs["zeta_obs"].to_numpy())[0]))
    T = pd.DataFrame(rows)
    out = ROOT / "outputs" / "duyarlilik"; out.mkdir(parents=True, exist_ok=True)
    T.to_csv(out / "ml_gpsbm_yakin_noktasiz.csv", index=False)
    print(T.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
