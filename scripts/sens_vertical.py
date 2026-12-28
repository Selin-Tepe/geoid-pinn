"""Sensitivity: geoid/quasigeoid separation and permanent-tide system in the GSVS17 comparison (no model is changed).

    python scripts/sens_vertical.py --runs outputs/rerun/runs --tag FINALea6c4

1) zeta_obs = N_obs - (N - zeta): the reported numbers use a simple Bouguer separation (rho 2670, no terrain correction). Here the
   separation is replaced by (a) the exact Helmert -> normal height conversion of the levelled heights, which is how the Colorado
   experiment defines zeta at GSVS17 (h - H^N), and (b) the separation of the CGS and NGS grids (G - Q), which include terrain terms.
2) Tide system: any inconsistency between data sets is, to first order, alpha * W_T(lat)/g with W_T from Makinen (arXiv:2006.08440),
   |alpha| <= 1 + k = 1.3 for mean-tide vs tide-free geoid heights. Only the latitude variation enters a mean-removed STD.
"""
import argparse, sys
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from pinngeoid import conventions as C               # noqa: E402
from pinngeoid.io.gsvs import read_gsvs17            # noqa: E402
from pinngeoid.isg import read_isg                   # noqa: E402

RAW = ROOT / "data" / "raw"
MODELS = {"CGS": "Colorado_2019_ColFFTDB-CGS2019_grav{}_20220518.isg", "NGS": "Colorado_2019_ColSHAWG-NGS2019_grav{}_20220321.isg",
          "ITU LSMHA": "Colorado_2021_ColLSMHA2021_grav{}_20210420.isg", "ITU LSMSA": "Colorado_2020_ColLSMSA2020_grav{}_20210420.isg"}


def sd(x):
    return 100 * float(np.std(x - x.mean(), ddof=1))


def tide_shape(lat):
    s2 = np.sin(np.radians(lat)) ** 2
    return (0.9722 - 2.8841 * s2 - 0.0195 * s2 ** 2) / 9.8          # W_T / g [m]


def normal_height_from_helmert(lat, H, g_mgal):
    """H^N = C / mean normal gravity, with C = H * (g + 0.0424 H) (Helmert mean gravity, mGal/m)."""
    cnum = H * (g_mgal + 0.0424 * H)
    a, f, m = 6378137.0, 1 / 298.257222101, 0.00344978600308          # GRS80
    g0 = C.normal_gravity_at_height(lat, 0 * lat) / C.MGAL
    HN = H.copy()
    for _ in range(5):
        HN = cnum / (g0 * (1 - (1 + f + m - 2 * f * np.sin(np.radians(lat)) ** 2) * HN / a + (HN / a) ** 2))
    return HN


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", default=str(ROOT / "outputs" / "rerun" / "runs"))
    ap.add_argument("--tag", default="FINALea6c4")
    ap.add_argument("--out", default=str(ROOT / "outputs" / "duyarlilik"))
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    g = read_gsvs17(RAW / "GSVS17_FieldData.xlsx")
    lat, lon = g["lat"].to_numpy(float), np.mod(g["lon"].to_numpy(float), 360)
    obs0, sep0 = g["zeta_obs"].to_numpy(float), g["sep_N_minus_zeta"].to_numpy(float)
    q = {n: read_isg(RAW / f.format("Q")).sample(lat, lon) for n, f in MODELS.items()}
    seps = {"simple_bouguer (reported)": sep0}
    H = g["H_ortho"].to_numpy(float)
    seps["Helmert to normal height"] = normal_height_from_helmert(lat, H, g["g_mgal"].to_numpy(float)) - H
    for k in ("CGS", "NGS"):
        seps[f"{k} grid"] = read_isg(RAW / MODELS[k].format("G")).sample(lat, lon) - q[k]

    preds = {}
    for d in sorted(Path(a.runs).glob(f"*{a.tag}_*_s*")):
        f = d / "gsvs17_stations.csv"
        if not f.exists():
            continue
        t = pd.read_csv(f)
        assert len(t) == len(g) and np.allclose(t["lat"], lat) and np.allclose(t["zeta_obs"], obs0), f"station order differs: {d.name}"
        mode = "PINN" if d.name.startswith("PINN") else "DDN"
        preds[(mode, int(d.name.split("_s")[-1].split("_")[0]))] = t["zeta_pred"].to_numpy(float)
        preds["base"] = t["zeta_base"].to_numpy(float)
    modes = {m: [k for k in preds if k[0] == m] for m in ("PINN", "DDN")}

    rows = []
    for name, sep in seps.items():
        obs = obs0 + sep0 - sep
        row = dict(separation=name, sep_minus_reported_std_cm=sd(sep - sep0), sep_minus_reported_mean_cm=100 * float(np.mean(sep - sep0)),
                   base=sd(preds["base"] - obs))
        for m, keys in modes.items():
            v = [sd(preds[k] - obs) for k in keys]
            row[m], row[m + "_sd"], row[m + "_seeds"] = float(np.mean(v)), float(np.std(v, ddof=1)), len(v)
        for n in MODELS:
            row[n] = sd(q[n] - obs)
        rows.append(row)
    S = pd.DataFrame(rows); S.to_csv(out / "gsvs17_ayrim.csv", index=False)

    rows = []
    T = tide_shape(lat)
    print(f"tide shape W_T/g: peak-to-peak along the line {1000 * (T.max() - T.min()):.2f} mm (alpha = 1)")
    for alpha in (-1.3, -1.0, -0.3, 0.0, 0.3, 1.0, 1.3):
        obs = obs0 + alpha * T
        row = dict(alpha=alpha, base=sd(preds["base"] - obs))
        for m, keys in modes.items():
            row[m] = float(np.mean([sd(preds[k] - obs) for k in keys]))
        for n in MODELS:
            row[n] = sd(q[n] - obs)
        rows.append(row)
    Tt = pd.DataFrame(rows); Tt.to_csv(out / "gsvs17_gelgit.csv", index=False)
    pd.set_option("display.width", 220)
    print(S.round(3).to_string(index=False)); print(Tt.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
