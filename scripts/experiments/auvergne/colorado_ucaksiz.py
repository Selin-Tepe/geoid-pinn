"""Cause test (protocol addendum 3): the frozen degree-1080 harmonic solution in COLORADO with and without airborne gravity.

    python colorado_ucaksiz.py closed     # synthetic truth, GSVS17 positions only
    python colorado_ucaksiz.py score      # one new GSVS17 look: A without airborne (A with airborne = check of the recorded 2.77)
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd

REPO = Path("/home/user/geoid-pinn")
SRC = Path("/mnt/project-files/katki_29aralik/deney12/kod/katki_exp2.py").read_text()
SRC = SRC.replace('Path(__file__).resolve().parents[1]', f'Path("{REPO}")')
ns = {"__name__": "katki_exp2"}; exec(compile(SRC, "katki_exp2.py", "exec"), ns)          # the Colorado code, unchanged
PROC, FULL, C, RefbField = ns["PROC"], ns["FULL"], ns["C"], ns["RefbField"]
OUT = Path("/home/user/auv/sonuc"); OUT.mkdir(exist_ok=True)


def four_par(lat, lon, d):
    f, l = np.radians(lat), np.radians(lon)
    M = np.column_stack([np.cos(f) * np.cos(l), np.cos(f) * np.sin(l), np.sin(f), np.ones_like(f)])
    return d - M @ np.linalg.lstsq(M, d, rcond=None)[0]


low = RefbField.load(PROC / "refb_levels.npz")
d, G = ns["cells"]()
sets = {"with_airborne": d, "terrestrial_only": d[d["kind"] == "terrestrial"].reset_index(drop=True)}
rows = []
if sys.argv[1] == "closed":
    full = RefbField.load(FULL / "refb_levels.npz")
    pts = ns["eval_points"]()
    for tag, q in sets.items():
        P = ns["Problem"](ns["synth"](q, full, low), G, offsets=False); c = P.exact()
        for k, v in pts.items():
            la, lo, h = (v[x].to_numpy() for x in ("lat", "lon", "h"))
            g = C.normal_gravity_at_height(la, h)
            t = (full.eval(la, lo, h)[0] - low.eval(la, lo, h)[0]) / g
            e = 100 * (P.potential(la, lo, h, c) / g - t)
            rows.append(dict(data=tag, where=k, cells=len(q), signal_cm=100 * t.std(), err_cm=e.std(), err_4par_cm=four_par(la, lo, e).std(), mean_cm=e.mean()))
else:
    gs = ns["read_gsvs17"](REPO / "data/raw/GSVS17_FieldData.xlsx")
    la, lo, h, ob = (gs[k].to_numpy(float) for k in ("lat", "lon", "h_ell", "zeta_obs"))
    base = low.zeta(la, lo, h) + pd.read_parquet(PROC / "gsvs17_rtm_zeta.parquet")["zeta_rtm"].to_numpy()
    preds = {"base": base}
    for tag, q in sets.items():
        P = ns["Problem"](q, G, offsets=True)
        preds[tag] = base + P.potential(la, lo, h, P.exact()) / C.normal_gravity_at_height(la, h)
    km = np.column_stack([la * 111.2, lo * 111.2 * np.cos(np.radians(37.5))])
    inv = np.unique(np.floor(km / 50).astype(int), axis=0, return_inverse=True)[1].ravel()
    mem = [np.flatnonzero(inv == b) for b in range(inv.max() + 1)]; rng = np.random.default_rng(0)
    draws = [np.concatenate([mem[b] for b in rng.integers(0, len(mem), len(mem))]) for _ in range(10000)]
    sd = lambda x: 100 * np.std(x, ddof=1)
    for tag, p in preds.items():
        e = p - ob; r = preds["with_airborne"] - ob
        b = [sd(e[i]) - sd(r[i]) for i in draws]
        rows.append(dict(data=tag, std_cm=sd(e), std_4par_cm=sd(four_par(la, lo, e)), minus_with_airborne=sd(e) - sd(r),
                         lo=np.percentile(b, 2.5), hi=np.percentile(b, 97.5), blocks=len(mem)))
T = pd.DataFrame(rows); T.to_csv(OUT / f"colorado_ucaksiz_{sys.argv[1]}.csv", index=False); print(T.round(2).to_string(index=False))
