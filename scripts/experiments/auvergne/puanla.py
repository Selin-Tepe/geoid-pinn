"""The only script that forms observed zeta = h - H_normal. Scores every finished prediction once, as in ../protokol.md.

    python puanla.py            # tables -> sonuc/ (real data at the 75 control points + closed loop)
"""
import json

import numpy as np
import pandas as pd

import ortak as O

BLOCK_KM, NBOOT = 50.0, 10000
MODELS = ["base", "A", "C", "pinn", "ddn"]
OUTDIR = O.WORK / "sonuc"


def plane(lat, lon, d):
    """Residual after the usual 4-parameter surface."""
    f, l = np.radians(lat), np.radians(lon - O.LON_SHIFT)
    M = np.column_stack([np.cos(f) * np.cos(l), np.cos(f) * np.sin(l), np.sin(f), np.ones_like(f)])
    return d - M @ np.linalg.lstsq(M, d, rcond=None)[0]


def preds(data, nmax, model, where="points"):
    return [pd.read_csv(p) for p in sorted(O.OUT.glob(f"{data}_{nmax}_{model}_s[0-9]_{where}.csv"))]


def main():
    OUTDIR.mkdir(exist_ok=True)
    g = O.read_points()
    lat, lon = g["lat"].to_numpy(), g["lon"].to_numpy()
    obs = (g["h_ell"] - g["H"]).to_numpy()
    km = np.column_stack([lat * 111.2, lon * 111.2 * np.cos(np.radians(46.0))])
    _, block = np.unique(np.floor(km / BLOCK_KM).astype(int), axis=0, return_inverse=True)
    block = block.ravel()
    members = [np.flatnonzero(block == b) for b in range(block.max() + 1)]
    rng = np.random.default_rng(0)
    draws = [np.concatenate([members[b] for b in rng.integers(0, len(members), len(members))]) for _ in range(NBOOT)]
    print(f"{len(g)} control points, {len(members)} blocks of {BLOCK_KM:.0f} km")

    rows, diffs, stations = [], [], g[["id", "lat", "lon"]].assign(lon=g["lon"] - O.LON_SHIFT, zeta_obs=obs)
    for nmax in (1080, 2190):
        D = {}                                     # model -> [seeds, points] of prediction - observation
        for m in MODELS:
            ps = preds("real", nmax, m)
            if not ps:
                continue
            for p in ps:
                assert np.allclose(p["lat"], lat) and np.allclose(p["lon"], lon)
            D[m] = np.array([p["pred"].to_numpy() - obs for p in ps])
            for s, p in enumerate(ps):
                stations[f"{m}_{nmax}_s{s}"] = p["pred"]
            std = 100 * np.std(D[m], axis=1, ddof=1)
            std4 = 100 * np.array([np.std(plane(lat, lon, d), ddof=1) for d in D[m]])
            rows.append(dict(nmax=nmax, model=m, seeds=len(ps), std_cm=std.mean(), sd_seed=std.std(ddof=1) if len(ps) > 1 else 0.0,
                             seeds_cm=" / ".join(f"{v:.2f}" for v in std), std_4par_cm=std4.mean(), mean_cm=100 * D[m].mean()))
        boot = {m: 100 * np.array([np.std(d[:, i], axis=1, ddof=1).mean() for i in draws]) for m, d in D.items()}
        for a, b in (("A", "base"), ("pinn", "C"), ("C", "A"), ("pinn", "base"), ("pinn", "ddn"), ("ddn", "base"), ("pinn", "A"), ("C", "base")):
            if a in D and b in D:
                d = boot[a] - boot[b]
                point = 100 * (np.std(D[a], axis=1, ddof=1).mean() - np.std(D[b], axis=1, ddof=1).mean())
                f4 = lambda m, i: 100 * np.mean([np.std(plane(lat[i], lon[i], v[i]), ddof=1) for v in D[m]])       # secondary measure
                allp = np.arange(len(g)); p4 = f4(a, allp) - f4(b, allp)
                d4 = [f4(a, i) - f4(b, i) for i in draws[:2000]]
                pts = rng.integers(0, len(g), (NBOOT, len(g)))
                dp = 100 * np.array([np.std(D[a][:, i], axis=1, ddof=1).mean() - np.std(D[b][:, i], axis=1, ddof=1).mean() for i in pts])
                diffs.append(dict(nmax=nmax, difference=f"{a} - {b}", cm=point, lo=np.percentile(d, 2.5), hi=np.percentile(d, 97.5),
                                  lo_point=np.percentile(dp, 2.5), hi_point=np.percentile(dp, 97.5),
                                  cm_4par=p4, lo_4par=np.percentile(d4, 2.5), hi_4par=np.percentile(d4, 97.5)))
    T, F = pd.DataFrame(rows), pd.DataFrame(diffs)
    T.to_csv(OUTDIR / "skorlar.csv", index=False); F.to_csv(OUTDIR / "farklar.csv", index=False)
    stations.to_csv(OUTDIR / "noktalar.csv", index=False)
    pd.set_option("display.width", 200)
    print(T.round(2).to_string(index=False)); print(F.round(2).to_string(index=False))

    rows = []
    for m in MODELS:
        for where in ("points", "grid"):
            ps = preds("closed", 1080, m, where)
            if ps:
                e = 100 * np.array([np.std(p["err"]) for p in ps])
                rows.append(dict(model=m, where=where, seeds=len(ps), err_cm=e.mean(), sd_seed=e.std(ddof=1) if len(ps) > 1 else 0.0,
                                 signal_cm=100 * np.std(ps[0]["truth"])))
    if rows:
        K = pd.DataFrame(rows); K.to_csv(OUTDIR / "kapali_dongu.csv", index=False); print(K.round(2).to_string(index=False))
    rows = []
    for m in ("base", "pinn", "ddn"):
        data = "real" if m == "base" else "sparse"
        ps = preds(data, 2190, m)
        if ps:
            D = np.array([p["pred"].to_numpy() - obs for p in ps]); std = 100 * np.std(D, axis=1, ddof=1)
            rows.append(dict(model=m, seeds=len(ps), std_cm=std.mean(), sd_seed=std.std(ddof=1) if len(ps) > 1 else 0.0,
                             lo_seed=std.min(), hi_seed=std.max(), seeds_cm=" / ".join(f"{v:.2f}" for v in std)))
    if len(rows) > 1:
        S = pd.DataFrame(rows); S.to_csv(OUTDIR / "seyrek.csv", index=False); print(S.round(2).to_string(index=False))
    base = preds("real", 2190, "base")
    if preds("temiz", 2190, "K2") and base:
        db = base[0]["pred"].to_numpy() - obs
        sd = lambda v, i=slice(None): 100 * np.std(v[i], ddof=1)
        rows = [dict(candidate="base", std_cm=sd(db), std_4par_cm=100 * np.std(plane(lat, lon, db), ddof=1), diff_cm=0.0, lo=0.0, hi=0.0)]
        for name in [k for k in ("K1", "K1d", "K2", "K2d", "K3", "K3d") if preds("temiz", 2190, k)]:
            d = preds("temiz", 2190, name)[0]["pred"].to_numpy() - obs
            b = [sd(d, i) - sd(db, i) for i in draws]
            rows.append(dict(candidate=name, std_cm=sd(d), std_4par_cm=100 * np.std(plane(lat, lon, d), ddof=1), diff_cm=sd(d) - sd(db),
                             lo=np.percentile(b, 2.5), hi=np.percentile(b, 97.5)))
        K2 = pd.DataFrame(rows); K2.to_csv(OUTDIR / "temiz_gravite.csv", index=False); print(K2.round(2).to_string(index=False))
    info = {p.stem: json.loads(p.read_text()) for p in sorted(O.OUT.glob("*.json"))}
    (OUTDIR / "kosu_bilgisi.json").write_text(json.dumps(info, indent=1))


if __name__ == "__main__":
    main()
