"""Addendum 4: temiz.py with the offset bug fixed. The common offset of the terrestrial anomalies is a column of ones without penalty
(temiz.py: column 1e-9 with penalty 1e-6*d2, which pins it to zero). Everything else is unchanged. No zeta is read here.

    python temiz_ofset.py check    # bug check only: fitted offset of the old code and of the degree-1080 solution (A)
    python temiz_ofset.py run      # K1d, K2d, K3d

Rules and settings copied from katki_29aralik/gravite_deneyi/kod/{clean.py, core.py}.

"""
import json
import sys

import numpy as np
import pandas as pd
from scipy.linalg import cho_factor, cho_solve
from scipy.ndimage import map_coordinates
from scipy.spatial import cKDTree

import ortak as O
from hazirla import gravity, read_dem
from pinngeoid import conventions as C, rbf
from pinngeoid.residuals import RefbField
from pinngeoid.splits import cell_average

LC, GRID_H = 400.0, 600.0
GLAT = np.arange(43.0, 49.0001, 0.04); GLON = np.arange(250.0, 258.0001, 0.05)
KX = 111.2 * np.cos(np.radians(46.0)); KY = 111.2
proc = O.proc_dir(2190)

obs = pd.read_parquet(proc / "observations.parquet")
t = gravity()
assert np.allclose(obs["lat"], t["lat"]) and np.allclose(obs["lon"], t["lon"])
lat, lon, h, g = (t[k].to_numpy(float) for k in ("lat", "lon", "H", "g_mgal"))
z, la0, lo0, d = read_dem()
dh = h - map_coordinates(z, [(lat - la0) / d, (lon - lo0) / d], order=1, mode="nearest")
r = obs["res_mgal"].to_numpy().copy()
n = len(obs)
reason = np.full(n, "", dtype=object)
reason[obs["outlier"].to_numpy()] = "onceden_aykiri"
q = np.column_stack([lon * KX, lat * KY]); tree = cKDTree(q)
for i, j in sorted(tree.query_pairs(0.05)):                                              # T1
    if reason[i] == "" and reason[j] == "" and abs(g[i] - g[j]) <= 0.011 and abs(h[i] - h[j]) <= 0.051:
        reason[j] = "tekrar"
reason[(reason == "") & (np.abs(dh) > 100)] = "yukseklik_uyusmazligi_100m"              # T2
ok = reason == ""


def local_dev(res, idx):
    tr = cKDTree(q[idx]); _, nb = tr.query(q[idx], k=11)
    v = res[idx][nb[:, 1:]]; med = np.median(v, axis=1)
    return res[idx] - med, 1.4826 * np.median(np.abs(v - med[:, None]), axis=1)


idx = np.flatnonzero(ok); dev, _ = local_dev(r, idx)                                     # T3
m = (np.abs(dh[idx]) > 20) & (np.abs(dh[idx]) <= 100); x, y = dh[idx][m], dev[m]; w = np.ones(len(x))
for _ in range(20):
    k = np.sum(w * x * y) / np.sum(w * x * x); res = y - k * x; s = 1.4826 * np.median(np.abs(res))
    w = np.minimum(1, 1.345 * s / np.maximum(np.abs(res), 1e-9))
dh_corr = np.where(ok, k * dh, 0.0)
dev, mad = local_dev(r - dh_corr, idx)                                                   # T4
reason[idx[np.abs(dev) > np.maximum(20.0, 5 * mad)]] = "tekil_kaba_hata"
ok = reason == ""
clean = obs.copy()
clean["res_mgal"] = r - dh_corr; clean["res"] = clean["res_mgal"] * C.MGAL; clean["outlier"] = ~ok
summary = dict(k_mgal_per_m=float(k), n_raw=n, n_fit=int(m.sum()), n_kept=int(ok.sum()),
               dropped={key: int((reason == key).sum()) for key in ("onceden_aykiri", "tekrar", "yukseklik_uyusmazligi_100m", "tekil_kaba_hata")},
               n_terrain_corr_over_1mgal=int((ok & (np.abs(dh_corr) > 1)).sum()),
               abs_dh_median_m=float(np.median(np.abs(dh))))
idx = np.flatnonzero(ok)
summary.update(local_rms_before=float(np.sqrt((local_dev(r, idx)[0] ** 2).mean())),
               local_rms_after=float(np.sqrt((local_dev(r - dh_corr, idx)[0] ** 2).mean())))
print(summary, flush=True)

p = pd.read_csv(proc / "points_rtm.csv")
slat, slon, sh = (p[c].to_numpy() for c in ("lat", "lon", "h_ell"))
surf = O.surface_fn(proc)


def two_scale(df, fixed=True):
    c = cell_average(df[~df["outlier"]], 0.05)
    s2 = rbf.source_grid(tuple(O.RC["lat"]), tuple(O.RC["lon"]), 0.1, 0.3, 3e3, surf)
    s1 = rbf.source_grid(tuple(O.RC["lat"]), tuple(O.RC["lon"]), 0.2, 0.3, 60e3, surf)
    m2, m1 = len(s2), len(s1); m = m2 + m1 + 1
    x = rbf.ecef(c["lat"].to_numpy(), c["lon"].to_numpy(), c["h_ell"].to_numpy()); nn = len(c)
    terr = np.ones(nn, bool)
    A = np.empty((nn, m))
    for i in range(0, nn, 1000):
        sl = slice(i, i + 1000)
        A[sl, :m2] = rbf.gravity_matrix(x[sl], s2, terr[sl]) * 3e3 ** 2
        A[sl, m2:m2 + m1] = rbf.gravity_matrix(x[sl], s1, terr[sl]) * 60e3 ** 2
    A[:, -1] = 1.0 if fixed else 1e-9
    N = A.T @ A
    d2 = np.trace(N[:m2, :m2]) / m2; d1 = np.trace(N[m2:m2 + m1, m2:m2 + m1]) / m1
    N[np.arange(m), np.arange(m)] += np.r_[np.full(m2, 1.0 * d2), np.full(m1, 10.0 * d1), np.full(1, 0.0 if fixed else 1e-6 * d2)]
    y = c["res"].to_numpy()
    coef = cho_solve(cho_factor(N, overwrite_a=True, check_finite=False), A.T @ y, check_finite=False)
    off_mgal = float(coef[-1] * (1.0 if fixed else 1e-9) / C.MGAL); coef = coef[:m2 + m1]
    print(f"  fixed={fixed}: fitted offset {off_mgal:+.3e} mGal; data mean {y.mean() / C.MGAL:+.3f} mGal", flush=True)
    fit = float(np.std(A[:, :m2 + m1] @ coef - y) / y.std())
    del A, N

    def zeta(la, lo, hh):
        xx = rbf.ecef(la, lo, hh); gam = C.normal_gravity_at_height(la, hh); out = np.empty(len(la))
        for i in range(0, len(la), 1000):
            sl = slice(i, i + 1000)
            out[sl] = rbf.potential_matrix(xx[sl], s2) @ (coef[:m2] * 3e3 ** 2) + rbf.potential_matrix(xx[sl], s1) @ (coef[m2:] * 60e3 ** 2)
        return out / gam

    gla, glo = (v.ravel() for v in np.meshgrid(GLAT, GLON, indexing="ij"))
    return zeta(slat, slon, sh), zeta(gla, glo, np.full(len(gla), GRID_H)).reshape(len(GLAT), len(GLON)), fit, len(c)


def long_part(grid, lamc):
    ny, nx = grid.shape
    pad = np.pad(grid, ((ny, ny), (nx, nx)), mode="reflect")
    ky = np.fft.fftfreq(pad.shape[0], d=(GLAT[1] - GLAT[0]) * KY); kx = np.fft.rfftfreq(pad.shape[1], d=(GLON[1] - GLON[0]) * KX)
    kk = np.hypot(ky[:, None], kx[None, :])
    lam = np.where(kk > 0, 1.0 / np.maximum(kk, 1e-12), 1e12)
    tt = np.clip((np.log(lam) - np.log(0.8 * lamc)) / (np.log(1.2) - np.log(0.8)), 0, 1)
    out = np.fft.irfft2(np.fft.rfft2(pad) * (0.5 - 0.5 * np.cos(np.pi * tt)), s=pad.shape)
    return out[ny:2 * ny, nx:2 * nx]


if sys.argv[1] == "check":
    old = {}
    for tag, df in (("raw", obs), ("clean", clean)):
        zs, zg, _, _ = two_scale(df, fixed=False)
        L = long_part(zg, LC)
        lp = map_coordinates(L, [(slat - GLAT[0]) / (GLAT[1] - GLAT[0]), (slon - GLON[0]) / (GLON[1] - GLON[0])], order=3, mode="nearest")
        old[tag] = zs - lp
    base = RefbField.load(proc / "refb_levels.npz").zeta(slat, slon, sh) + p["zeta_rtm"].to_numpy()
    for k_, tag in (("K1", "raw"), ("K2", "clean")):
        rec = pd.read_csv(O.OUT / f"temiz_2190_{k_}_s0_points.csv")["pred"].to_numpy()
        print(f"  old {k_} reproduced, max diff {100 * np.abs(base + old[tag] - rec).max():.2e} cm")
    import kos
    for nmax in (1080, 2190):                              # model A of kos.py: is its offset free?
        dd = kos.training_table(nmax, "real")
        src, A, B, y, md = kos.harmonic(dd, nmax, offsets=True)
        M = np.hstack([A, B]).astype(np.float64); mm = A.shape[1]
        N = M.T @ M; N[np.arange(mm), np.arange(mm)] += kos.LAM * md
        full = np.linalg.solve(N + 1e-12 * np.eye(len(N)) * md, M.T @ y)
        print(f"  A {nmax}: offset {full[-1] / C.MGAL:+.3f} mGal, penalty/data weight of the offset {1e-12 * md / len(y):.1e}, "
              f"same coefficients as solve_exact {np.abs(full[:mm] - kos.solve_exact(A, B, y, md)).max():.1e}", flush=True)
    sys.exit()

base = RefbField.load(proc / "refb_levels.npz").zeta(slat, slon, sh) + p["zeta_rtm"].to_numpy()
corr = {}
for tag, df in (("raw", obs), ("clean", clean)):
    zs, zg, fit, nc = two_scale(df)
    L = long_part(zg, LC)
    lp = map_coordinates(L, [(slat - GLAT[0]) / (GLAT[1] - GLAT[0]), (slon - GLON[0]) / (GLON[1] - GLON[0])], order=3, mode="nearest")
    corr[tag] = (zs, zs - lp)
    print(f"{tag}: cells {nc}, gravity misfit (rel) {fit:.3f}, correction std unfiltered {100 * zs.std():.2f} cm, filtered {100 * (zs - lp).std():.2f} cm", flush=True)
for name, v in (("K1d", corr["raw"][1]), ("K2d", corr["clean"][1]), ("K3d", corr["clean"][0])):
    p[["lat", "lon", "h_ell"]].assign(pred=base + v).to_csv(O.OUT / f"temiz_2190_{name}_s0_points.csv", index=False)
