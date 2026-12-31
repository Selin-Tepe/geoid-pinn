"""Diagnosis (closed loop only, no GNSS): why does the frozen harmonic solution recover so little without airborne data?
Not used to choose any scored setting."""
import numpy as np, pandas as pd
import ortak as O, kos
from pinngeoid import conventions as C, rbf
from pinngeoid.residuals import RefbField
full, low = (RefbField.load(O.proc_dir(n) / "refb_levels.npz") for n in (2190, 1080))
d = kos.training_table(1080, "closed")
proc = O.proc_dir(1080)
la, lo = (v.ravel() for v in np.meshgrid(np.arange(43.025, 49, .05), np.arange(250.025, 258, .05), indexing="ij"))
h = np.full(len(la), 6000.0)                                    # synthetic flight level, one point per 0.05 deg cell
air = -(full.eval(la, lo, h)[1] - low.eval(la, lo, h)[1])
src = rbf.source_grid(tuple(O.RC["lat"]), tuple(O.RC["lon"]), kos.SPACING, kos.MARGIN, kos.DEPTH, O.surface_fn(proc))
def mat(la, lo, h, terr):
    x = rbf.ecef(la, lo, h); A = np.empty((len(la), len(src)))
    for j in range(0, len(la), 500): A[j:j+500] = rbf.gravity_matrix(x[j:j+500], src, np.full(len(x[j:j+500]), terr)) * kos.DEPTH ** 2
    return A
At = mat(d.lat.to_numpy(), d.lon.to_numpy(), d.h_ell.to_numpy(), True); yt = d.res.to_numpy()
Aa = mat(la, lo, h, False)
Nt, bt, Na, ba = At.T @ At, At.T @ yt, Aa.T @ Aa, Aa.T @ air
pts = {"points": pd.read_csv(proc / "points_rtm.csv"), "grid": pd.read_csv(proc / "grid.csv")}
def plane_res(p, e):
    M = np.column_stack([np.ones(len(p)), p.lat - p.lat.mean(), p.lon - p.lon.mean()]); return e - M @ np.linalg.lstsq(M, e, rcond=None)[0]
rows = []
for wa in (0.0, 10.0):
    N0, b = Nt + wa * Na, bt + wa * ba
    for lam in (0.1, 0.01, 0.001, 1e-4):
        N = N0.copy(); i = np.arange(len(src)); N[i, i] += lam * np.trace(N0) / len(src)
        c = np.linalg.solve(N, b); row = dict(airborne=wa > 0, lam=lam, misfit=np.std(At @ c - yt) / yt.std())
        for k, p in pts.items():
            a_ = [p[q].to_numpy() for q in ("lat", "lon", "h_ell")]; g = C.normal_gravity_at_height(a_[0], a_[2])
            e = 100 * (kos.potential(src, c, p) - (full.eval(*a_)[0] - low.eval(*a_)[0])) / g
            row.update({f"{k}_std": e.std(), f"{k}_mean": e.mean(), f"{k}_plane_removed": plane_res(p, e).std()})
        rows.append(row); print({k: (round(float(v), 3) if not isinstance(v, bool) else v) for k, v in row.items()}, flush=True)
pd.DataFrame(rows).to_csv("/home/user/auv/tani_kapali.csv", index=False)
