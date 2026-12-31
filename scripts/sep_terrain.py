"""Terrain terms of the geoid-quasigeoid separation at the GSVS17 stations (Flury and Rummel, 2009).

    N - zeta = dg_B H / gamma  +  [TC H + V_T(P0) - V_T(P)] / gamma

The first term (simple Bouguer anomaly) is the one the thesis uses. TC is the terrain correction at the station P and
V_T the potential of the terrain relative to the Bouguer plate through P, at P and at the point P0 on the geoid below.
Prisms from the 3" elevation model (2670 kg/m^3); cells are averaged to 15" beyond 3 km and to 1' beyond 15 km.
Writes outputs/sep_terrain/gsvs17_sep_terrain.csv. The observed values of GSVS17 are not read.

    python scripts/sep_terrain.py [--radius 200]
"""
import argparse, sys
from pathlib import Path

import numpy as np, pandas as pd
from numba import njit, prange

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from pinngeoid import conventions as C                                  # noqa: E402
from pinngeoid.io.gsvs import read_gsvs17                                # noqa: E402
from pinngeoid.rtm import R_EARTH, _block_mean, _slab, read_dem_grd      # noqa: E402


@njit(cache=False, parallel=True)
def kernel(plat, plon, hp, lat0, lon0, d0, z0, z1, z2, rho, rn, rm, rf):
    n = plat.shape[0]
    tc = np.zeros(n); vp = np.zeros(n); v0 = np.zeros(n)
    deg_m = R_EARTH * np.pi / 180.0
    n2i, n2j = z2.shape
    for p in prange(n):
        la, lo, h = plat[p], plon[p], hp[p]
        d2 = 20 * d0
        wi = int(rf / (deg_m * d2)) + 2
        wj = int(rf / (deg_m * d2 * np.cos(np.radians(la)))) + 2
        ic = int((la - lat0) / d2); jc = int((lo - lon0) / d2)
        g = 0.0; a = 0.0; b = 0.0
        for I in range(max(ic - wi, 0), min(ic + wi + 1, n2i)):
            for J in range(max(jc - wj, 0), min(jc + wj + 1, n2j)):
                cla = lat0 + (20 * I + 9.5) * d0; clo = lon0 + (20 * J + 9.5) * d0
                dy = (cla - la) * deg_m; dx = (clo - lo) * deg_m * np.cos(np.radians(cla))
                s = np.sqrt(dx * dx + dy * dy)
                if s > rf:
                    continue
                if s >= rm:
                    nsub, size = 1, 20
                else:
                    nsub, size = 4, 5
                for u in range(nsub):
                    for v in range(nsub):
                        if size == 20:
                            cells, ci, cj, m, zz = 1, I, J, 20, 2
                        else:
                            i1, j1 = 4 * I + u, 4 * J + v
                            c1a = lat0 + (5 * i1 + 2.0) * d0; c1o = lon0 + (5 * j1 + 2.0) * d0
                            s1 = np.sqrt(((c1a - la) * deg_m) ** 2 + ((c1o - lo) * deg_m * np.cos(np.radians(c1a))) ** 2)
                            if s1 >= rn:
                                cells, ci, cj, m, zz = 1, i1, j1, 5, 1
                            else:
                                cells, ci, cj, m, zz = 5, 5 * i1, 5 * j1, 1, 0
                        for k in range(cells):
                            for l in range(cells):
                                ii, jj = ci + k, cj + l
                                z = z2[ii, jj] if zz == 2 else (z1[ii, jj] if zz == 1 else z0[ii, jj])
                                thick = z - h
                                if thick == 0.0:
                                    continue
                                yc = lat0 + (m * ii + 0.5 * (m - 1)) * d0; xc = lon0 + (m * jj + 0.5 * (m - 1)) * d0
                                ddy = (yc - la) * deg_m; ddx = (xc - lo) * deg_m * np.cos(np.radians(yc))
                                wx = m * d0 * deg_m * np.cos(np.radians(yc)); wy = m * d0 * deg_m
                                curv = (ddx * ddx + ddy * ddy) / (2 * R_EARTH)
                                top, bot = curv - max(thick, 0.0), curv - min(thick, 0.0)      # depths below P
                                sr = rho if thick > 0 else -rho
                                gz_, v_ = _slab(ddx, ddy, wx, wy, top, bot, sr)
                                g += gz_; a += v_
                                _, v_ = _slab(ddx, ddy, wx, wy, top - h, bot - h, sr)          # seen from P0
                                b += v_
        tc[p] = -g; vp[p] = a; v0[p] = b
    return tc, vp, v0


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--radius", type=float, default=200.0)
    a = ap.parse_args()
    z, lat0, lon0, d = read_dem_grd(ROOT / "data/raw/Colorado_dem.grd")
    n2i, n2j = (z.shape[0] - 1) // 20, (z.shape[1] - 1) // 20
    z0 = np.ascontiguousarray(z[:20 * n2i, :20 * n2j])
    z1, z2 = _block_mean(z0, 5), _block_mean(z0, 20)
    g = read_gsvs17(ROOT / "data/raw/GSVS17_FieldData.xlsx")
    lat, lon, H = (g[k].to_numpy(float) for k in ("lat", "lon", "H_ortho"))
    tc, vp, v0 = kernel(lat, np.mod(lon, 360.0), H, lat0, lon0, d, z0, z1, z2, 2670.0, 3000.0, 15000.0, 1000 * a.radius)
    gam = C.normal_gravity_at_height(lat, H / 2)
    out = ROOT / "outputs/sep_terrain"; out.mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame(dict(lat=lat, lon=lon, H=H, tc_mgal=tc * 1e5, term_tc_cm=100 * tc * H / gam,
                           term_v_cm=100 * (v0 - vp) / gam))
    df["total_cm"] = df.term_tc_cm + df.term_v_cm
    df.to_csv(out / "gsvs17_sep_terrain.csv", index=False)
    print(df[["tc_mgal", "term_tc_cm", "term_v_cm", "total_cm"]].describe().round(2).to_string())
