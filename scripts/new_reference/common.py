"""Shared data, any reference model (observation table chosen by env OBS). GSVS17 observations are NEVER read here (positions only)."""
import os, sys
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(os.environ.get('YR_ROOT', '/home/user/yr/root')); sys.path.insert(0, str(ROOT / 'src'))
from pinngeoid import conventions as C, coords                      # noqa
from pinngeoid.residuals import RefbField                           # noqa
from pinngeoid.splits import cell_average, spatial_block_split      # noqa
from pinngeoid.io.gsvs import read_gsvs17                           # noqa

LAT0, LON0, H0 = 37.5, 254.0, 2200.0

def raw_obs():
    o = pd.read_parquet(os.environ['OBS'])
    return o[~o.outlier].reset_index(drop=True)

def real_split(block=0.0, seed=0):
    """(train, val) cell averages. block=0 -> all data, val=None."""
    o = raw_obs()
    if not block:
        return cell_average(o, 0.05), None
    tr, va = spatial_block_split(o, block, 0.2, seed)
    return cell_average(tr, 0.05), cell_average(va, 0.05)

_c = np.array(coords.geodetic_to_ecef(LAT0, LON0, H0), float)
def _rot():
    la, lo = np.radians(LAT0), np.radians(LON0)
    return np.array([[-np.sin(lo), np.cos(lo), 0],
                     [-np.sin(la)*np.cos(lo), -np.sin(la)*np.sin(lo), np.cos(la)],
                     [np.cos(la)*np.cos(lo), np.cos(la)*np.sin(lo), np.sin(la)]])
R = _rot()

def enu(lat, lon, h):
    x = np.column_stack(coords.geodetic_to_ecef(np.asarray(lat, float), np.asarray(lon, float), np.asarray(h, float)))
    r = np.linalg.norm(x, axis=1)
    return (x - _c) @ R.T, (x / r[:, None]) @ R.T, r

def stations():
    """GSVS17 station positions ONLY (lat, lon, h_ell)."""
    g = read_gsvs17(ROOT / 'data/raw/GSVS17_FieldData.xlsx')[['lat', 'lon', 'h_ell']]
    return g.lat.to_numpy(), g.lon.to_numpy(), g.h_ell.to_numpy()
