"""GSVS17 score of the main result from the files of final3.py (geoid height, standard deviation in cm).

    python scripts/local_pinn/score_main.py

The same term N - zeta is added to the model and removed from the observation at a station, so the standard deviation
of the geoid height equals that of the height anomaly.
"""
import glob, os
import numpy as np, pandas as pd
from common import ROOT, RefbField, read_gsvs17

g = read_gsvs17(ROOT / 'data/raw/GSVS17_FieldData.xlsx')
lat, lon, h, obs = (g[k].to_numpy(float) for k in ('lat', 'lon', 'h_ell', 'zeta_obs'))
PROC = os.environ.get('PROC', 'e6c4')
rtm = pd.read_parquet(ROOT / f'data/processed/{PROC}/gsvs17_rtm_zeta.parquet')
assert np.allclose(rtm.lat, lat)
base = RefbField.load(ROOT / f'data/processed/{PROC}/refb_levels.npz').zeta(lat, lon, h) + rtm.zeta_rtm.to_numpy()
std = lambda x: 100 * np.std(x, ddof=1)
print(f'no network   {std(base - obs):.2f} cm')
for mode in ('pinn', 'ddn'):
    sub = 'final3' if PROC == 'e6c4' else f'final3_{PROC}'
    files = sorted(glob.glob(str(ROOT / f'outputs/local_pinn/{sub}/{mode}_s*.npz')))
    if files:
        v = [std(base + np.load(f)['corr'] - obs) for f in files]
        print(f'local {mode.upper():6s} {np.mean(v):.2f} cm  ({len(v)} seeds: ' + ' '.join(f'{x:.2f}' for x in v) + ')')
