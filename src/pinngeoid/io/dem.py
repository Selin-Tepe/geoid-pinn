"""DEM helpers for collocation: block-maximum coarsening and the terrain ceiling (the DEM itself is read by rtm.read_dem_grd)."""
import numpy as np
from scipy.interpolate import RegularGridInterpolator


def coarsen_max(lat, lon, z, k):
    """Block maximum over k x k cells (edges trimmed)."""
    nl, no = (z.shape[0] // k) * k, (z.shape[1] // k) * k
    zb = z[:nl, :no].reshape(nl // k, k, no // k, k).max(axis=(1, 3))
    return lat[:nl].reshape(-1, k).mean(axis=1), lon[:no].reshape(-1, k).mean(axis=1), zb


class TerrainCeiling:
    """h_lo(lat, lon): coarse block-max terrain height (orthometric) -> lower bound for collocation."""

    def __init__(self, lat, lon, z):
        self._f = RegularGridInterpolator((lat, lon), z, bounds_error=False, fill_value=None)

    def __call__(self, lat, lon):
        return self._f(np.column_stack([lat, lon]))
