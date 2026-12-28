import numpy as np
from pinngeoid.io.dem import coarsen_max, TerrainCeiling


def test_coarsen_and_ceiling():
    nlat, nlon = 11, 21
    lat, lon = np.linspace(35.0, 35.1, nlat), np.linspace(250.0, 250.2, nlon)
    zz = np.add.outer(np.arange(nlat), np.arange(nlon)) * 10         # south row first
    la, lo, zb = coarsen_max(lat, lon, zz, 5)
    assert zb.shape == (2, 4) and zb[0, 0] == zz[:5, :5].max()
    ceil = TerrainCeiling(la, lo, zb)
    assert np.isfinite(ceil(np.array([35.04]), np.array([250.05]))).all()
