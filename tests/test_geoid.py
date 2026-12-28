import numpy as np

from pinngeoid import geoid as G
from pinngeoid.io.gsvs import ortho_normal_separation
from pinngeoid.isg import read_isg


def test_separation_matches_station_formula():
    lat, H, g = np.array([37.4, 37.6]), np.array([1800.0, 2900.0]), np.array([979400.0, 979150.0])
    assert np.allclose(G.separation(lat, H, G.bouguer_anomaly(lat, H, g)), ortho_normal_separation(lat, H, g))


def test_bouguer_grid_constant_field_and_outside_data():
    rng = np.random.default_rng(0)
    lat, lon = rng.uniform(37, 38, 500), rng.uniform(253, 254, 500)
    out = G.bouguer_grid(lat, lon, np.full(500, -200.0), np.array([36.5, 37.5]), np.array([252.5, 253.5]))
    assert np.allclose(out, -200.0)


def test_geoid_isg_roundtrip(tmp_path):
    template = tmp_path / "t.isg"
    template.write_text("begin_of_head ====\nmodel name     : X\ndata type      : geoid\ndata ordering  : N-to-S, W-to-E\n"
                        "lat min        = 37.0\nlat max        = 38.0\nlon min        = 253.0\nlon max        = 255.0\n"
                        "nrows          = 2\nncols          = 3\nnodata         = -9999.0\nmodel year     : 2019\n"
                        "creation date  =  01/01/2019\nend_of_head ====\n" + "0 0 0\n0 0 0\n", encoding="latin-1")
    values = np.array([[-20.0, -19.0, -18.0], [-17.0, -16.0, -15.0]])          # south row first
    G.write_geoid_isg(tmp_path / "n.isg", template, values, "PINN_N", "28/12/2026", note="a free text note")
    back = read_isg(tmp_path / "n.isg")
    assert np.allclose(back.values, values) and back.header["model name"] == "PINN_N" and back.header["data type"] == "geoid"
