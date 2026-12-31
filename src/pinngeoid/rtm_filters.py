"""Alternative RTM reference surface: a sharp low-pass cut of the elevation model instead of the moving mean.

The elevation model is averaged over 10 x 10 cells (30"), mirrored at the edges, cut in the wavenumber domain at the
given wavelength and interpolated back bilinearly to 3". Used by scripts/rtm_variants.py (thesis Section 4.4).
"""
import numpy as np
from scipy import fft


def sharp_lowpass(z, cut_km, d_deg=1.0 / 1200.0, lat_mid=37.5, pad=240, block=10):
    k = block
    ni, nj = z.shape[0] // k, z.shape[1] // k
    c = z[:ni * k, :nj * k].reshape(ni, k, nj, k).mean((1, 3), dtype=float)
    m = c.mean()
    q = np.pad(c - m, pad, mode="reflect")
    dy = k * d_deg * 111.2
    dx = k * d_deg * 111.32 * np.cos(np.radians(lat_mid))
    wav = np.hypot(fft.fftfreq(q.shape[0], dy)[:, None], fft.rfftfreq(q.shape[1], dx)[None]) * cut_km
    r = fft.irfft2(fft.rfft2(q) * (wav <= 1), s=q.shape)[pad:-pad, pad:-pad] + m
    r = r.astype(np.float32)
    ii = (np.arange(z.shape[0]) - (k - 1) / 2) / k
    jj = (np.arange(z.shape[1]) - (k - 1) / 2) / k
    i0 = np.clip(np.floor(ii).astype(int), 0, ni - 2)
    u = np.clip(ii - i0, 0, 1).astype(np.float32)[:, None]
    j0 = np.clip(np.floor(jj).astype(int), 0, nj - 2)
    v = np.clip(jj - j0, 0, 1).astype(np.float32)
    rows = r[i0] * (1 - u) + r[i0 + 1] * u
    return rows[:, j0] * (1 - v) + rows[:, j0 + 1] * v
