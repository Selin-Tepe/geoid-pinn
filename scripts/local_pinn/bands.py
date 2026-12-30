"""Power of a correction grid (at 2200 m) by wavelength band, cm (std). Cosine-mirrored FFT."""
import numpy as np, sys
def bands(Z, dy=1/40*111.0, dx=1/40*111.0*np.cos(np.radians(37.5)), edges=(0, 20, 37, 75, 150, 1e9)):
    Z = Z - Z.mean()
    E = np.block([[Z, Z[:, ::-1]], [Z[::-1], Z[::-1, ::-1]]])
    F = np.fft.fft2(E)
    ky = np.fft.fftfreq(E.shape[0], dy); kx = np.fft.fftfreq(E.shape[1], dx)
    k = np.hypot(*np.meshgrid(kx, ky))
    lam = np.where(k > 0, 1/np.maximum(k, 1e-12), 1e9)
    out = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        out.append(100*np.std(np.real(np.fft.ifft2(F*((lam > lo) & (lam <= hi))))[:Z.shape[0], :Z.shape[1]]))
    return np.array(out)
