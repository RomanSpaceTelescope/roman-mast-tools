"""Smooth (order-3) sky bowl + small-scale block residual (seams) for several mosaic variants. Usage: FILTER VARIANT_DIR..."""
import sys, numpy as np
from numpy.polynomial import legendre as L
f = sys.argv[1]
for d in sys.argv[2:]:
    b = np.load(f'{d}/blocks_{f}.npz'); sky = b['sky']; ny, nx = sky.shape; r = sky / np.nanmedian(sky) - 1
    yy, xx = np.mgrid[:ny, :nx]; u, v = 2*xx/(nx-1) - 1, 2*yy/(ny-1) - 1
    g = np.isfinite(r) & (b['frac'] > 0.25) & (np.hypot(xx - 0.47*nx, yy - 0.30*ny) > 40)
    A = np.stack([L.legval(u, np.eye(4)[i]) * L.legval(v, np.eye(4)[j]) for i in range(4) for j in range(4 - i)], -1)
    for _ in range(6):
        c = np.linalg.lstsq(A[g], r[g], rcond=None)[0]; res = r - A @ c; m = 1.4826*np.median(np.abs(res[g])); g &= np.abs(res) < 3*m
    S = A @ c
    print(f'{f} {d.rstrip("/").split("/")[-1]:24s} bowl {100*np.std(S[g]):.2f} % rms ({100*np.percentile(S[g],1):+.1f}..{100*np.percentile(S[g],99):+.1f}), '
          f'small-scale {100*1.4826*np.median(np.abs(res[g])):.2f} %')
