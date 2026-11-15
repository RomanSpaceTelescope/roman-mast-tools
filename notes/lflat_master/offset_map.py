"""Does the overlap solve make the bowl? Rebuild the weighted mean of the per-input sky offsets on the 128-px block
grid (input footprint ~ 4088 px box from x0,y0) and compare with the block sky. mosaic = sum W (A - o) / sum W."""
import numpy as np, pandas as pd, glob, os
M = '/mnt/roman-science-east-2/mrizzo/scratch3/mosaics'; D = f'{M}/flatten_test'; Bk = 128
F = {'F062': 'F062_n36', 'F106': 'F106_n18', 'F146': 'F146_n18', 'F158': 'F158_n18', 'F213': 'F213_n18'}
for f, tag in F.items():
    b = np.load(f'{D}/blocks_{f}.npz'); sky = b['sky']; ny, nx = sky.shape; s = np.nanmedian(sky)
    d = pd.read_csv(f'{M}/overlap_lflat/filter_{tag}/mosaic_inputs.csv'); d = d[d.used & (d.x0 >= 0)]
    num = np.zeros((ny, nx)); den = np.zeros((ny, nx))
    for _, row in d.iterrows():
        i0, j0 = int(row.x0) // Bk, int(row.y0) // Bk; i1, j1 = (int(row.x0) + 4088) // Bk, (int(row.y0) + 4088) // Bk
        num[j0:j1, i0:i1] += row.weight * row.sky_offset; den[j0:j1, i0:i1] += row.weight
    O = np.where(den > 0, num / np.maximum(den, 1e-9), np.nan)
    r = sky / s - 1; rn = (sky + O) / s - 1                       # rn = sky before the offsets were subtracted
    g = np.isfinite(r) & np.isfinite(O) & (b['frac'] > 0.25)
    yy, xx = np.mgrid[:ny, :nx]; g &= np.hypot(xx - 0.47*nx, yy - 0.30*ny) > 40
    from numpy.polynomial import legendre as L
    u, v = 2*xx/(nx-1) - 1, 2*yy/(ny-1) - 1
    A = np.stack([L.legval(u, np.eye(4)[i]) * L.legval(v, np.eye(4)[j]) for i in range(4) for j in range(4 - i)], -1)
    for _ in range(5):                                  # drop source blocks
        x = np.linalg.lstsq(A[g], r[g], rcond=None)[0]; res = r - A @ x; m = 1.4826*np.median(np.abs(res[g])); g &= np.abs(res) < 3*m
    sm = lambda z: A @ np.linalg.lstsq(A[g], z[g], rcond=None)[0]
    S_with, S_off, S_without = sm(r), sm(-O / s), sm(rn)
    pr = lambda z: f'{100*np.std(z[g]):.2f} % rms, {100*np.percentile(z[g], 1):+.1f}..{100*np.percentile(z[g], 99):+.1f}'
    print(f'{f}: smooth sky as mosaicked {pr(S_with)} | offsets part {pr(S_off)} | sky without the offsets {pr(S_without)}')
    np.save(f'{D}/offsetmap_{f}.npy', O / s)
