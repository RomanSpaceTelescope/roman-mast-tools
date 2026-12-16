"""Is the sky dome fixed to the focal plane? Block-median sky of the same filter in two programs,
in mosaic-grid pixels (both grids are aligned with the first exposure's detectors, so grid
position ≈ focal-plane position), sources masked, compared map to map.
usage: dome_compare.py OUT.png FILTER MOSAIC_A.fits MOSAIC_B.fits [--block 128]"""
import sys, numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'serif'
out, flt, fa, fb = sys.argv[1:5]; b = 128
def blocks(p):
    d = fits.open(p, memmap=True)[0].data; ny, nx = d.shape[0] // b, d.shape[1] // b; m = np.full((ny, nx), np.nan)
    for j in range(ny):
        row = np.asarray(d[j*b:(j+1)*b, :nx*b], np.float32).reshape(b, nx, b).transpose(1, 0, 2).reshape(nx, -1)
        with np.errstate(all='ignore'): m[j] = np.nanmedian(row, 1)
    med = np.nanmedian(m); s = 1.4826 * np.nanmedian(np.abs(m - med))
    for _ in range(3):                      # mask galaxies/halos: one-sided clip about a smooth map
        sm = median_filter(np.where(np.isfinite(m), m, med), 15); m = np.where(m - sm > 2 * s, np.nan, m)
    return 100 * (m / np.nanmedian(m) - 1)
A, B = blocks(fa), blocks(fb); sh = (min(A.shape[0], B.shape[0]), min(A.shape[1], B.shape[1])); A, B = A[:sh[0], :sh[1]], B[:sh[0], :sh[1]]
ok = np.isfinite(A) & np.isfinite(B); r = np.corrcoef(A[ok], B[ok])[0, 1]; k = np.polyfit(B[ok], A[ok], 1)[0]
fig, ax = plt.subplots(1, 4, figsize=(20, 4.6))
for a, im, t in zip(ax[:3], [A, B, A - B], ['1060 NGC 1316', '1061 Abell 3128', '1060 − 1061']):
    m = a.imshow(im, origin='lower', cmap='RdBu_r', vmin=-5, vmax=5); a.set_title(f'{flt} {t}: sky, % (grid px / {b})'); plt.colorbar(m, ax=a, fraction=.03)
ax[3].plot(B[ok], A[ok], ',', alpha=.3); ax[3].plot([-6, 6], [-6, 6], 'k:'); ax[3].set_xlim(-6, 6); ax[3].set_ylim(-6, 6)
ax[3].set_xlabel('1061 sky (%)'); ax[3].set_ylabel('1060 sky (%)'); ax[3].set_title(f'r = {r:.2f}, slope {k:.2f}, rms(1060−1061) {np.nanstd((A-B)[ok]):.2f} %')
fig.tight_layout(); fig.savefig(out, dpi=80)
print(f'{flt}: r = {r:.2f}, slope {k:.2f}, rms A {np.nanstd(A[ok]):.2f} %, B {np.nanstd(B[ok]):.2f} %, A-B {np.nanstd((A-B)[ok]):.2f} %')
