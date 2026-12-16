"""Where did --clean change the pilot mosaics? |new - old| per filter, in units of the local noise."""
import sys, numpy as np
from astropy.io import fits
from scipy.ndimage import label, maximum_filter
sys.argv = sys.argv[:1]
exec(open('scripts/color1084/render_clean_usm.py').read().split('def hue_rgb')[0].replace("out = sys.argv[1]; os.makedirs(out, exist_ok=True)", ""))
o, n = load('old'), load('new')
for f, *_ in F:
    d = n[f] - o[f]; s = 1.4826 * np.nanmedian(np.abs(o[f] - np.nanmedian(o[f])))
    big = np.abs(d) > 5 * s; lab, k = label(big)
    print(f, 'noise %.4f' % s, 'changed px (>5σ) %d' % big.sum(), 'blobs', k, 'max |Δ| %.2f' % np.nanmax(np.abs(d)),
          'NaN old %d new %d' % (np.isnan(o[f]).sum(), np.isnan(n[f]).sum()))
    if f == 'F158':
        sz = np.bincount(lab.ravel())[1:]; top = np.argsort(sz)[::-1][:8]
        for t in top:
            yy, xx = np.nonzero(lab == t + 1); print('   blob at x=%d y=%d size %d  max old %.1f new %.1f' % (xx.mean(), yy.mean(), sz[t], np.nanmax(o[f][yy, xx]), np.nanmax(n[f][yy, xx])))
