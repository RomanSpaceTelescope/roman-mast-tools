"""Per-SCA-footprint sky level in a roman-mosaic bin1 FITS (block clipped medians)."""
import sys, glob, os, numpy as np, csv
from astropy.io import fits
from matplotlib.path import Path
B = 128
def blocks(f):
    h = fits.open(f, memmap=True); d = None
    for x in h:
        if x.data is not None and x.data.ndim == 2: d = x.data; break
    ny, nx = d.shape; out = np.full((ny // B, nx // B), np.nan, np.float32)
    for j in range(ny // B):
        strip = np.asarray(d[j*B:(j+1)*B, :nx//B*B], np.float32).reshape(B, nx//B, B)
        strip = strip.transpose(1, 0, 2).reshape(nx//B, -1)
        for i in range(nx // B):
            v = strip[i]; v = v[np.isfinite(v)]
            if v.size < 0.5 * B * B: continue
            m = np.median(v); s = 1.4826 * np.median(np.abs(v - m))
            for _ in range(3):
                v = v[v < m + 2*s]; m = np.median(v); s = 1.4826 * np.median(np.abs(v - m))
            out[j, i] = m
    return out
for mdir in sys.argv[1:]:
    f = glob.glob(os.path.join(mdir, '*_bin1.fits'))[0]
    bl = blocks(f)
    np.save(os.path.join('/tmp', os.path.basename(os.path.dirname(mdir.rstrip('/'))) + '_' + os.path.basename(mdir.rstrip('/')) + '_blocks.npy'), bl)
    fp = {}
    for r in csv.DictReader(open(os.path.join(mdir, 'mosaic_footprint.csv'))):
        fp.setdefault(int(r['sca']), []).append((float(r['x']) / B, float(r['y']) / B))
    yy, xx = np.mgrid[:bl.shape[0], :bl.shape[1]] + 0.5
    pts = np.c_[xx.ravel(), yy.ravel()]
    allmed = np.nanmedian(bl)
    res = {s: np.nanmedian(bl.ravel()[Path(p).contains_points(pts)]) for s, p in sorted(fp.items())}
    print(os.path.basename(mdir.rstrip('/')), 'sky %.4f' % allmed, ' '.join('%d:%+.1f' % (s, 100*(v/allmed-1)) for s, v in res.items()))
