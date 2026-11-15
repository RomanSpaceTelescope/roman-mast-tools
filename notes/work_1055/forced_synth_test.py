"""Does run_psf_job hold positions fixed? Synthetic 256^2 image, 40 stars, sources given 0.3 px off."""
import sys, numpy as np
sys.path.insert(0, '/home/mrizzo/roman-mast-tools')
import roman_crowdphot as rcp, roman_epsf
from astropy.io import fits
h = fits.open(sys.argv[1])[0]; arr, os_ = h.data.astype(float), int(h.header['OVERSAMP'])
stamp = arr / arr.sum() * os_**2
rng = np.random.default_rng(1); n = 40; N = 256
x, y = rng.uniform(20, N - 20, n), rng.uniform(20, N - 20, n); f = 10 ** rng.uniform(2, 3.5, n)
samp = roman_epsf.epsf_sampler(arr, os_)
img = np.zeros((N, N)); yy, xx = np.mgrid[0:N, 0:N]
for xi, yi, fi in zip(x, y, f):
    img += fi * samp(xx - xi, yy - yi) if callable(samp) else 0
print('model sum / flux', img.sum() / f.sum())
err = np.full_like(img, 0.5); img += rng.normal(0, 0.5, img.shape)
bad = np.zeros(img.shape, np.uint8)
src = dict(x=x + 0.3, y=y - 0.3, flux=f)
base = dict(fit_type='simultaneous', fit_rad=5.0, detect_sigma=1e9, kernel_rad=10, bkg_box_size=25, **rcp._FIT_DEFAULTS)
for name, fit in [('max_step0', {**base, 'max_step': 0.0, 'prune': False, 'max_iter': 1, 'min_iter': 1}),
                  ('freeze', {**base, 'max_step': 0.0, 'prune': False, 'max_iter': 1, 'min_iter': 1, 'freeze_positions_final': True}),
                  ('free', {**base, 'max_iter': 3})]:
    t, run = rcp.run_psf_job(img.astype(np.float32), err.astype(np.float32), bad, stamp, os_, sources=src, fit=fit)
    print(name, 'rows', len(t), {k: v for k, v in run.items() if 'n_' in k or 'pass' in k})
    if len(t) == 0: continue
    tx, ty = np.asarray(t['x']) - 1, np.asarray(t['y']) - 1
    d = np.hypot(tx[:, None] - src['x'][None], ty[:, None] - src['y'][None]); j = d.argmin(1)
    dt = np.hypot(tx[:, None] - x[None], ty[:, None] - y[None]).min(1)
    print(name, 'n', len(t), 'dist to input med/max', np.median(d.min(1)).round(4), d.min(1).max().round(4),
          'to truth med', np.median(dt).round(4), 'flux ratio med', np.median(np.asarray(t['flux']) / f[j]).round(4))
