"""Gaussian-fit FWHM (native px) of roman-phot ePSFs (1012, 1015) and STPSF (pixel-convolved),
same fit for both: elliptical 2D Gaussian (+ free amplitude, centre, angle) to the oversampled
array within R_FIT native px of the peak; FWHM = 2.3548 sqrt(sx sy)."""
import glob, os, sys, numpy as np, pandas as pd
from astropy.io import fits
from astropy.modeling import models, fitting
from scipy.ndimage import uniform_filter
R_FIT = 2.0
root = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo'
out = f'{root}/analysis/epsf_fwhm'

def gfwhm(a, os_):
    a = np.asarray(a, float); ny, nx = a.shape
    yy, xx = np.mgrid[:ny, :nx]
    j, i = np.unravel_index(np.nanargmax(a), a.shape)
    m = (np.hypot(xx - i, yy - j) <= R_FIT * os_) & np.isfinite(a)
    g0 = models.Gaussian2D(a[j, i], i, j, 0.5 * os_, 0.5 * os_)
    g = fitting.LevMarLSQFitter()(g0, xx[m], yy[m], a[m])
    return 2.3548 * np.sqrt(abs(g.x_stddev.value * g.y_stddev.value)) / os_

if sys.argv[1] == 'data':
    rows = []
    for prog in ('01012', '01015'):
        for f in sorted(glob.glob(f'{root}/{prog}/exposures/*/*_sca??_epsf.fits')):
            h = fits.open(f)[0]; hd = h.header
            rows.append(dict(program=prog[1:], exp=hd['EXPOSURE'], sca=hd['SCA'], filter=hd['FILTER'],
                             fwhm_gauss=gfwhm(h.data, hd['OVERSAMP']), fwhm_halfmax=hd.get('FWHM')))
    pd.DataFrame(rows).to_csv(f'{out}/epsf_fwhm_gauss_all.csv', index=False)
else:
    import stpsf
    OS = 3; rows = []
    for f in ['F087', 'F106', 'F129', 'F158', 'F184']:
        for sca in range(1, 19):
            w = stpsf.WFI(); w.filter = f; w.detector = f'SCA{sca:02d}'
            a = w.calc_psf(oversample=OS, fov_pixels=25)['OVERSAMP'].data
            rows.append(dict(filter=f, sca=sca, fwhm_gauss=gfwhm(uniform_filter(a, OS, mode='constant'), OS)))
            print(rows[-1], flush=True)
    pd.DataFrame(rows).to_csv(f'{out}/stpsf_fwhm_gauss.csv', index=False)
