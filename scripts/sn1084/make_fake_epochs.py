"""Test fixture: 4 fake 'epochs' of one deep-mosaic tile, each = tile + independent noise
(sigma = 4 x ERR), so the difference images should be pure noise (SNR MAD = 1)."""
import os, sys, numpy as np
from astropy.io import fits
src = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/mosaics_selfcal/filter_F158_n185/tiles/filter_F158_n185_x05y04.fits'
root = sys.argv[1]
h = fits.open(src)
rng = np.random.default_rng(0)
SNE = [(1000, 1000, 24.0), (2000, 3000, 25.5), (3000, 1500, 26.5), (1500, 2500, 27.0)]
open(f'{root}/fake_sne.csv', 'w').write('x,y,mag_peak\n' + ''.join(f'{x+5*4096},{y+4*4096},{m}\n' for x, y, m in SNE))
for k, p in enumerate(['02', '04', '05', '06']):
    d = f'{root}/epochs/plan{p}/filter_F158_n10/tiles'; os.makedirs(d, exist_ok=True)
    E = h['ERR'].data * 4
    S = h[0].data + rng.normal(0, 1, E.shape).astype(np.float32) * np.nan_to_num(E)
    # fake supernovae: Gaussian point sources (sigma 0.9 px), bright in plan 04, fading in 05, gone after
    for (x, y, m) in SNE:
        dm = {'02': None, '04': 0.0, '05': 0.7, '06': None}[p]
        if dm is None: continue
        f = 3631 * 10 ** (-0.4 * (m + dm)) / (1e6 * (0.110 / 206265) ** 2)
        yy, xx = np.mgrid[-10:11, -10:11]; g = np.exp(-(xx**2 + yy**2) / (2 * 0.9**2)); g /= g.sum()
        S[y - 10:y + 11, x - 10:x + 11] += (f * g).astype(np.float32)
    hl = fits.HDUList([fits.PrimaryHDU(S.astype(np.float32), h[0].header),
                       fits.ImageHDU(E.astype(np.float32), h['ERR'].header, name='ERR'),
                       fits.ImageHDU(h['NEXP'].data // 4, h['NEXP'].header, name='NEXP')])
    hl.writeto(f'{d}/filter_F158_n10_x05y04.fits', overwrite=True)
    open(f'{root}/epochs/plan{p}/filter_F158_n10/mosaic_members.csv', 'w').write(
        f'index,visit_id,exposure,filter,start\n0,x,1,F158,2026-10-{1+5*k:02d}T00:00:00\n')
print('ok')
