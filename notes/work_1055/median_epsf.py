"""Median ePSF of the good exposures of one filter (phot_ownpsf SCA 14 rebuilds) -> FITS for --crowdphot-refit-psf.
python -I median_epsf.py EXPOSURES_DIR FILTER OUT.fits BAD_EXP_NUMBERS(comma)"""
import sys, glob, numpy as np
from astropy.io import fits
sys.path.insert(0, '/home/mrizzo/roman-mast-tools'); import roman_crowd_epsf as rce
d, F, out, bad = sys.argv[1], sys.argv[2].lower(), sys.argv[3], {int(b) for b in sys.argv[4].split(',')}
EP, SCA = (sys.argv[5], int(sys.argv[6])) if len(sys.argv) > 6 else ("2", 14)
fs = [f for f in sorted(glob.glob(f"{d}/010550{EP}*_{F}/*_sca{SCA:02d}_epsf.fits")) if int(f.split("/")[-2][20:24]) not in bad]
arrs, oss = [], set()
for f in fs:
    h = fits.open(f)[0]; a = h.data.astype(float); os_ = int(h.header['OVERSAMP']); oss.add((os_, a.shape))
    arrs.append(a / a.sum() * os_**2)
assert len(oss) == 1, oss
m = np.median(arrs, axis=0); m = m / m.sum() * os_**2
met = rce._metrics(m, os_)
print(F, len(fs), 'good exposures; median ePSF', {k: round(v, 3) for k, v in met.items()})
h = fits.Header([('OVERSAMP', os_), ('FILTER', F.upper()), ("SCA", SCA), ('NEXP', len(fs)), ('EE50', met['ee50_pix']), ('EE80', met['ee80_pix'])])
h['COMMENT'] = 'Median of the good EP2 SCA 14 own-ePSF rebuilds; sum / OVERSAMP**2 = 1.'
fits.PrimaryHDU(m.astype(np.float32), header=h).writeto(out, overwrite=True)
