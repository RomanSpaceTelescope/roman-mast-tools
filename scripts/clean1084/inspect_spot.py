"""Stamp of a mosaic position: SCI, NEXP, and which input SCAs/detector pixels land there.
Usage: python inspect_spot.py FILTERDIR RA DEC OUTPNG [L2DIR]"""
import sys, glob, os, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits; from astropy.wcs import WCS
from astropy.coordinates import SkyCoord; import astropy.units as u
plt.rcParams['font.family'] = 'serif'
d, ra, dec, png = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
c = SkyCoord(ra, dec, unit=(u.hourangle, u.deg))
h = fits.getheader(glob.glob(d + '/*_bin1.fits')[0]); w = WCS(h)
x, y = [float(v) for v in w.world_to_pixel(c)]; print('mosaic px', x, y)
for t in glob.glob(d + '/tiles/*.fits'):
    th = fits.getheader(t); x0, y0 = th['MOSX0'], th['MOSY0']
    if x0 <= x < x0 + th['NAXIS1'] and y0 <= y < y0 + th['NAXIS2']:
        break
f = fits.open(t); i, j = int(round(y - y0)), int(round(x - x0)); r = 40
sci = f[0].data[i - r:i + r, j - r:j + r]; nexp = f['NEXP'].data[i - r:i + r, j - r:j + r]
err = f['ERR'].data[i - r:i + r, j - r:j + r]
med = np.nanmedian(sci); mad = 1.4826 * np.nanmedian(abs(sci - med))
print('tile', os.path.basename(t), 'sky', med, 'rms', mad, 'max', np.nanmax(sci), 'NEXP range', nexp.min(), nexp.max())
fig, ax = plt.subplots(1, 3, figsize=(15, 5))
ax[0].imshow(sci, origin='lower', cmap='gray', vmin=med - 3 * mad, vmax=med + 15 * mad); ax[0].set_title('SCI (sky −3σ … +15σ)')
im = ax[1].imshow((sci - med) / mad, origin='lower', cmap='magma', vmin=0, vmax=30); fig.colorbar(im, ax=ax[1]); ax[1].set_title('(SCI − sky)/rms')
im = ax[2].imshow(nexp, origin='lower', cmap='viridis'); fig.colorbar(im, ax=ax[2]); ax[2].set_title('NEXP')
fig.suptitle(f'{os.path.basename(d)} at {ra} {dec} (80×80 px, 0.11″)'); fig.savefig(png, dpi=110, bbox_inches='tight')
# which inputs land here: open candidate L2s via their WCS
if len(sys.argv) > 5:
    import roman_datamodels as rdm
    inp = pd.read_csv(d + '/mosaic_inputs.csv', dtype={'visit_id': str})
    cand = inp[(inp.x0 <= x) & (inp.x0 > x - 4700) & (inp.y0 <= y) & (inp.y0 > y - 4700)]
    print(len(cand), 'candidate inputs')
    for _, row in cand.iterrows():
        pat = f"{sys.argv[5]}/r{row.visit_id}_{row.exposure:04d}_wfi{row.in_sca:02d}_*_cal.asdf"
        fl = glob.glob(pat)
        if not fl: continue
        m = rdm.open(fl[0]); px, py = m.meta.wcs.invert(c.ra.deg, c.dec.deg)
        if 0 <= px < 4088 and 0 <= py < 4088:
            ix, iy = int(round(px)), int(round(py))
            s = np.asarray(m.data[iy - 6:iy + 7, ix - 6:ix + 7]); dq = np.asarray(m.dq[iy - 6:iy + 7, ix - 6:ix + 7])
            sky = np.nanmedian(np.asarray(m.data[::16, ::16]))
            print(f"{row.visit_id} e{row.exposure} SCA{row.in_sca:02d} det({ix},{iy}) max-sky {np.nanmax(s)-sky:.3f} "
                  f"dq_or {np.bitwise_or.reduce(dq.ravel())} n_dq0 {(dq==0).sum()}/169 dq_at_max {dq.ravel()[np.nanargmax(s)]}")
        m.close()
