"""CrowdPhot (worktree roman_crowdphot.run_sca) on one sky box of several L2 files.
python run_crop.py OUTDIR BOX FILE_A FILE_B FILE...   (box target from A's M13-ish centre toward B's SCA centre)
Writes OUTDIR/<stem>_cp.csv with full-frame x, y, ra, dec, all point-table columns."""
import sys, time, os
import numpy as np
import roman_datamodels as rdm
from astropy.table import Table
import roman_crowdphot as rcp

out, box = sys.argv[1], int(sys.argv[2])
files = sys.argv[3:]
os.makedirs(out, exist_ok=True)

def load(f):
    return rdm.open(f)

ma, mb = load(files[0]), load(files[4] if len(files) > 4 else files[-1])
c = 2043.5
pa = np.array([c, c]); sky_b = mb.meta.wcs(c, c)
pb = np.array(ma.meta.wcs.invert(*sky_b))
tgt_pix = pa + 0.5 * (pb - pa)
tgt_sky = ma.meta.wcs(*tgt_pix)
print('target A pixel', tgt_pix, 'sky', tgt_sky, flush=True)
for f in files:
    stem = os.path.basename(f).replace('_cal.asdf', '')
    dst = os.path.join(out, f'{stem}_cp.csv')
    if os.path.exists(dst):
        continue
    m = load(f)
    x, y = m.meta.wcs.invert(*tgt_sky)
    x0 = int(round(x)) - box // 2; y0 = int(round(y)) - box // 2
    x0 = min(max(x0, 0), 4088 - box); y0 = min(max(y0, 0), 4088 - box)
    sl = (slice(y0, y0 + box), slice(x0, x0 + box))
    # Full-size arrays (area map + gridded ePSF need detector coordinates), NaN + DO_NOT_USE outside the box.
    data = np.full((4088, 4088), np.nan, np.float32); err = np.ones((4088, 4088), np.float32)
    dq = np.ones((4088, 4088), np.uint32)
    data[sl] = m.data[sl]; err[sl] = m.err[sl]; dq[sl] = m.dq[sl]
    x00, y00 = x0, y0; x0 = y0 = 0
    ph = m.meta.photometry
    t0 = time.time()
    pts, run = rcp.run_sca(data, err, dq, detector=m.meta.instrument.detector,
                           filter_name=m.meta.instrument.optical_element,
                           start_time=str(m.meta.exposure.start_time),
                           photmjsr=float(ph.conversion_megajanskys), pixel_area=float(ph.pixel_area),
                           opts={}, sca_tag=stem)
    pts['x'] += x0; pts['y'] += y0; pts['x_psf'] = pts['x']; pts['y_psf'] = pts['y']
    ra, dec = m.meta.wcs(np.asarray(pts['x']), np.asarray(pts['y']))
    pts['ra'] = ra; pts['dec'] = dec
    pts['exp'] = stem; pts['x0'] = x00; pts['y0'] = y00
    # JUMP_DET at the nearest pixel (diagnostic)
    xi = np.clip(np.round(pts['x']).astype(int), 0, 4087)
    yi = np.clip(np.round(pts['y']).astype(int), 0, 4087)
    pts['dq_pix'] = dq[yi, xi]
    pts.write(dst, overwrite=True)
    print(stem, x00, y00, len(pts), run.get('flag_counts'), f'{time.time() - t0:.0f}s', flush=True)
    m.close()
