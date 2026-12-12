"""Forced multi-band aperture photometry on the 1084 deep mosaics (one shared grid for all 5 filters).

Detection = the F158 roman-phot --mosaic-dir catalogue (point + extended sources; F158 is the deepest band).
For every source, in every band, at the same mosaic (x, y):
  circular apertures r = 3, 5, 10 px (0.33", 0.55", 1.1"), sky = sigma-clipped median in a 20-30 px annulus
  (other detections' cores masked), flux in µJy, error from the mosaic ERR × the band tile's correlated-noise factor
  (roman-phot summary depth_ap_err_ratio, never < 1); for point sources also the STPSF total-flux correction per band and radius
  (WFI10 centre, as roman-phot) and the band tile's ap_corr_sys_mag.
One task = one tile of the F158 grid (padded with 40 px of its neighbours). SLURM array: --task N (1-based) or --tile x03y03.
Usage: python scripts/phot1084/forced_phot.py MOSAIC_ROOT PHOT_ROOT OUTDIR (--tile T | --task N)"""
import sys, os, argparse, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from roman_phot import mosaic_tiles, load_mosaic_tile, _mosaic_pixel_area
from roman_photometry import make_aperture_correction
from photutils.aperture import CircularAperture, CircularAnnulus, aperture_photometry
from astropy.stats import sigma_clipped_stats

BANDS = ['F087_n12', 'F106_n24', 'F129_n48', 'F158_n213', 'F184_n108']
RADII = [3.0, 5.0, 10.0]; ANN = (20.0, 30.0); PAD = 40
ap = argparse.ArgumentParser(); ap.add_argument('mosaic_root'); ap.add_argument('phot_root'); ap.add_argument('out')
ap.add_argument('--tile'); ap.add_argument('--task', type=int)
a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)

ref = mosaic_tiles(f'{a.mosaic_root}/filter_F158_n213')
names = [t[0] for t in ref]
tile = a.tile or names[a.task - 1]
# detections owned by this tile (roman-phot assigns each source to one tile: no duplicates)
pd_ = f'{a.phot_root}/filter_F158_n213/filter_F158_n213_'
pt = pd.read_csv(pd_ + 'point_sources.csv', usecols=['tile', 'x_mosaic', 'y_mosaic', 'ra', 'dec', 'bs_flag', 'mag_aper'])
ex = pd.read_csv(pd_ + 'extended_sources.csv', usecols=['tile', 'x_mosaic', 'y_mosaic', 'ra', 'dec', 'bs_flag', 'mag_ab',
                                                        'semimajor_axis', 'ellipticity'])
pt = pt[pt.tile == tile].assign(det_class='point').rename(columns={'mag_aper': 'mag_f158_det'})
ex = ex[ex.tile == tile].assign(det_class='extended').rename(columns={'mag_ab': 'mag_f158_det'})
det = pd.concat([pt, ex], ignore_index=True)
print(f'tile {tile}: {len(pt)} point + {len(ex)} extended', flush=True)
if len(det) == 0:
    sys.exit(0)

apc_cache = {}
def stpsf_corr(band, r):
    k = (band, r)
    if k not in apc_cache:
        apc_cache[k] = float(make_aperture_correction(band, 'WFI10', r, image_shape=(4088, 4088))(2043.5, 2043.5)[0])
    return apc_cache[k]

out = det.copy()
for lab in BANDS:
    band = lab[:4]; bl = band.lower()
    tl = mosaic_tiles(f'{a.mosaic_root}/filter_{lab}')
    idx = [i for i, t in enumerate(tl) if t[0] == tile]
    summ = pd.read_csv(f'{a.phot_root}/filter_{lab}/filter_{lab}_summary.csv')
    srow = summ[summ.sca == (idx[0] + 1)] if idx else summ.iloc[:0]
    ratio = max(1.0, float(srow.depth_ap_err_ratio.iloc[0])) if len(srow) and np.isfinite(srow.depth_ap_err_ratio.iloc[0]) else max(1.0, float(summ.depth_ap_err_ratio.median()))
    sysm = abs(float(srow.ap_corr_sys_mag.iloc[0])) if len(srow) and np.isfinite(srow.ap_corr_sys_mag.iloc[0]) else abs(float(summ.ap_corr_sys_mag.median()))
    if not idx:      # this band has no tile here (e.g. F087 outside its footprint)
        for r in RADII:
            out[f'flux_{bl}_r{int(r)}'] = np.nan; out[f'flux_{bl}_r{int(r)}_err'] = np.nan
        out[f'nexp_{bl}'] = 0; continue
    data, err, dq, nexp, hdr = load_mosaic_tile(tl, idx[0], PAD)
    h0 = tl[idx[0]][2]; bx0, by0 = int(h0['MOSX0']) - PAD, int(h0['MOSY0']) - PAD
    # MJy/sr → µJy per pixel
    to_ujy = 1e12 * _mosaic_pixel_area(hdr)
    good = (nexp > 0) & np.isfinite(data)
    data = np.where(good, data, np.nan).astype(float) * to_ujy
    var = np.where(good, err.astype(float) ** 2, np.nan) * to_ujy ** 2
    pos = np.column_stack([out.x_mosaic.values - bx0, out.y_mosaic.values - by0])
    # sky: clipped median of the annulus, other detections' cores masked (r < 5 px)
    yy, xx = np.mgrid[0:data.shape[0], 0:data.shape[1]]
    srcmask = np.zeros(data.shape, bool)
    for x, y in pos:
        ix, iy = int(round(x)), int(round(y))
        srcmask[max(iy - 5, 0):iy + 6, max(ix - 5, 0):ix + 6] = True
    dm = np.where(srcmask, np.nan, data)
    sky = np.full(len(pos), np.nan)
    for i, m in enumerate(CircularAnnulus(pos, *ANN).to_mask(method='center')):
        v = m.get_values(dm); v = v[np.isfinite(v)]
        if v.size > 30:
            sky[i] = sigma_clipped_stats(v, sigma=3, maxiters=5)[1]
    filled = np.nan_to_num(data); bad = ~np.isfinite(data)
    for r in RADII:
        apr = CircularAperture(pos, r)
        t = aperture_photometry(filled, apr, error=np.sqrt(np.nan_to_num(var)), mask=bad)
        nbad = aperture_photometry(bad.astype(float), apr)['aperture_sum']
        area = apr.area
        f = np.asarray(t['aperture_sum']) - sky * area
        e = np.asarray(t['aperture_sum_err']) * ratio
        f[np.asarray(nbad) > 0.05 * area] = np.nan
        out[f'flux_{bl}_r{int(r)}'] = f; out[f'flux_{bl}_r{int(r)}_err'] = e
        out[f'apcorr_{bl}_r{int(r)}'] = stpsf_corr(band, r)
    ix = np.clip(np.round(pos[:, 0]).astype(int), 0, data.shape[1] - 1); iy = np.clip(np.round(pos[:, 1]).astype(int), 0, data.shape[0] - 1)
    out[f'nexp_{bl}'] = nexp[iy, ix]; out[f'sky_{bl}'] = sky
    out[f'err_ratio_{bl}'] = ratio; out[f'sys_{bl}'] = sysm
    # point sources: total magnitude from the 0.33" aperture; everything: 0.55" aperture magnitude (colours)
    with np.errstate(divide='ignore', invalid='ignore'):
        ftot = out[f'flux_{bl}_r3'] * out[f'apcorr_{bl}_r3']
        out[f'mag_{bl}_tot'] = np.where(out.det_class == 'point', -2.5 * np.log10(ftot) + 23.9, np.nan)
        out[f'mag_{bl}_tot_err'] = np.where(out.det_class == 'point',
            np.hypot(1.0857 * out[f'flux_{bl}_r3_err'] / out[f'flux_{bl}_r3'], sysm), np.nan)
        out[f'mag_{bl}_r5'] = -2.5 * np.log10(out[f'flux_{bl}_r5']) + 23.9
        out[f'mag_{bl}_r5_err'] = 1.0857 * out[f'flux_{bl}_r5_err'] / out[f'flux_{bl}_r5']
        out[f'snr_{bl}_r5'] = out[f'flux_{bl}_r5'] / out[f'flux_{bl}_r5_err']
    print(f'  {band}: nexp>0 {np.mean(out[f"nexp_{bl}"] > 0):.2f}, err ratio {ratio:.2f}, sys {sysm:.3f}, '
          f'median SNR(r5) {np.nanmedian(out[f"snr_{bl}_r5"]):.1f}', flush=True)
out.to_parquet(f'{a.out}/forced_{tile}.parquet', index=False)
print('wrote', f'{a.out}/forced_{tile}.parquet', len(out))
