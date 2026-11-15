# Shareable export of a light-curve folder (dia/lc, phot/lc_r2.5_decontam, ...):
#   <out>/<name>.fits   HDU 1 STARS (one row per star), HDU 2 EXPOSURES (one row per exposure, time order),
#                       HDU 3 FLUX, HDU 4 FLUX_ERR (float32 images, n_stars x n_exposures, uJy; NaN = no measurement)
#   <out>/stars/<star>.csv  one CSV per candidate / recovered or saturated-halo known variable (var/candidates_final.csv)
#   <out>/README.txt
# Stars kept: unsaturated, flux_nat > --min-flux DN/s (fainter ones are mostly spurious blank-sky detections), measured
# in > --min-coverage of the exposures. RA/Dec from the reference exposure's gwcs (master x/y are its native pixels).
# Flux in uJy = DN/s x PHOTMJSR (MJy/sr per DN/s) x pixel area (sr) x 1e12, from the L2 metadata; AB = 23.9 - 2.5 log10 uJy.
#   python export_lc.py LCDIR NAME [--min-flux 30] [--min-coverage 0.8] [--method TEXT] [--dither-correct]
import argparse, sys, json
from pathlib import Path
import numpy as np, pandas as pd, asdf
from astropy.io import fits
from astropy.table import Table
from astropy.time import Time

S = Path(__file__).resolve().parent
L2 = Path('/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/l2_mast/F146_wfi02')
REF = L2 / 'r0105501001001004001_0001_wfi02_f146_cal.asdf'

ap = argparse.ArgumentParser()
ap.add_argument('lcdir'); ap.add_argument('name')
ap.add_argument('--min-flux', type=float, default=30); ap.add_argument('--min-coverage', type=float, default=0.8)
ap.add_argument('--method', default='')
ap.add_argument('--dither-correct', action='store_true', help='divide by the per-pointing median (aperture curves only)')
a = ap.parse_args()
LCD = Path(a.lcdir); OUT = S / 'share' / a.name; (OUT / 'stars').mkdir(parents=True, exist_ok=True)

m = pd.read_csv(S / 'master_sca02.csv')
flag = lambda c: (m[c].astype(str) == 'True').values
z = np.load(LCD / 'lightcurves.npz', allow_pickle=True)
F, E, mjd, exps = z['F'], z['E'], z['mjd'], z['exps']
with asdf.open(REF, lazy_load=True) as af:
    r = af['roman']; ph = r['meta']['photometry']
    PHOT, AREA = float(ph['conversion_megajanskys']), float(ph['pixel_area'])
    exptime = float(r['meta']['exposure'].get('exposure_time', 0) or r['meta']['exposure'].get('effective_exposure_time', 0) or 0)
    ra, dec = r['meta']['wcs'](m.x_nat.values, m.y_nat.values)
TO_UJY = PHOT * AREA * 1e12
fn = m.flux_nat.values
cov = np.isfinite(F).mean(1)
keep = np.flatnonzero(~flag('saturated') & (fn > a.min_flux) & (cov > a.min_coverage))
print(f'{len(keep)} stars kept of {len(m)} (unsaturated, flux_nat > {a.min_flux:g} DN/s, coverage > {a.min_coverage:g})', flush=True)
order = np.argsort(mjd)
Fk = F[keep][:, order].astype(np.float32); Ek = E[keep][:, order].astype(np.float32)
exps, mjd = exps[order], mjd[order]
point = np.array([e[16:19] + '_' + e[20:] for e in exps])
if a.dither_correct:
    R = Fk / np.nanmedian(Fk, 1)[:, None]
    for p in np.unique(point):
        k = point == p
        T = np.nanmedian(R[:, k], 1)[:, None]
        Fk[:, k] /= T; Ek[:, k] /= T
med = np.nanmedian(Fk, 1)
rel = Fk / med[:, None]
rms = 1.4826 * np.nanmedian(np.abs(rel - np.nanmedian(rel, 1)[:, None]), 1)
errrel = np.nanmedian(Ek / med[:, None], 1)

# candidates and known variables
cf = pd.read_csv(S / 'var/candidates_final.csv')
kv = pd.read_csv(S / 'var/known_variables_match.csv')
ctype = np.full(len(m), '', object); cname = np.full(len(m), '', object)
for r_ in cf.itertuples():
    ctype[r_.id] = r_.type; cname[r_.id] = '' if str(r_.catalogue) in ('new', '?', 'nan') else str(r_.catalogue)
for r_ in kv.dropna(subset=['id']).itertuples():
    i = int(r_.id)
    if r_.sep < 1.0 and not cname[i]:
        cname[i] = ' '.join(str(r_.name).split())

ab = lambda f: 23.9 - 2.5 * np.log10(np.clip(f * TO_UJY, 1e-9, None))
stars = Table(dict(
    star_id=m.id.values[keep] if 'id' in m else keep, ra=ra[keep], dec=dec[keep], x_ref=m.x_nat.values[keep], y_ref=m.y_nat.values[keep],
    flux_ref_ujy=(fn[keep] * TO_UJY).astype(np.float32), mag_ab=ab(fn[keep]).astype(np.float32),
    median_flux_ujy=(med * TO_UJY).astype(np.float32), rms_rel=rms.astype(np.float32), err_rel=errrel.astype(np.float32),
    coverage=cov[keep].astype(np.float32), near_saturated=flag('near_saturated')[keep], isolated=flag('iso')[keep],
    bright_unreliable=fn[keep] > 5000, candidate_type=ctype[keep].astype(str), catalogue_name=cname[keep].astype(str)))
stars['ra'].unit = stars['dec'].unit = 'deg'; stars['flux_ref_ujy'].unit = stars['median_flux_ujy'].unit = 'uJy'
desc = {'star_id': 'row of the master list (drizzle star list)', 'x_ref': 'native px of the reference exposure 0105501001001004001_0001 (0-based)',
        'flux_ref_ujy': 'flux from the deep x4 drizzle star list', 'mag_ab': 'F146 AB of flux_ref', 'median_flux_ujy': 'median of the light curve',
        'rms_rel': 'robust rms per exposure, fraction of median (1.4826 MAD)', 'err_rel': 'median pipeline error, fraction of median',
        'coverage': 'fraction of exposures with a measurement', 'near_saturated': 'inside the halo of a saturated star',
        'isolated': 'no star > 0.3x within 2 px', 'bright_unreliable': '> 5000 DN/s: core saturates in 66 s, pointing-dependent x1.9 jumps',
        'candidate_type': 'our variability candidate class (empty = none)', 'catalogue_name': 'SIMBAD name if matched within 1 px'}
ex = Table(dict(exposure=exps.astype(str), visit_id=np.array([e[:19] for e in exps]), observation=np.array([int(e[13:16]) for e in exps]),
                visit=np.array([int(e[16:19]) for e in exps]), exposure_in_visit=np.array([int(e[20:]) for e in exps]),
                mjd_start=mjd, mjd_mid=mjd + 33 / 86400))
ex['mjd_start'].unit = ex['mjd_mid'].unit = 'd'
h0 = fits.PrimaryHDU()
hd = h0.header
hd['TELESCOP'] = 'Roman'; hd['INSTRUME'] = 'WFI'; hd['DETECTOR'] = 'WFI02'; hd['FILTER'] = 'F146'; hd['PROGRAM'] = '01055'
hd['TARGET'] = 'M13'; hd['NSTARS'] = len(keep); hd['NEXP'] = len(exps)
hd['METHOD'] = (a.method or LCD.name)[:68]; hd['DITHCORR'] = (a.dither_correct, 'divided by per-pointing median')
hd['PHOTMJSR'] = (PHOT, 'MJy/sr per DN/s (L2 meta.photometry)'); hd['PIXAREA'] = (AREA, 'sr per pixel')
hd['TOUJY'] = (TO_UJY, 'uJy per DN/s'); hd['ABZP_DN'] = (float(23.9 - 2.5 * np.log10(TO_UJY)), 'AB mag of 1 DN/s')
hd['TIMESYS'] = 'UTC'; hd['TIMEREF'] = ('LOCAL', 'not barycentric-corrected')
hd['COMMENT'] = 'HDU STARS: one row per star; EXPOSURES: one row per exposure (time order);'
hd['COMMENT'] = 'FLUX / FLUX_ERR: [star, exposure] in uJy, NaN = no measurement.'
hs = fits.BinTableHDU(stars, name='STARS')
for k, (col, d) in enumerate([(c, desc.get(c, '')) for c in stars.colnames]):
    if d:
        hs.header[f'TCOMM{k + 1}'] = d[:68]
he = fits.BinTableHDU(ex, name='EXPOSURES')
hf = fits.ImageHDU((Fk * TO_UJY).astype(np.float32), name='FLUX'); hf.header['BUNIT'] = 'uJy'
hfe = fits.ImageHDU((Ek * TO_UJY).astype(np.float32), name='FLUX_ERR'); hfe.header['BUNIT'] = 'uJy'
fits.HDUList([h0, hs, he, hf, hfe]).writeto(OUT / f'{a.name}.fits', overwrite=True)
print('wrote', OUT / f'{a.name}.fits', flush=True)

# per-star CSVs for candidates and known variables with a light curve
pos = {int(s): k for k, s in enumerate(keep)}
listed = sorted(set(cf.id) | {int(i) for i, n in zip(range(len(m)), cname) if n})
n_csv = 0
for i in listed:
    if i not in pos:
        continue
    k = pos[i]
    lab = (cname[i] or ctype[i] or 'star').replace(' ', '').replace('[', '').replace(']', '').replace('/', '-').replace('?', '_candidate')
    pd.DataFrame(dict(exposure=exps, mjd_mid=mjd + 33 / 86400, flux_ujy=Fk[k] * TO_UJY, flux_err_ujy=Ek[k] * TO_UJY,
                      flux_rel=Fk[k] / med[k])).to_csv(OUT / 'stars' / f'{i}_{lab}.csv', index=False, float_format='%.6g')
    n_csv += 1
(OUT / 'README.txt').write_text(f"""M13 (Roman program 1055), WFI02, F146: light curves of {len(keep)} stars over {len(exps)} exposures
({(mjd[-1] - mjd[0]) * 24:.1f} h, 66 s exposures, observations 4-13).
Method: {a.method or LCD.name}{' (dither-corrected)' if a.dither_correct else ''}.

{a.name}.fits
  STARS      one row per star: star_id, ra/dec (deg, ICRS), reference pixel, reference flux and AB mag, median flux,
             robust rms and median error (fractions of the median), coverage, flags, our candidate class, SIMBAD name.
  EXPOSURES  one row per exposure, time order: name, visit id, observation / visit / exposure number, MJD (UTC) start and mid.
  FLUX       float32 image [star, exposure] in uJy (row = STARS row, column = EXPOSURES row); NaN = no measurement.
  FLUX_ERR   same, 1-sigma errors.
  1 DN/s = {TO_UJY:.5f} uJy, i.e. AB = {23.9 - 2.5 * np.log10(TO_UJY):.2f} - 2.5 log10(DN/s); AB = 23.9 - 2.5 log10(uJy).

stars/       one CSV per candidate or catalogued variable with a light curve ({n_csv} files):
             exposure, mjd_mid, flux_ujy, flux_err_ujy, flux_rel (flux / median).

Caveats
- Stars brighter than 5000 DN/s (AB < 17.8; column bright_unreliable) jump by x1.9 at some pointings: not usable.
- Saturated stars (incl. the RR Lyrae and W Vir variables) are not included.
- Times are UTC, not barycentric. Read in Python: from astropy.io import fits; h = fits.open('{a.name}.fits');
  h['FLUX'].data[i] is star h['STARS'].data[i].
""")
print(f'{n_csv} star CSVs, README -> {OUT}')
