"""M13 (1055) test: CrowdPhot with an ePSF rebuilt from the SCA's own stars instead of the
in-focus CRDS ePSF, free and forced at the super-catalog positions; EP1 vs EP2 per variant.

python -I psf_refit_test.py OUT FILTER
Per exposure (EP1 SCA 2 / EP2 SCA 14, exp 0001 of the filter):
  seed = roman-phot ePSF of a neighbouring SCA in the same exposure (uncrowded),
  rebuild = roman_crowd_epsf.estimate on the old CrowdPhot catalog (neighbour-subtracted),
  free = CrowdPhot (same settings as roman-phot) with the rebuilt ePSF,
  forced = CrowdPhot at catalog positions (n_det >= 2), max_step 0, no detection/prune.
Stages cached in OUT/<label>/ (rerun skips them).
"""
import glob, json, os, sys, time
import numpy as np, pandas as pd
sys.path.insert(0, '/home/mrizzo/roman-mast-tools')
import roman_catalog_force as rcf, roman_crowdphot as rcp, roman_crowd_epsf as rce, roman_phot, roman_dumo, roman_epsf
from astropy.io import fits
from astropy.wcs import WCS
from scipy.spatial import cKDTree

OUT, F = sys.argv[1], sys.argv[2].lower()
X = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055'
OBS = {'f213': ('001', '001'), 'f158': ('014', '005'), 'f146': ('003', '007'), 'f087': ('002', '016')}[F]
CASES = [  # epoch, label, sca, folder with the CrowdPhot catalog, neighbour SCAs for the seed
    (1, f'0105501001001{OBS[0]}001_0001_{F}', 2, f'{X}/exposures', (1, 3, 5)),
    (2, f'0105502001001{OBS[1]}001_0001_{F}', 14, f'{X}/analysis/m13_ep2/phot_sca14/01055/exposures', (13, 15, 11))]
FIT = dict(fit_type='simultaneous', fit_rad=5.0, detect_sigma=5.0, kernel_rad=10, bkg_box_size=25,
           max_iter=3, **rcp._FIT_DEFAULTS)
FORCED = {**FIT, 'max_step': 0.0, 'detect_sigma': 1e9, 'prune': False, 'max_iter': 1, 'min_iter': 1,
          'freeze_positions_final': True}
log = lambda *a: print(time.strftime('%H:%M:%S'), *a, flush=True)

cat = pd.read_csv(f'{X}/analysis/m13_ep2/catalog/01055_catalog.csv',
                  usecols=['roman_source_id', 'ra', 'dec', 'n_det', f'{F}_flux'])
cat = cat[cat.n_det >= 2].reset_index(drop=True)
log('catalog sources n_det>=2:', len(cat))


def summary_row(folder, lab, sca):
    s = pd.read_csv(glob.glob(f'{folder}/{lab}/*_summary.csv')[0])
    return s[s.sca == sca].iloc[0]


def mags(tab, conv, area, dmag):
    tab = tab.copy(); tab['x'] = tab['x'] + 1.0; tab['y'] = tab['y'] + 1.0   # run_psf_job is 0-based already
    t = rcp.to_point_table(tab, conv, area).to_pandas()
    t['mag'] = t.mag_ab + dmag
    return t


res = {}
for ep, lab, sca, folder, nbrs in CASES:
    od = f'{OUT}/{lab}'; os.makedirs(od, exist_ok=True)
    srow = summary_row(folder, lab, sca)
    dmag = float(srow.get('zp_correction_dmag', 0) or 0)
    log(lab, 'SCA', sca, 'stream')
    a = rcf.stream_sca(rcf._sca_filename(lab, sca) if hasattr(rcf, '_sca_filename') else
                       f'r{lab[:19]}_{lab[20:24]}_wfi{sca:02d}_{lab[25:]}_cal.asdf', sca, dumo=True)
    d = roman_phot.DEFAULT_PHOT_PARAMS
    delta, _, _ = roman_dumo.uniform_delta(a['data'], a['dumo'], a['dq'], a['err'], jumps=d['dumo_jumps'],
                                           nsigma=float(d['dumo_cr_nsigma']), frac=float(d['dumo_cr_frac']))
    img = (a['data'] + delta).astype(np.float32); del delta
    err, dq, conv, area = a['err'], a['dq'], a['photcal'], a['pixel_area']
    bad = ((np.asarray(dq).astype(np.int64) & rcp.BAD_DQ_BITS) != 0) | ~np.isfinite(img) | ~np.isfinite(err)
    refs = rcp.crds_references(a['detector'], a['filter_name'], a['start_time'])
    wcs = WCS(a['wcs_hdr'])

    # old CrowdPhot catalog of this SCA
    old = pd.read_csv(glob.glob(f'{folder}/{lab}/*_point_sources.csv')[0])
    old = old[old.sca == sca].reset_index(drop=True)
    old['mag'] = old.mag_ab + dmag

    # seed: neighbour-SCA roman-phot ePSF
    seeds = {}
    for n in nbrs:
        p = glob.glob(f'{X}/exposures/{lab}/{lab}_sca{n:02d}_epsf.fits')
        if p:
            h = fits.open(p[0])[0]; seeds[n] = (h.data.astype(float), int(h.header['OVERSAMP']), h.header)
    n0 = next(iter(seeds))
    seed = seeds[n0][:2]
    info = {'seed_sca': n0, 'seed_ee80': {n: s[2]['EE80'] for n, s in seeds.items()},
            'seed_fwhm': {n: s[2]['FWHM'] for n, s in seeds.items()}}
    ef = f'{od}/epsf_rebuilt.fits'
    if os.path.exists(ef):
        h = fits.open(ef)[0]; arr, os_ = h.data.astype(float), int(h.header['OVERSAMP'])
        info['rebuilt'] = json.load(open(f'{od}/epsf_rebuilt.json'))
    else:
        log('rebuild ePSF from', len(old), 'rows, seed SCA', n0)
        mask, _ = roman_phot.roman_epsf_mask(dq, img)
        good = old.get('cp_flag', pd.Series([''] * len(old))).fillna('').astype(str) == ''
        arr, inf = rce.estimate(img.astype(float) * conv, err.astype(float) * conv, mask,
                                old.x.values, old.y.values, np.where(good, old.flux_psf.values, np.nan),
                                old.snr.values, seed, quiet=False)
        os_ = int(inf['oversampling'])
        inf = {k: (v if isinstance(v, (int, float, str)) else str(v)) for k, v in inf.items() if k != 'history'}
        info['rebuilt'] = inf
        fits.PrimaryHDU(arr.astype(np.float32), header=fits.Header(
            [('OVERSAMP', os_), ('INFO', json.dumps(inf)[:60])])).writeto(ef, overwrite=True)
        json.dump(inf, open(f'{od}/epsf_rebuilt.json', 'w'), indent=1)
    info['rebuilt_metrics'] = rce._metrics(arr, os_)
    info['seed_metrics'] = rce._metrics(seed[0], seed[1])
    log('ePSF seed', info['seed_metrics'], 'rebuilt', info['rebuilt_metrics'])
    stamp = arr / arr.sum() * os_ ** 2   # roman_epsf convention: sum / OVERSAMP**2 = 1

    out = {'old': old}
    for kind in ('free', 'forced'):
        fp = f'{od}/{kind}.csv'
        if not os.path.exists(fp):
            src = None; fit = FIT
            if kind == 'forced':
                x, y = wcs.all_world2pix(cat.ra.values, cat.dec.values, 0)
                # per-SCA shift: old CrowdPhot positions vs the WCS (median of matched stars)
                ox, oy = wcs.all_world2pix(old.ra.values, old.dec.values, 0)
                dx, dy = np.nanmedian(old.x.values - ox), np.nanmedian(old.y.values - oy)
                x, y = x + dx, y + dy
                ny, nx = img.shape
                ins = (x > 1) & (x < nx - 2) & (y > 1) & (y < ny - 2)
                fl = cat[f'{F}_flux'].values * 1e-6 / (area * 1e6) / conv   # uJy -> DN/s summed
                src = dict(x=x[ins], y=y[ins], flux=np.where(np.isfinite(fl[ins]) & (fl[ins] > 0), fl[ins], 1.0))
                np.save(f'{od}/forced_index.npy', np.flatnonzero(ins))
                json.dump([float(dx), float(dy)], open(f'{od}/forced_shift.json', 'w'))
                info['forced_shift_px'] = [float(dx), float(dy)]; info['forced_n'] = int(ins.sum())
                fit = FORCED
            log(lab, kind, 'CrowdPhot', 'sources' if src is None else len(src['x']))
            t0 = time.time()
            tab, run = rcp.run_psf_job(img, err, bad, stamp, os_, sources=src, area=refs.get('area', ''),
                                       fit=fit, timeout=4 * 3600)
            info[f'{kind}_t'] = time.time() - t0; info[f'{kind}_run'] = {k: v for k, v in run.items() if isinstance(v, (int, float, str))}
            tab.write(fp, format='ascii.csv', overwrite=True)
        from astropy.table import Table
        t = mags(Table.read(fp, format='ascii.csv'), conv, area, dmag)
        t['ra'], t['dec'] = wcs.all_pix2world(t.x.values, t.y.values, 0)
        if kind == 'forced':
            # CrowdPhot keeps the input order with prune off; check by position
            idx = np.load(f'{od}/forced_index.npy')
            # CrowdPhot drops some inputs: match the rest back to the input positions
            x, y = wcs.all_world2pix(cat.ra.values[idx], cat.dec.values[idx], 0)
            sh = json.load(open(f'{od}/forced_shift.json'))
            x, y = x + sh[0], y + sh[1]
            dd, ii = cKDTree(np.c_[x, y]).query(np.c_[t.x.values, t.y.values])
            log(lab, 'forced: kept', len(t), 'of', len(idx), '; match dist p50/p99/max',
                np.percentile(dd, [50, 99, 100]).round(4))
            t = t[dd < 0.05].copy()
            t['roman_source_id'] = cat.roman_source_id.values[idx[ii[dd < 0.05]]]
            info['forced_kept'] = int(len(t))
        out[kind] = t
        log(lab, kind, len(t), 'rows')
    json.dump(info, open(f'{od}/info.json', 'w'), indent=1, default=str)
    res[ep] = out
    del img, err, dq, bad, a

# ---------- EP1 vs EP2 per variant ----------
RA0, DE0 = 250.4235, 36.4613
from scipy.spatial import cKDTree
rows = []
def compare(name, p):
    p = p[np.isfinite(p.m1) & np.isfinite(p.m2)].copy()
    p['dm'] = p.m2 - p.m1
    p['r'] = 60 * np.hypot((p.ra - RA0) * np.cos(np.radians(DE0)), p.dec - DE0)
    for r0, r1 in ((0, 1), (1, 2), (2, 4), (4, 10)):
        for m0 in np.arange(16, 24, 1.0):
            v = p[(p.r >= r0) & (p.r < r1) & (p.m2 >= m0) & (p.m2 < m0 + 1)].dm
            rows.append(dict(variant=name, r_lo=r0, r_hi=r1, mag_lo=m0, n=len(v),
                             dm_med=v.median() if len(v) else np.nan,
                             dm_rstd=1.4826 * (v - v.median()).abs().median() if len(v) > 5 else np.nan))
    p.to_csv(f'{OUT}/pairs_{name}.csv.gz', index=False)

def sky_match(a, b, r=0.1):
    ca = np.cos(np.radians(DE0))
    tb = cKDTree(np.c_[b.ra.values * ca, b.dec.values] * 3600)
    dd, ii = tb.query(np.c_[a.ra.values * ca, a.dec.values] * 3600, distance_upper_bound=r)
    ok = np.isfinite(dd)
    return pd.DataFrame({'ra': a.ra.values[ok], 'dec': a.dec.values[ok],
                         'm1': a.mag.values[ok], 'm2': b.mag.values[ii[ok]]})

for name in ('old', 'free'):
    compare(name, sky_match(res[1][name], res[2][name]))
if 'roman_source_id' in res[1]['forced'] and 'roman_source_id' in res[2]['forced']:
    f1 = res[1]['forced'][['roman_source_id', 'ra', 'dec', 'mag']].rename(columns={'mag': 'm1'})
    f2 = res[2]['forced'][['roman_source_id', 'mag']].rename(columns={'mag': 'm2'})
    compare('forced', f1.merge(f2, on='roman_source_id'))
tab = pd.DataFrame(rows); tab.to_csv(f'{OUT}/ep1_ep2_variants.csv', index=False)
pd.set_option('display.width', 200)
print(tab[tab.r_lo.isin([1, 2]) & tab.n.gt(20)].pivot_table(index=['r_lo', 'mag_lo'], columns='variant',
                                                             values=['dm_med', 'dm_rstd']).round(3).to_string())

import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig, ax = plt.subplots(2, 4, figsize=(18, 8), sharex=True)
for j, (r0, r1) in enumerate(((0, 1), (1, 2), (2, 4), (4, 10))):
    for name, c in (('old', 'k'), ('free', 'C0'), ('forced', 'C3')):
        t = tab[(tab.variant == name) & (tab.r_lo == r0) & (tab.n > 20)]
        ax[0, j].plot(t.mag_lo + .5, t.dm_med, 'o-', c=c, label=name)
        ax[1, j].plot(t.mag_lo + .5, t.dm_rstd, 'o-', c=c, label=name)
    ax[0, j].set(title=f'{F.upper()} EP2-EP1, r {r0}-{r1}\'', ylim=(-0.2, 0.3)); ax[0, j].axhline(0, c='grey', lw=.5)
    ax[1, j].set(yscale='log', ylim=(5e-3, 1), xlabel='EP2 mag', ylabel='robust std'); ax[0, j].legend()
fig.tight_layout(); fig.savefig(f'{OUT}/ep1_ep2_variants.png', dpi=110)
log('done')
