"""Forced CrowdPhot photometry of the M13 SCA 2 targets (F146 DIA candidates + SIMBAD known variables).

Per exposure of the catalog (74: F087/F146/F158/F213 on WFI02): the L2 is streamed from MAST, the image is
data + dumo (as the blind run, --crowdphot-image dumo), and CrowdPhot (CRDS ePSF + pixel area map) fits
fluxes only (max_step 0, no detection, no pruning) for every catalog source inside +-BOX px of each
target, plus the target itself when no catalog source lies within MATCH" of it. Pixels outside the boxes
get zero weight, so the run is cheap while the ePSF / area map stay on their full-SCA grids.
Calibration: mag = -2.5 log10(flux DN/s x photmjsr) + zp(pixel_area), then per exposure shifted by the median
(blind zp-corrected catalog mag - forced mag) of catalog stars with SNR > 50 in the boxes (`cal_offset`).

    python -I forced_targets.py targets OUT              # target list
    python -I forced_targets.py run OUT --task K --ntask N
    python -I forced_targets.py merge OUT                # forced_measurements.csv, forced_targets.csv
"""
import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time

import numpy as np
import pandas as pd

REPO = '/home/mrizzo/roman-mast-tools'
sys.path.insert(0, REPO)
B = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/cmd_sca02'
CAT = f'{B}/obs3_2026-11-06/01055_catalog_zpcorr.csv'
EXPS = f'{B}/obs3_2026-11-06/catalog/01055_exposures.csv'
CANDS = f'{B}/m13_sca02_candidates_radec.csv'
KNOWN = f'{B}/known_variables/simbad_variables.csv'
FILTERS = ('f087', 'f146', 'f158', 'f213')
PM = (-3.149, -2.574)          # M13 mean proper motion, mas/yr (Vasiliev & Baumgardt 2021)
EPOCH = 2026.76                # 2026-10-02
BOX, MATCH = 25, 0.15
TARGET_MATCH_PX = 1.4          # 0.15"
EXPDIR = f'{B}/single_dumo/01055/exposures'
# calib/wfi_zp_correction_2026-11-06.ecsv, SCA 2 (as apply_zp_correction.py did for the catalog)
from astropy.table import Table as _T
_zt = _T.read(f'{REPO}/calib/wfi_zp_correction_2026-11-06.ecsv', format='ascii.ecsv')
ZP_DMAG = {r['filter'].lower(): float(r['dmag']) for r in _zt[_zt['sca'] == 2]}
ONLY = ''
FORCED_FIT = dict(fit_type='simultaneous', fit_rad=5.0, kernel_rad=10, bkg_box_size=25,
                  max_step=0.0, detect_sigma=1e9, prune=False, max_iter=1, min_iter=1)


def log(*a):
    print(time.strftime('%H:%M:%S'), *a, file=sys.stderr, flush=True)


def read_cat():
    cols = ['roman_source_id', 'ra', 'dec', 'class'] + [f'{f}_{c}' for f in FILTERS for c in ('mag', 'mag_err')]
    return pd.read_csv(CAT, usecols=cols)


def make_targets(out):
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    c = pd.read_csv(CANDS)
    t1 = pd.DataFrame(dict(target=['cand_' + str(s) for s in c.star_id], kind='candidate', label=c.label,
                           ra=c.ra, dec=c.dec))
    k = pd.read_csv(KNOWN)
    dt = EPOCH - 2000.0          # SIMBAD positions are ICRS at epoch J2000
    dec = k.dec + PM[1] * dt / 3.6e6
    ra = k.ra + PM[0] * dt / 3.6e6 / np.cos(np.radians(k.dec))
    t2 = pd.DataFrame(dict(target=['known_%02d' % i for i in range(len(k))], kind='known', label=k.otype,
                           name=k.name, ra=ra, dec=dec))
    t = pd.concat([t1, t2], ignore_index=True)
    d = read_cat()
    sc = SkyCoord(d.ra.values * u.deg, d.dec.values * u.deg)
    idx, sep, _ = SkyCoord(t.ra.values * u.deg, t.dec.values * u.deg).match_to_catalog_sky(sc)
    t['cat_sep_arcsec'] = sep.arcsec
    t['cat_id'] = np.where(t.cat_sep_arcsec < MATCH, d.roman_source_id.values[idx], '')
    for f in FILTERS:
        t[f'cat_{f}_mag'] = np.where(t.cat_sep_arcsec < MATCH, d[f'{f}_mag'].values[idx], np.nan)
    os.makedirs(out, exist_ok=True)
    t.to_csv(f'{out}/targets.csv', index=False)
    log(f'{len(t)} targets, {int((t.cat_sep_arcsec < MATCH).sum())} with a catalog source within {MATCH}"')
    log('known sep (after proper motion): median %.3f"' % np.median(t.cat_sep_arcsec[t.kind == 'known']))


def prepare(exp, t, d, gal):
    """Stream one exposure; return (jobdir, meta, src DataFrame) or None."""
    import roman_crowdphot as rcp
    import roman_catalog_force as rcf
    import roman_dumo
    import roman_phot
    from astropy.wcs import WCS
    visit, num, f = exp.split('_')
    fn = f'r{visit}_{num}_wfi02_{f}_cal.asdf'
    arr = rcf.stream_sca(fn, 2, dumo=True)
    if arr is None:
        raise RuntimeError(f'could not stream {fn}')
    data, err, dq = arr['data'], arr['err'], arr['dq']
    ny, nx = data.shape
    w = WCS(arr['wcs_hdr'])
    tx, ty = w.all_world2pix(t.ra.values, t.dec.values, 0)
    on = (tx > -BOX) & (tx < nx + BOX) & (ty > -BOX) & (ty < ny + BOX)
    if not on.any():
        return None
    weight = np.zeros((ny, nx), bool)
    for i in np.nonzero(on)[0]:
        x0, x1 = int(max(round(tx[i]) - BOX, 0)), int(min(round(tx[i]) + BOX + 1, nx))
        y0, y1 = int(max(round(ty[i]) - BOX, 0)), int(min(round(ty[i]) + BOX + 1, ny))
        if x1 <= x0 or y1 <= y0:
            continue
        weight[y0:y1, x0:x1] = True
    zp = -2.5 * np.log10(arr['pixel_area'] * 1e6 / 3631.0)
    conv = arr['photmjsr'] if 'photmjsr' in arr else arr.get('photcal')
    # fixed scene = this exposure's own blind CrowdPhot sources (the merged catalog has 9-14 entries
    # within 3 px of a bright star: wing detections from other exposures, which share its flux when fixed)
    bl = pd.read_csv(f'{EXPDIR}/{exp}/{exp}_point_sources.csv', usecols=['x_psf', 'y_psf', 'flux_psf', 'mag_ab'])
    bx, by = bl.x_psf.values, bl.y_psf.values
    ok = np.isfinite(bx) & np.isfinite(by) & (bx >= 0) & (bx < nx - 0.5) & (by >= 0) & (by < ny - 0.5)
    inbox = np.zeros(len(bl), bool)
    inbox[ok] = weight[np.round(by[ok]).astype(int), np.round(bx[ok]).astype(int)]
    fl0 = np.where(np.isfinite(bl.flux_psf.values) & (bl.flux_psf.values > 0), bl.flux_psf.values / conv, 1.0)
    s = pd.DataFrame(dict(blind_mag=bl.mag_ab.values[inbox], x=bx[inbox], y=by[inbox], flux0=fl0[inbox],
                          target='', target_added=False))
    from scipy.spatial import cKDTree
    tree = cKDTree(np.column_stack([s.x, s.y]))
    for i in np.nonzero(on)[0]:
        if not (0 <= tx[i] < nx and 0 <= ty[i] < ny):
            continue
        dd, jj = tree.query([tx[i], ty[i]])
        if dd < TARGET_MATCH_PX:
            s.iat[jj, s.columns.get_loc('target')] = t.target.iat[i]
        else:
            s.loc[len(s)] = dict(blind_mag=np.nan, x=tx[i], y=ty[i], flux0=10 ** (-0.4 * (23 - zp)) / conv,
                                 target=t.target.iat[i], target_added=True)
    d0 = roman_phot.DEFAULT_PHOT_PARAMS
    delta, _, _ = roman_dumo.uniform_delta(data, arr['dumo'], dq, err, jumps=d0['dumo_jumps'],
                                           nsigma=float(d0['dumo_cr_nsigma']), frac=float(d0['dumo_cr_frac']))
    image = data + delta
    refs = rcp.crds_references(arr['detector'], arr['filter_name'], arr['start_time'])
    jd = tempfile.mkdtemp(prefix=f'forced_{exp}_', dir=os.environ.get('TMPDIR', '/tmp'))
    np.ascontiguousarray(image, np.float32).tofile(f'{jd}/data.f32')
    np.ascontiguousarray(err, np.float32).tofile(f'{jd}/err.f32')
    bad = ((dq.astype(np.int64) & rcp.BAD_DQ_BITS) != 0) | ~weight
    bad.astype(np.uint8).tofile(f'{jd}/bad.u8')
    with open(f'{jd}/sources.csv', 'w') as fh:
        fh.write('y,x,flux\n')
        for x, y, fl in zip(s.x, s.y, s.flux0):
            fh.write(f'{y + 1:.6f},{x + 1:.6f},{fl:.6g}\n')
    job = dict(ny=ny, nx=nx, epsf=refs['epsf'], area=refs.get('area', ''), sources_file='sources.csv',
               write_residual=False, **FORCED_FIT)
    with open(f'{jd}/job.toml', 'w') as fh:
        for k, v in job.items():
            fh.write(f'{k} = {json.dumps(v)}\n')
    meta = dict(exp_label=exp, filter=f, start=arr['start_time'], zp=zp, conv=conv,
                n_src=len(s), n_targets=int((s.target != '').sum()), n_weight_px=int(weight.sum()),
                epsf=os.path.basename(refs['epsf']))
    return jd, meta, s


def collect(jd, meta, s, d):
    from scipy.spatial import cKDTree
    cat = pd.read_csv(f'{jd}/catalog.csv')
    cat['x'] -= 1.0
    cat['y'] -= 1.0
    dist, j = cKDTree(np.column_stack([cat.x, cat.y])).query(np.column_stack([s.x, s.y]))
    s = s.copy()
    s['fit_shift_px'] = dist
    s['flux'] = cat.flux.values[j]
    s['flux_err'] = cat.flux_err.values[j]
    with np.errstate(divide='ignore', invalid='ignore'):
        s['mag_raw'] = np.where(s.flux > 0, -2.5 * np.log10(s.flux * meta['conv']) + meta['zp'], np.nan)
        s['mag_err'] = 1.0857362 * s.flux_err / s.flux
    s.loc[s.fit_shift_px > 0.01, ['flux', 'flux_err', 'mag_raw', 'mag_err']] = np.nan   # lost in matching
    f = meta['filter']
    good = (s.target == '') & (s.mag_err < 0.02) & np.isfinite(s.blind_mag)
    diff = (s.blind_mag - s.mag_raw)[good].to_numpy()
    off = float(np.median(diff)) if len(diff) >= 10 else 0.0
    meta.update(cal_offset=off, cal_n=len(diff), zp_dmag=ZP_DMAG[f],
                cal_rstd=float(1.4826 * np.median(np.abs(diff - off))) if len(diff) >= 10 else np.nan)
    off += ZP_DMAG[f]
    s['mag'] = s.mag_raw + off
    for k in ('exp_label', 'filter', 'start'):
        s[k] = meta[k]
    return s, meta


def run(out, task, ntask):
    import roman_crowdphot as rcp
    exps = [ONLY] if ONLY else sorted(pd.read_csv(EXPS).exp_label)[task::ntask]
    log('fit keywords', FORCED_FIT)
    t = pd.read_csv(f'{out}/targets.csv', keep_default_na=False, na_values=[''])
    t['cat_id'] = t.cat_id.fillna('').astype(str)
    d = read_cat()
    os.makedirs(f'{out}/parts', exist_ok=True)
    jobs = []
    for exp in exps:
        if os.path.exists(f'{out}/parts/{exp}.csv'):
            continue
        log('prepare', exp)
        r = prepare(exp, t, d, None)
        if r is None:
            log(exp, 'no target on the SCA')
            continue
        jobs.append(r)
        log(exp, r[1])
    if not jobs:
        return
    julia = rcp.find_julia()
    cmd = [julia, f'--project={rcp.project_dir()}', '--startup-file=no',
           str(rcp.project_dir() / rcp.RUNNER)] + [j[0] for j in jobs]
    log('julia on', len(jobs), 'jobs')
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=4 * 3600)
    sys.stderr.write(proc.stderr[-4000:])
    if proc.returncode != 0:
        raise RuntimeError(f'CrowdPhot exit {proc.returncode}')
    for jd, meta, s in jobs:
        s2, meta = collect(jd, meta, s, d)
        meta.update(rcp._read_run_toml(f'{jd}/run.toml'))
        s2.to_csv(f'{out}/parts/{meta["exp_label"]}.csv.tmp', index=False)
        os.replace(f'{out}/parts/{meta["exp_label"]}.csv.tmp', f'{out}/parts/{meta["exp_label"]}.csv')
        with open(f'{out}/parts/{meta["exp_label"]}.json', 'w') as fh:
            json.dump(meta, fh, indent=1, default=str)
        log(meta['exp_label'], 'cal offset %.4f (n %d, rstd %.4f), failed %s' %
            (meta['cal_offset'], meta['cal_n'], meta['cal_rstd'], meta.get('n_failed')))
        shutil.rmtree(jd, ignore_errors=True)


def merge(out):
    import glob
    t = pd.read_csv(f'{out}/targets.csv')
    parts = sorted(glob.glob(f'{out}/parts/*.csv'))
    m = pd.concat([pd.read_csv(p) for p in parts], ignore_index=True)
    m = m[m.target.notna() & (m.target != '')]
    m.to_csv(f'{out}/forced_measurements.csv', index=False)
    metas = pd.DataFrame([json.load(open(p[:-4] + '.json')) for p in parts])
    metas.to_csv(f'{out}/forced_exposures.csv', index=False)
    rows = []
    for tg, g in m.groupby('target'):
        r = dict(target=tg)
        for f in FILTERS:
            h = g[(g['filter'] == f) & np.isfinite(g.flux) & (g.flux_err > 0)]
            r[f'{f}_forced_nexp'] = len(h)
            if len(h):
                w = 1 / h.flux_err ** 2
                fl = np.sum(w * h.flux) / np.sum(w)
                # flux -> mag with each exposure's calibration: use mean of per-exposure (mag + 2.5 log flux)
                k = np.nanmedian(h.mag + 2.5 * np.log10(h.flux.where(h.flux > 0)))
                r[f'{f}_forced_mag'] = -2.5 * np.log10(fl) + k if fl > 0 else np.nan
                r[f'{f}_forced_mag_err'] = 1.0857362 / np.sqrt(np.sum(w)) / fl if fl > 0 else np.nan
                r[f'{f}_forced_rms'] = float(np.nanstd(h.mag))
                r[f'{f}_forced_ptp'] = float(np.nanpercentile(h.mag, 95) - np.nanpercentile(h.mag, 5))
        rows.append(r)
    res = t.merge(pd.DataFrame(rows), on='target', how='left')
    res.to_csv(f'{out}/forced_targets.csv', index=False)
    log(f'{len(parts)} exposures, {len(m)} target measurements -> {out}/forced_targets.csv')
    with pd.option_context('display.width', 250, 'display.max_rows', 200):
        print(res[['target', 'label', 'cat_sep_arcsec'] + [f'{f}_{c}' for f in FILTERS
                                                        for c in ('forced_nexp', 'forced_mag')]].round(2))
        print(metas[['exp_label', 'n_src', 'n_targets', 'cal_offset', 'cal_n', 'cal_rstd', 'n_failed']].round(4))


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('mode', choices=('targets', 'run', 'merge'))
    p.add_argument('out')
    p.add_argument('--task', type=int, default=0)
    p.add_argument('--ntask', type=int, default=1)
    p.add_argument('--fit', default='', help='JSON dict overriding FORCED_FIT')
    p.add_argument('--exp', default='', help='only this exp_label (tests)')
    a = p.parse_args()
    FORCED_FIT.update(json.loads(a.fit or '{}'))
    ONLY = a.exp
    {'targets': lambda: make_targets(a.out), 'run': lambda: run(a.out, a.task, a.ntask),
     'merge': lambda: merge(a.out)}[a.mode]()
