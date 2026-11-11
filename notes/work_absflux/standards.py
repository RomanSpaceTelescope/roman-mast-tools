"""CALSPEC standards in roman-phot outputs: measured vs synthetic AB mags.

python -I notes/work_absflux/standards.py ROOT CALSPEC_DIR OUT_DIR [--after 2026-10-01]

Finds every exposure (any program) whose source footprint (metadata src_* box)
contains a standard at the exposure epoch, matches it (0.3") in the point-source
and bright-star tables, and writes:
  standards_detections.csv  one row per detection (+ synthetic mag for its SCA)
  standards_summary.csv     per standard x filter (x SCA): median residual etc.
"""
import argparse, csv, glob, os, sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from astropy.io import fits

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import roman_ice  # noqa: E402

# CALSPEC page (2026-11-03): RA, Dec J2000 (epoch 2000), pm (mas/yr), model, STIS file
STANDARDS = {
    'WD1657+343':  ('16:58:51.112', '+34:18:53.32', 8.88, -31.25, 'wd1657_343_mod_010', 'wd1657_343_stiswfcnic_007', 'DA WD'),
    'WD1057+719':  ('11:00:34.243', '+71:38:02.92', -43.58, -21.78, 'wd1057_719_mod_010', 'wd1057_719_stiswfcnic_001', 'DA WD'),
    'WDFS0458-56': ('04:58:22.855', '-56:37:34.50', 143.60, 66.49, 'wdfs0458_56_mod_002', 'wdfs0458_56_stis_002', 'DA WD'),
    'WDFS1557+55': ('15:57:45.402', '+55:46:09.70', -11.68, -21.48, 'wdfs1557_55_mod_002', 'wdfs1557_55_stiswfc_001', 'DA WD'),
    'SNAP-2':      ('16:19:46.103', '+55:34:17.86', -2.93, -10.89, 'snap2_mod_008', 'snap2_stiswfcnic_007', 'G0-5'),
    'C26202':      ('03:32:32.873', '-27:51:48.34', 7.32, -1.33, 'c26202_mod_009', 'c26202_stiswfcnic_008', 'F8IV'),
    'SF1615+001A': ('16:18:14.240', '+00:00:08.61', 2.55, -10.93, 'sf1615_001a_mod_006', 'sf1615_001a_stisnic_011', 'G'),
    'NGC2506-G31': ('08:00:14.215', '-10:47:29.53', -2.52, 4.06, 'ngc2506g31_mod_006', 'ngc2506g31_stis_006', 'G1V'),
}
FILTERS = ['F062', 'F087', 'F106', 'F129', 'F146', 'F158', 'F184', 'F213']
COLS = ['x', 'y', 'ra', 'dec', 'sca', 'mag_ab', 'mag_err', 'mag_aper', 'mag_aper_err', 'snr_psf',
        'psf_chi2r', 'psf_masked_frac', 'psf_fit_flag', 'psf_flag', 'ext_flag', 'bs_flag',
        'flux_method', 'class', 'mag_psf', 'mag_psf_err', 'mag_psf_dumo', 'mag_psf_dumo_err',
        'mag_aper_dumo', 'dumo_n_jump', 'dumo_n_replaced']
MATCH = 0.3 / 3600


def sexa(ra, dec):
    h, m, s = (float(v) for v in ra.split(':'))
    sg = -1 if dec.startswith('-') else 1
    d, dm, ds = (abs(float(v)) for v in dec.split(':'))
    return 15 * (h + m / 60 + s / 3600), sg * (d + dm / 60 + ds / 3600)


def position(name, year):
    ra, dec = sexa(*STANDARDS[name][:2])
    pmra, pmdec = STANDARDS[name][2:4]
    dt = year - 2000.0
    return ra + pmra * dt / 3.6e6 / np.cos(np.radians(dec)), dec + pmdec * dt / 3.6e6


def calspec_fnu(cdir, name):
    """(lambda um, F_nu erg/s/cm2/Hz): STIS where it exists, model outside."""
    out = {}
    for kind, stem in (('model', STANDARDS[name][4]), ('stis', STANDARDS[name][5])):
        d = fits.getdata(os.path.join(cdir, stem + '.fits'))
        lam = np.asarray(d['WAVELENGTH'], float)       # Angstrom
        flam = np.asarray(d['FLUX'], float)
        out[kind] = (lam / 1e4, flam * lam ** 2 / 2.99792458e18)
    return out


def ab_mag(lam, fnu, filt, sca):
    grid, w = roman_ice.band_weights(filt, sca)
    if grid[0] < lam[0] or grid[-1] > lam[-1]:
        return np.nan
    return -2.5 * np.log10(np.sum(w * np.interp(grid, lam, fnu))) - 48.6


def year_of(iso):
    from astropy.time import Time
    return Time(iso).decimalyear


def scan_exposure(d):
    meta = glob.glob(os.path.join(d, '*_metadata.csv'))
    if not meta:
        return []
    with open(meta[0]) as fh:
        r = next(csv.DictReader(fh), None)
    if not r or not r.get('src_ra_min_deg'):
        return []
    try:
        box = [float(r[k]) for k in ('src_ra_min_deg', 'src_ra_max_deg', 'src_dec_min_deg', 'src_dec_max_deg')]
    except ValueError:
        return []
    yr = year_of(r['exp_start'])
    hits = []
    for name in STANDARDS:
        ra, dec = position(name, yr)
        m = 0.05 / max(np.cos(np.radians(dec)), 0.05)
        if box[2] - 0.05 <= dec <= box[3] + 0.05 and box[0] - m <= ra <= box[1] + m:
            hits.append((name, ra, dec))
    if not hits:
        return []
    label = os.path.basename(d)
    zps = {}
    sm = os.path.join(d, f'{label}_summary.csv')
    if os.path.exists(sm):
        with open(sm) as fh:
            for s in csv.DictReader(fh):
                zps[str(s.get('sca') or s.get('detector'))] = s.get('zp_ab')
    rows = []
    for table in ('point_sources', 'bright_stars'):
        p = os.path.join(d, f'{label}_{table}.csv')
        if not os.path.exists(p):
            continue
        with open(p) as fh:
            for s in csv.DictReader(fh):
                try:
                    sra, sdec = float(s['ra']), float(s['dec'])
                except (KeyError, ValueError):
                    continue
                for name, ra, dec in hits:
                    if abs(sdec - dec) < MATCH and abs(sra - ra) * np.cos(np.radians(dec)) < MATCH:
                        row = {k: s.get(k, '') for k in COLS}
                        row.update(standard=name, table=table, exp_label=label,
                                   program=label[:5],
                                   exp_start=r['exp_start'], filter=label.split('_')[-1].upper(),
                                   sep_arcsec=3600 * np.hypot(sdec - dec, (sra - ra) * np.cos(np.radians(dec))),
                                   zp_ab=zps.get(s.get('sca'), ''))
                        rows.append(row)
    # covered but not detected: keep a marker so we see it
    if not rows:
        for name, _, _ in hits:
            rows.append(dict(standard=name, table='none', exp_label=label, exp_start=r['exp_start'],
                             filter=label.split('_')[-1].upper(), program=label[:5]))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('root'); ap.add_argument('calspec'); ap.add_argument('out')
    ap.add_argument('--after', default='2026-10-01')
    ap.add_argument('--threads', type=int, default=32)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    dirs = sorted(glob.glob(os.path.join(a.root, '0*', 'exposures', '0*_*_f*')))
    print(f'{len(dirs)} exposure folders', flush=True)
    # cheap date cut from the folder's metadata happens inside; filter by label date is not possible
    rows = []
    with ThreadPoolExecutor(a.threads) as ex:
        for k, rs in enumerate(ex.map(scan_exposure, dirs)):
            rows += [r for r in rs if (r.get('exp_start') or '') >= a.after]
            if (k + 1) % 1000 == 0:
                print(f'  {k + 1}/{len(dirs)}  {len(rows)} rows', flush=True)
    # synthetic mags
    syn = {}
    for name in STANDARDS:
        sp = calspec_fnu(a.calspec, name)
        for f in FILTERS:
            for sca in range(1, 19):
                syn[name, f, sca] = {k: ab_mag(*sp[k], f, sca) for k in sp}
    with open(os.path.join(a.out, 'standards_synthetic.csv'), 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['standard', 'type', 'filter', 'sca', 'syn_model', 'syn_stis'])
        for (name, f, sca), v in syn.items():
            w.writerow([name, STANDARDS[name][6], f, sca, f'{v["model"]:.4f}', f'{v["stis"]:.4f}'])
    for r in rows:
        try:
            sca = int(float(r.get('sca') or 0))
        except ValueError:
            sca = 0
        if sca:
            v = syn[r['standard'], r['filter'], sca]
            r['syn_model'], r['syn_stis'] = v['model'], v['stis']
            try:
                r['dmag_model'] = float(r['mag_ab']) - v['model']
                r['dmag_stis'] = float(r['mag_ab']) - v['stis']
            except (TypeError, ValueError):
                pass
            try:
                r['dmag_model_dumo'] = float(r['mag_psf_dumo']) - v['model']
            except (TypeError, ValueError):
                pass
    keys = ['standard', 'program', 'exp_label', 'exp_start', 'filter', 'table', 'sep_arcsec', 'zp_ab'] + COLS + \
        ['syn_model', 'syn_stis', 'dmag_model', 'dmag_stis', 'dmag_model_dumo']
    with open(os.path.join(a.out, 'standards_detections.csv'), 'w', newline='') as fh:
        w = csv.DictWriter(fh, keys, extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)
    # summary per standard x filter
    groups = {}
    for r in rows:
        if 'dmag_model' in r:
            groups.setdefault((r['standard'], r['filter']), []).append(r)
    with open(os.path.join(a.out, 'standards_summary.csv'), 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['standard', 'filter', 'n_det', 'n_exp', 'n_sca', 'mag_median', 'syn_model', 'syn_stis',
                    'dmag_model_median', 'dmag_stis_median', 'dmag_rstd', 'err_median', 'snr_median',
                    'masked_frac_max', 'first', 'last'])
        for (name, f), rs in sorted(groups.items()):
            dm = np.array([r['dmag_model'] for r in rs]); ds = np.array([r.get('dmag_stis', np.nan) for r in rs], float)
            mag = np.array([float(r['mag_ab']) for r in rs])
            err = np.array([float(r['mag_err'] or 'nan') for r in rs])
            snr = np.array([float(r['snr_psf'] or 'nan') for r in rs])
            mf = np.array([float(r['psf_masked_frac'] or 'nan') for r in rs])
            med = np.nanmedian(dm)
            w.writerow([name, f, len(rs), len({r['exp_label'] for r in rs}), len({r['sca'] for r in rs}),
                        f'{np.median(mag):.4f}', f'{np.nanmedian([r["syn_model"] for r in rs]):.4f}',
                        f'{np.nanmedian([r["syn_stis"] for r in rs]):.4f}', f'{med:.4f}',
                        f'{np.nanmedian(ds):.4f}', f'{1.4826 * np.nanmedian(np.abs(dm - med)):.4f}',
                        f'{np.nanmedian(err):.4f}', f'{np.nanmedian(snr):.1f}', f'{np.nanmax(mf):.3f}',
                        min(r['exp_start'] for r in rs), max(r['exp_start'] for r in rs)])
    print(f'{len(rows)} rows; wrote {a.out}', flush=True)


if __name__ == '__main__':
    main()
