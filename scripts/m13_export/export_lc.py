"""Export M13 (PID 1055) F146 DIA light curves to one self-describing FITS file per version.

    python -I scripts/m13_export/export_lc.py VERSION        VERSION in ep1_v2A, ep1_v2B, ep2_v3B
    python -I scripts/m13_export/export_lc.py xmatch         EP1 <-> EP2 sky match of the exported stars

Stars = the "clean" set the transit search used (transit_search_clean.csv): not saturated / near-saturated,
200 < flux_nat < 5000 DN/s, > 80 % of exposures measured, no isolation cut. The selection is recomputed from the
light curves and checked against that file.

HDUs: 0 PRIMARY (provenance), 1 STARS (one row per star), 2 TIMES (one row per exposure),
      3 FLUX, 4 FLUX_ERR, 5 X, 6 Y: float32 images of shape (n_star, n_exp), row i = STARS row i, column j = TIMES row j.
"""
import os, sys, subprocess, datetime
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.table import Table

W = Path('/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work')
OUT = W / 'export_lc'
FMIN, FMAX = 200.0, 5000.0          # 200 = transit-search floor; override with --fmin N
SEARCH_FMIN = 200.0
ALL = False                         # --all: every master star, no flux / saturation / coverage cut


def tag():
    if ALL:
        return '_all'
    return '' if FMIN == SEARCH_FMIN else f'_fmin{FMIN:g}'

V = {
    'ep1_v2A': dict(lc=W / 'sca02_v2/dia/dia_A_var/lc', master=W / 'sca02_v2/dia/master_sca02_v2.csv',
                    epoch='EP1', sca=2, method='A',
                    desc='leave-one-out reference DIA (difference image per exposure, PSF-fit dF at master positions)',
                    pixels='data + dumo (dumo also added on SATURATED pixels: pre-2026-11-23 convention)',
                    caveat='EP1 v2 run of 2026-11-15; bright-star floor 0.4 %; A high-passes events longer than ~2 h'),
    'ep1_v2B': dict(lc=W / 'sca02_v2/dia/dia_B_var/lc', master=W / 'sca02_v2/dia/master_sca02_v2.csv',
                    epoch='EP1', sca=2, method='B',
                    desc='scene model DIA (static joint-fit scene, all neighbours subtracted, no reference noise)',
                    pixels='data + dumo (dumo also added on SATURATED pixels: pre-2026-11-23 convention)',
                    caveat='EP1 v2 run of 2026-11-15, NOT rerun with the v3 fixes (dumo=0 on DQ 2, EP-own ePSF); '
                           'bright stars (>1500 DN/s) noisier than A'),
    'ep2_v3B': dict(lc=W / 'sca14_ep2/dia/dia_B_var/lc', master=W / 'sca14_ep2/dia/master_sca14_ep2.csv',
                    epoch='EP2', sca=14, method='B',
                    desc='scene model DIA (static joint-fit scene, all neighbours subtracted, no reference noise)',
                    pixels='data + dumo, dumo = 0 on SATURATED (DQ 2) pixels',
                    caveat='EP2 v3 run of 2026-11-23; bright stars (3000-5000 DN/s) 1.7x EP1 scatter, cause open'),
}
MCOLS = ['id', 'ra', 'dec', 'x_nat', 'y_nat', 'flux_nat', 'iso', 'spike_flag', 'dia_target', 'saturated', 'near_saturated']
BANDS = ['F062', 'F087', 'F106', 'F129', 'F146', 'F158', 'F184', 'F213']


def tf(s):
    return np.array([str(v) == 'True' for v in s])


def git_hash():
    try:
        return subprocess.check_output(['git', '-C', '/home/mrizzo/roman-mast-tools', 'rev-parse', '--short', 'HEAD'],
                                       text=True).strip()
    except Exception:
        return 'unknown'


def export(key):
    v = V[key]
    hdr_cols = pd.read_csv(v['master'], nrows=0).columns
    use = MCOLS + [c for b in BANDS for c in (f'mag_{b}', f'flux_err_{b}', f'flux_{b}') if c in hdr_cols]
    m = pd.read_csv(v['master'], usecols=use)
    print(key, 'master', len(m), flush=True)
    d = np.load(v['lc'] / 'lightcurves.npz')
    F, E, mjd, exps = d['F'], d['E'], d['mjd'], d['exps'].astype(str)
    assert F.shape[0] == len(m), (F.shape, len(m))
    nexp = len(mjd)
    # recompute the search selection (search_v2.py selection() with M13_ISO=0)
    med = np.nanmedian(F, 1)
    with np.errstate(invalid='ignore', divide='ignore'):
        R = F / med[:, None]
    nobs = np.isfinite(R).sum(1)
    fn = m.flux_nat.values
    clean = ~tf(m.saturated) & ~tf(m.near_saturated)
    sel = np.flatnonzero(clean & (fn > FMIN) & (fn < FMAX) & (nobs > 0.8 * nexp))
    if ALL:
        sel = np.arange(len(m))
    srch = pd.read_csv(v['lc'] / 'transit_search_clean.csv').set_index('id')
    same = set(sel) == set(srch.index)
    print(f'{key}: selection {len(sel)}, search file {len(srch)}, identical {same}', flush=True)
    if not same and FMIN == SEARCH_FMIN and not ALL:
        sel = np.sort(srch.index.values)          # the search file is the reference
    elif FMIN < SEARCH_FMIN:
        n_in = np.isin(sel, srch.index.values).sum()
        print(f'{key}: fmin {FMIN:g}: {len(sel)} stars, {n_in} of them in the search file', flush=True)
    cand = pd.read_csv(v['lc'] / 'candidates_clean.csv')
    rank = {int(i): k + 1 for k, i in enumerate(cand.id)}

    Fs, Es = F[sel].astype(np.float32), E[sel].astype(np.float32)
    del F, E
    p = np.load(v['lc'] / 'positions.npz')
    Xs, Ys = p['X'][sel].astype(np.float32), p['Y'][sel].astype(np.float32)
    Rs = R[sel]; del R
    rms = 1.4826 * np.nanmedian(np.abs(Rs - np.nanmedian(Rs, 1)[:, None]), 1)

    ms = m.iloc[sel].reset_index(drop=True)
    st = Table()
    st['star_id'] = ms.id.values.astype(np.int64)
    st['ra'], st['dec'] = ms.ra.values, ms.dec.values
    st['x_ref'], st['y_ref'] = ms.x_nat.values, ms.y_nat.values
    st['flux_ref'] = ms.flux_nat.values.astype(np.float32)
    st['flux_median'] = med[sel].astype(np.float32)
    st['rms_robust'] = rms.astype(np.float32)
    st['n_obs'] = nobs[sel].astype(np.int16)
    for b in BANDS:
        if f'mag_{b}' in ms:
            st[f'mag_{b}'] = ms[f'mag_{b}'].values.astype(np.float32)
    st['iso'] = tf(ms.iso)
    st['spike_flag'] = tf(ms.spike_flag)
    st['dia_target'] = tf(ms.dia_target)
    s = srch.reindex(st['star_id'])
    for c in ('snr', 'depth', 't0_h', 'dur_min'):
        st[f'search_{c}'] = s[c].values.astype(np.float32)
    st['saturated'] = tf(ms.saturated)
    st['near_saturated'] = tf(ms.near_saturated)
    st['in_search'] = np.isin(st['star_id'], srch.index.values)   # False below 200 DN/s: not searched
    st['cand_rank'] = np.array([rank.get(int(i), 0) for i in st['star_id']], np.int16)
    units = dict(ra='deg', dec='deg', x_ref='pix', y_ref='pix', flux_ref='DN/s', flux_median='DN/s', t0_h='h')
    for c, u in units.items():
        if c in st.colnames:
            st[c].unit = u
    st['search_t0_h'].unit = 'h'; st['search_dur_min'].unit = 'min'

    tt = Table()
    tt['mjd'] = mjd
    tt['t_hours'] = (mjd - mjd[0]) * 24
    tt['exposure'] = exps
    tt['observation'] = np.array([int(e[13:16]) for e in exps], np.int16)
    tt['visit'] = np.array([int(e[16:19]) for e in exps], np.int16)
    tt['zp'] = d['zp']
    tt['sky_offset'] = d['sky_offset']

    ph = fits.Header()
    for k, val in [('TARGET', 'M13 (NGC 6205)'), ('PROGRAM', '01055'), ('EPOCH', v['epoch']),
                   ('DETECTOR', f'WFI{v["sca"]:02d}'), ('FILTER', 'F146'), ('METHOD', v['method']),
                   ('VERSION', key), ('NSTAR', len(sel)), ('NEXP', nexp),
                   ('BUNIT', 'DN/s'), ('DATE', datetime.date.today().isoformat()), ('GITHASH', git_hash())]:
        ph[k] = val
    seltxt = ('none: every master star (filter with saturated, near_saturated, n_obs, flux_ref); '
              'transit search covered only in_search = T' if ALL else
              f'not (near-)saturated, {FMIN:g}<flux_ref<{FMAX:g} DN/s, >80% coverage, no iso cut'
              ' (transit search: 200 DN/s floor; search_* = NaN, in_search = F below it)')
    for lab, txt in [('METHOD', v['desc']), ('PIXELS', v['pixels']), ('CAVEAT', v['caveat']),
                     ('SELECT', seltxt),
                     ('FLUX', 'F = flux_ref + dF/z - median_j(dF/z), per-exposure per-512px-tile zp/offset removed; '
                              'NaN = bad core pixel or off detector'),
                     ('NORM', 'relative light curve = FLUX[i] / STARS.flux_median[i]; no dither correction applied'),
                     ('SOURCE', str(v['lc']))]:
        ph.add_comment(f'{lab}: {txt}')
    hl = [fits.PrimaryHDU(header=ph), fits.BinTableHDU(st, name='STARS'), fits.BinTableHDU(tt, name='TIMES')]
    for name, a, u in [('FLUX', Fs, 'DN/s'), ('FLUX_ERR', Es, 'DN/s'), ('X', Xs, 'pix'), ('Y', Ys, 'pix')]:
        h = fits.ImageHDU(a, name=name); h.header['BUNIT'] = u
        h.header['COMMENT'] = 'axis 2 (rows) = STARS row, axis 1 (cols) = TIMES row'
        hl.append(h)
    OUT.mkdir(parents=True, exist_ok=True)
    f = OUT / f'm13_{key}_f146_lightcurves{tag()}.fits'
    fits.HDUList(hl).writeto(f, overwrite=True)
    print('wrote', f, f'{f.stat().st_size / 1e9:.2f} GB', flush=True)


def xyz(ra, dec):
    r, d = np.deg2rad(ra), np.deg2rad(dec)
    return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]


def xmatch(tol_arcsec=0.05):
    from scipy.spatial import cKDTree
    t1 = Table.read(OUT / f'm13_ep1_v2A_f146_lightcurves{tag()}.fits', hdu='STARS')
    t1b = Table.read(OUT / f'm13_ep1_v2B_f146_lightcurves{tag()}.fits', hdu='STARS')
    t2 = Table.read(OUT / f'm13_ep2_v3B_f146_lightcurves{tag()}.fits', hdu='STARS')
    ep1 = np.union1d(t1['star_id'], t1b['star_id'])        # A and B share the EP1 master: same star_id
    m1 = pd.read_csv(V['ep1_v2A']['master'], usecols=['id', 'ra', 'dec']).set_index('id').loc[ep1]
    tree = cKDTree(xyz(t2['ra'], t2['dec']))
    dist, j = tree.query(xyz(m1.ra.values, m1.dec.values))
    sep = np.rad2deg(2 * np.arcsin(dist / 2)) * 3600
    ok = sep < tol_arcsec
    x = Table()
    x['ep1_star_id'] = ep1[ok].astype(np.int64)
    x['ep2_star_id'] = np.asarray(t2['star_id'])[j[ok]]
    x['sep_arcsec'] = sep[ok].astype(np.float32)
    x['in_ep1_v2A'] = np.isin(x['ep1_star_id'], t1['star_id'])
    x['in_ep1_v2B'] = np.isin(x['ep1_star_id'], t1b['star_id'])
    x.meta['COMMENT'] = [f'EP1 (WFI02) <-> EP2 (WFI14) exported stars, nearest neighbour < {tol_arcsec}" on the sky']
    f = OUT / f'm13_xmatch_ep1_ep2{tag()}.fits'
    x.write(f, overwrite=True)
    print(f'xmatch: EP1 {len(ep1)}, EP2 {len(t2)}, matched {ok.sum()} -> {f}', flush=True)


if __name__ == '__main__':
    a = sys.argv[1]
    ALL = '--all' in sys.argv
    if '--fmin' in sys.argv:
        FMIN = float(sys.argv[sys.argv.index('--fmin') + 1])
    xmatch() if a == 'xmatch' else export(a)
