"""Realistic stellar SEDs for the ice-correction stars: fit each star's photometry
(8 Roman bands + PS1 grizy + Gaia G/BP/RP + 2MASS JHKs where matched) with the Pickles
(1998) empirical library x CCM89 extinction (R_V 3.1), free scale.

    python fit_seds.py SED_SOURCES.csv SEDS.npz OUT_DIR [--factors FACTORS.parquet]

SED_SOURCES.csv / SEDS.npz: roman-seds outputs (photometry per star, and the
wavelength grid the output SEDs are put on). --factors: roman-ice-public factors; the
Roman catalog means (averages over every epoch, so they carry the ice change) are
corrected by each star's median factor per filter first.

Per-band zeropoint offsets are self-calibrated (median residual of chi2r < 3 fits,
relative to the median over bands: a common offset is free in every star's scale) and
reported, not hidden.

Writes OUT_DIR/{prefix}_seds.npz (same layout as roman-seds: roman_source_id,
lam_um, logfnu; `optical`/`nir` = 'pickles'), sed_fit.csv (template, type, A_V,
chi2, per-band residuals), sed_fit_zp.csv, and plots.
"""
import argparse
import glob
import os
import re
from pathlib import Path

import numpy as np
import pandas as pd

LIB = Path(os.environ.get('ROMAN_SED_LIB', Path.home() / '.cache' / 'roman_sed_lib'))
ROMAN = ('f062', 'f087', 'f106', 'f129', 'f146', 'f158', 'f184', 'f213')
# band: (mag column, err column, SVO file, Vega -> AB offset)
EXTERNAL = {
    'ps1_g': ('g_mean_psf_mag', 'g_mean_psf_mag_error', 'PAN-STARRS_PS1.g', 0.0),
    'ps1_r': ('r_mean_psf_mag', 'r_mean_psf_mag_error', 'PAN-STARRS_PS1.r', 0.0),
    'ps1_i': ('i_mean_psf_mag', 'i_mean_psf_mag_error', 'PAN-STARRS_PS1.i', 0.0),
    'ps1_z': ('z_mean_psf_mag', 'z_mean_psf_mag_error', 'PAN-STARRS_PS1.z', 0.0),
    'ps1_y': ('y_mean_psf_mag', 'y_mean_psf_mag_error', 'PAN-STARRS_PS1.y', 0.0),
    # Gaia DR3 AB - Vega from the passband zeropoints (Riello+2021)
    'gaia_g': ('phot_g_mean_mag', None, 'GAIA_GAIA3.G', 25.8010 - 25.6874),
    'gaia_bp': ('phot_bp_mean_mag', None, 'GAIA_GAIA3.Gbp', 25.3540 - 25.3385),
    'gaia_rp': ('phot_rp_mean_mag', None, 'GAIA_GAIA3.Grp', 25.1040 - 24.7479),
    'tm_j': ('j_m', 'j_msigcom', '2MASS_2MASS.J', 0.91),
    'tm_h': ('h_m', 'h_msigcom', '2MASS_2MASS.H', 1.39),
    'tm_k': ('ks_m', 'ks_msigcom', '2MASS_2MASS.Ks', 1.85),
}
ANCHORS = ('ps1_r', 'ps1_i')
FLOOR = {'roman': 0.02, 'ext': 0.03}
GAIA_ERR = 0.01
AV_GRID = np.round(np.arange(0.0, 2.01, 0.05), 3)
C_AA = 2.99792458e18


def ccm89(lam_um, av, rv=3.1):
    """A_lambda for A_V (Cardelli, Clayton & Mathis 1989), 0.3-3.3 um."""
    x = 1.0 / np.asarray(lam_um, float)
    a, b = np.zeros_like(x), np.zeros_like(x)
    ir = x < 1.1
    a[ir], b[ir] = 0.574 * x[ir] ** 1.61, -0.527 * x[ir] ** 1.61
    op = (x >= 1.1) & (x < 3.3)
    y = x[op] - 1.82
    a[op] = (1 + 0.17699 * y - 0.50447 * y ** 2 - 0.02427 * y ** 3 + 0.72085 * y ** 4
             + 0.01979 * y ** 5 - 0.77530 * y ** 6 + 0.32999 * y ** 7)
    b[op] = (1.41338 * y + 2.28305 * y ** 2 + 1.07233 * y ** 3 - 5.38434 * y ** 4
             - 0.62251 * y ** 5 + 5.30260 * y ** 6 - 2.09002 * y ** 7)
    uv = x >= 3.3                       # outside the fit range: hold the 3.3 value
    a[uv], b[uv] = 1.0, 2.0
    return av * (a + b / rv)


def pickles():
    """(names, types, lam AA, F_lambda (n, L)) on the first template's grid."""
    from astropy.io import fits
    d = LIB / 'pickles'
    idx = fits.open(d / 'pickles_uk.fits')[1].data
    names, types, flux = [], [], []
    lam = None
    for fn, st in zip(idx['FILENAME'], idx['SPTYPE']):
        t = fits.open(d / f'{fn.strip()}.fits')[1].data
        if lam is None:
            lam = np.asarray(t['WAVELENGTH'], float)
        names.append(fn.strip())
        types.append(st.strip())
        flux.append(np.interp(lam, t['WAVELENGTH'], t['FLUX']))
    return np.array(names), np.array(types), lam, np.array(flux)


def passbands():
    """{band: (lam AA, throughput)}: Roman (WFI01 stpsf / embedded) + SVO curves."""
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    import roman_ice
    out = {}
    for f in ROMAN:
        lam_um, s = roman_ice.throughput(f.upper())
        out[f] = (lam_um * 1e4, s)
    for b, (_, _, fn, _) in EXTERNAL.items():
        t = np.loadtxt(LIB / 'filters' / f'{fn}.dat')
        out[b] = (t[:, 0], t[:, 1])
    return out


def synth_ab(lam, flam, band):
    """AB magnitude (photon counting) of F_lambda spectra (n, L) through a band."""
    bl, bt = band
    t = np.interp(lam, bl, bt, left=0, right=0)
    num = np.trapezoid(flam * t * lam, lam, axis=-1)
    den = np.trapezoid(t * C_AA / lam, lam)
    return -2.5 * np.log10(num / den) - 48.6


TYPE_TEFF = {'O': (45000, 33000), 'B': (30000, 10500), 'A': (9700, 7400), 'F': (7200, 6050),
             'G': (5930, 5340), 'K': (5270, 3940), 'M': (3850, 2400)}


def type_teff(st):
    """Rough Teff from a Pickles type (dwarf scale; giants are cooler by ~5-10 %)."""
    m = re.match(r'[rw]?([OBAFGKM])(\d*\.?\d*)', st)
    if not m:
        return np.nan
    hi, lo = TYPE_TEFF[m.group(1)]
    sub = float(m.group(2)) if m.group(2) else 5.0
    return hi + (lo - hi) * min(sub, 9.5) / 9.5


def zp_dmag(det, table):
    """Per star x filter median dmag (AB mag correction) over the SCAs of its detections,
    from a calib/wfi_zp_correction_*.ecsv table (filter, sca, dmag)."""
    from astropy.table import Table
    z = Table.read(table, format='ascii.ecsv').to_pandas()[['filter', 'sca', 'dmag']]
    z['filter'] = z['filter'].str.lower()
    d = det[['roman_source_id', 'filter', 'sca']].copy()
    d['filter'] = d['filter'].astype(str).str.lower()
    d['sca'] = d['sca'].astype(int)
    d = d.merge(z, on=['filter', 'sca'], how='left')
    miss = d.dmag.isna().mean()
    if miss:
        print(f'zp correction: {100 * miss:.2f} % of detections have no (filter, SCA) row', flush=True)
    return d.groupby(['roman_source_id', 'filter']).dmag.median().unstack()


def load_phot(src_csv, factors=None, zp_table=None, out=None):
    """(ids, bands, mags (n, B), errs (n, B), is_roman (B,)) of every star.
    zp_table: add each star's per-SCA flux-scale correction (needs factors for the SCAs);
    the per-star dmag table goes to out/roman_zp_dmag.csv."""
    t = pd.read_csv(src_csv)
    ids = t.roman_source_id.to_numpy()
    bands, mags, errs = [], [], []
    corr = dm = None
    if zp_table and not factors:
        raise SystemExit('--zp-correction needs --factors (the SCA of every detection)')
    if factors:
        f = pd.read_parquet(factors, columns=['roman_source_id', 'filter', 'sca', 'factor'])
        f['filter'] = f['filter'].astype(str).str.lower()
        corr = f.groupby(['roman_source_id', 'filter']).factor.median().unstack()
        corr = corr.reindex(ids)
        if zp_table:
            dm = zp_dmag(f, zp_table).reindex(ids)
            if out is not None:
                dm.rename(columns=lambda c: f'dmag_{c}').rename_axis('roman_source_id') \
                  .reset_index().to_csv(Path(out) / 'roman_zp_dmag.csv', index=False)
            print('zp correction, median dmag per filter: ' +
                  ' '.join(f'{c}:{dm[c].median():+.3f}' for c in dm), flush=True)
    for b in ROMAN:
        m = t[f'{b}_aper_dumo_mag'].to_numpy(float)
        e = t[f'{b}_aper_dumo_mag_err'].to_numpy(float)
        if corr is not None and b in corr:
            m = m + 2.5 * np.log10(corr[b].to_numpy(float))
        if dm is not None and b in dm:
            m = m + dm[b].to_numpy(float)
        bands.append(b), mags.append(m), errs.append(e)
    for b, (mc, ec, _, off) in EXTERNAL.items():
        m = t[mc].to_numpy(float) + off if mc in t else np.full(len(t), np.nan)
        e = t[ec].to_numpy(float) if ec and ec in t else np.full(len(t), GAIA_ERR)
        if b.startswith('tm_') and 'ph_qual' in t:       # 2MASS: A/B quality only
            q = t.ph_qual.fillna('').astype(str).to_numpy()
            k = {'tm_j': 0, 'tm_h': 1, 'tm_k': 2}[b]
            bad = np.array([len(s) < 3 or s[k] not in 'AB' for s in q])
            m = np.where(bad, np.nan, m)
        bands.append(b), mags.append(m), errs.append(e)
    M, E = np.array(mags).T, np.array(errs).T
    is_roman = np.array([b in ROMAN for b in bands])
    return ids, bands, M, E, is_roman


def fit(M, E, is_roman, S, zp, chunk=500):
    """Best (template, A_V) per star. S: synthetic mags (T, A, B); zp: (B,) offsets
    subtracted from the data. Returns idx_t, idx_a, offset, chi2, nb, resid (n, B)."""
    n, B = M.shape
    floor = np.where(is_roman, FLOOR['roman'], FLOOR['ext'])
    Sf = S.reshape(-1, B)                                   # (G, B)
    out = dict(it=np.zeros(n, int), ia=np.zeros(n, int), off=np.zeros(n), chi2=np.full(n, np.nan),
               nb=np.zeros(n, int), resid=np.full((n, B), np.nan))
    for i0 in range(0, n, chunk):
        m = M[i0:i0 + chunk] - zp
        ok = np.isfinite(m) & np.isfinite(E[i0:i0 + chunk])
        w = np.where(ok, 1.0 / (np.nan_to_num(E[i0:i0 + chunk]) ** 2 + floor ** 2), 0.0)
        m0 = np.where(ok, m, 0.0)
        # offset per (star, grid point) = weighted mean of m - S
        sw = w.sum(1)                                        # (c,)
        smw = (w * m0).sum(1)                                # (c,)
        sSw = w @ Sf.T                                       # (c, G)
        off = (smw[:, None] - sSw) / sw[:, None]
        chi = (w * m0 ** 2).sum(1)[:, None] - 2 * (w * m0) @ Sf.T + w @ (Sf ** 2).T \
            - sw[:, None] * off ** 2
        g = np.argmin(chi, axis=1)
        rows = np.arange(g.size)
        sl = slice(i0, i0 + g.size)
        out['it'][sl], out['ia'][sl] = np.unravel_index(g, S.shape[:2])
        out['off'][sl] = off[rows, g]
        out['chi2'][sl] = chi[rows, g]
        out['nb'][sl] = ok.sum(1)
        out['resid'][sl] = np.where(ok, m - Sf[g] - off[rows, g][:, None], np.nan)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('sources')
    ap.add_argument('seds_npz', help='roman-seds npz (for the wavelength grid)')
    ap.add_argument('out')
    ap.add_argument('--factors')
    ap.add_argument('--prefix', default='01043')
    ap.add_argument('--zp-correction', metavar='ECSV',
                    help='calib/wfi_zp_correction_*.ecsv: per filter x SCA dmag added to the Roman '
                         'mags (per star: median over its detections; needs --factors)')
    ap.add_argument('--no-external', action='store_true', help='Roman bands only')
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    names, types, lam, flam = pickles()
    pb = passbands()
    ids, bands, M, E, is_roman = load_phot(a.sources, a.factors, a.zp_correction, out)
    M_all = M.copy()
    if a.no_external:
        M[:, ~is_roman] = np.nan
    B = len(bands)
    S = np.empty((len(names), AV_GRID.size, B))
    for j, av in enumerate(AV_GRID):
        red = flam * 10 ** (-0.4 * ccm89(lam / 1e4, av))[None, :]
        for k, b in enumerate(bands):
            S[:, j, k] = synth_ab(lam, red, pb[b])
    print(f'{len(ids)} stars, {len(names)} templates x {AV_GRID.size} A_V, {B} bands', flush=True)

    zp = np.zeros(B)
    for it in range(5):
        r = fit(M, E, is_roman, S, zp)
        chi2r = r['chi2'] / np.maximum(r['nb'] - 3, 1)
        good = (chi2r < 3) & (r['nb'] >= 6)
        med = np.nanmedian(r['resid'][good], axis=0)
        step = np.nan_to_num(med - np.nanmedian(med))
        print(f'pass {it}: {good.sum()} good fits; zp step (mmag) ' +
              ' '.join(f'{b}:{1e3 * s:+.0f}' for b, s in zip(bands, step)), flush=True)
        if it < 4:
            zp = zp + step
    if a.no_external:      # held-out bands: observed - prediction of the Roman-only best fit
        Sf = S.reshape(-1, B)[np.ravel_multi_index((r['it'], r['ia']), S.shape[:2])]
        held = M_all[:, ~is_roman] - Sf[:, ~is_roman] - r['off'][:, None]
        r['resid'][:, ~is_roman] = held
    pd.DataFrame(dict(band=bands, zp_offset_mag=zp, n_good=[int(np.isfinite(r['resid'][good, k]).sum())
                                                            for k in range(B)])).to_csv(out / 'sed_fit_zp.csv', index=False)

    # best-fit SEDs on the roman-seds grid, log10 F_nu (arbitrary scale)
    z = np.load(a.seds_npz, allow_pickle=True)
    lam_um = z['lam_um']
    logfnu = np.empty((len(ids), lam_um.size), np.float32)
    flam_grid = np.array([[np.interp(lam_um * 1e4, lam, flam[t] * 10 ** (-0.4 * ccm89(lam / 1e4, av)))
                           for av in AV_GRID] for t in range(len(names))])     # (T, A, L)
    fnu_grid = np.log10(flam_grid * (lam_um * 1e4) ** 2 / C_AA)
    logfnu[:] = fnu_grid[r['it'], r['ia']]
    np.savez(out / f'{a.prefix}_seds.npz', roman_source_id=ids, lam_um=lam_um, logfnu=logfnu,
             gaia_source_id=np.zeros(len(ids), np.int64), optical=np.full(len(ids), 'pickles'),
             nir=np.full(len(ids), 'pickles'))
    res = pd.DataFrame(dict(roman_source_id=ids, template=names[r['it']], sptype=types[r['it']],
                            teff_type=[type_teff(s) for s in types[r['it']]], av=AV_GRID[r['ia']],
                            chi2=r['chi2'], n_bands=r['nb'],
                            chi2r=r['chi2'] / np.maximum(r['nb'] - 3, 1)))
    for k, b in enumerate(bands):
        res[f'resid_{b}'] = r['resid'][:, k]
    src = pd.read_csv(a.sources, usecols=['roman_source_id', 'teff_gspphot', 'optical'])
    res = res.merge(src.rename(columns={'optical': 'optical_rs'}), on='roman_source_id', how='left')
    res.to_csv(out / 'sed_fit.csv', index=False)
    print(res[['chi2r', 'av', 'n_bands']].describe().round(3).to_string())
    print(res.sptype.str.lstrip('rw').str[0].value_counts().to_string())
    plots(res, bands, out, names, types, lam, flam, M, E, zp, r, S, is_roman)


def plots(res, bands, out, names, types, lam, flam, M, E, zp, r, S, is_roman):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 3, figsize=(16, 9))
    a = ax[0, 0]
    for k, b in enumerate(bands):
        v = res[f'resid_{b}'].dropna()
        if len(v) > 50:
            a.boxplot(v.clip(-0.3, 0.3), positions=[k], widths=0.6, showfliers=False)
    a.set_xticks(range(len(bands)), bands, rotation=60, fontsize=8)
    a.axhline(0, color='k', lw=0.5)
    a.set(title='fit residual per band (data - model), mag', ylim=(-0.15, 0.15))
    a = ax[0, 1]
    a.hist(np.log10(res.chi2r.clip(1e-2, 1e3)), 80, color='C0')
    a.set(title=f'log10 chi2r (median {res.chi2r.median():.2f})', xlabel='log10 chi2r')
    a = ax[0, 2]
    order = 'OBAFGKM'
    cls = res.sptype.str.lstrip('rw').str[0]
    lum = res.sptype.str.extract(r'(I+V?|V|IV)$')[0].fillna('?')
    tab = pd.crosstab(cls, lum).reindex([c for c in order if c in set(cls)])
    tab.plot.bar(ax=a, stacked=True)
    a.set(title='best-fit template class (luminosity class stacked)')
    a = ax[1, 0]
    a.hist(res.av, AV_GRID.size, color='C2')
    a.set(title='fitted A_V', xlabel='A_V (mag)')
    a = ax[1, 1]
    g = res.dropna(subset=['teff_gspphot'])
    a.scatter(g.teff_gspphot, g.teff_type, s=4, alpha=0.4)
    a.plot([3000, 9000], [3000, 9000], 'k--', lw=0.8)
    a.set(xlim=(3000, 9000), ylim=(3000, 9000), xlabel='Gaia GSP-Phot Teff',
          ylabel='Teff of the best Pickles type (approx.)',
          title=f'{len(g)} stars with GSP-Phot')
    a = ax[1, 2]
    a.scatter(M[:, 0] - M[:, bands.index('f213')], M[:, bands.index('f158')], s=1, alpha=0.2,
              c=res.teff_type, cmap='coolwarm_r', vmin=3000, vmax=8000)
    a.invert_yaxis()
    a.set(xlabel='F062 - F213', ylabel='F158', title='CMD coloured by fitted Teff', xlim=(-0.5, 4))
    fig.tight_layout()
    fig.savefig(out / 'sed_fit_summary.png', dpi=110)
    plt.close(fig)

    # example fits across colour
    col = M[:, 0] - M[:, bands.index('f213')]
    pick = []
    for q in np.linspace(0.02, 0.98, 12):
        ok = np.isfinite(col) & (r['nb'] >= 10)
        if ok.any():
            pick.append(int(np.flatnonzero(ok)[np.argmin(np.abs(col[ok] - np.nanquantile(col[ok], q)))]))
    pb = passbands()
    piv = {b: np.sqrt(np.trapezoid(pb[b][1] * pb[b][0], pb[b][0]) /
                      np.trapezoid(pb[b][1] / pb[b][0], pb[b][0])) for b in bands}
    fig, ax = plt.subplots(3, 4, figsize=(16, 10))
    for a, i in zip(ax.ravel(), pick):
        t, j = r['it'][i], r['ia'][i]
        spec = flam[t] * 10 ** (-0.4 * ccm89(lam / 1e4, AV_GRID[j]))
        fnu = spec * lam ** 2 / C_AA
        mab = -2.5 * np.log10(fnu) - 48.6 + r['off'][i]
        sel = (lam > 4000) & (lam < 24000)
        a.plot(lam[sel] / 1e4, mab[sel], color='0.4', lw=0.7)
        for k, b in enumerate(bands):
            if np.isfinite(M[i, k]):
                a.errorbar(piv[b] / 1e4, M[i, k] - zp[k], yerr=E[i, k] if np.isfinite(E[i, k]) else 0,
                           fmt='o' if is_roman[k] else 's', color='C3' if is_roman[k] else 'C0', ms=4)
        a.invert_yaxis()
        a.set_title(f'{res.roman_source_id[i][6:]}: {types[t]}, A_V {AV_GRID[j]:.2f}, '
                    f'chi2r {res.chi2r[i]:.1f}', fontsize=8)
        a.set_xscale('log')
    for a in ax[-1]:
        a.set_xlabel('wavelength (um)')
    fig.suptitle('Pickles fits (red = Roman, blue = PS1 / Gaia / 2MASS; AB mag)')
    fig.tight_layout()
    fig.savefig(out / 'sed_fit_examples.png', dpi=110)
    plt.close(fig)


if __name__ == '__main__':
    main()
