"""Spot check of the CRDS-flat photometric step with MAST's own L4 source catalogs (romancal, same roman_0104 L2).
Per SCA: match sources of two exposures (0.1"), point-like and unflagged, S/N > 50; median flux ratio B/A for
several romancal flux columns. Compared with (1) our roman-phot trend for that SCA (as delivered),
(2) the flat-median ratio median(flat_ref)/median(flat_k) of the two exposures, (3) both combined.

python -I scripts/ice_reproc1043/l4_spotcheck.py EXP_A_DIR EXP_B_DIR R0_TREND_DIR PER_EXP_SCA_CSV OUT_PREFIX
"""
import glob
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from astropy.coordinates import SkyCoord
import astropy.units as u

plt.rcParams.update({'font.family': 'serif', 'font.size': 9})
COLS = ['aper04_flux', 'aper08_flux', 'aper16_flux', 'psf_flux', 'kron_flux']


def cat(d, sca):
    f = glob.glob(f'{d}/l2/*_wfi{sca:02d}_*_cat.parquet')
    if not f:
        return None
    t = pd.read_parquet(f[0])
    ok = (~t.is_extended.astype(bool)) & (t.image_flags == 0) & (t.psf_flags == 0) & (t.warning_flags == 0)
    ok &= t.psf_flux / t.psf_flux_err > 50
    return t[ok]


def main(a_dir, b_dir, trend_dir, per_csv, out):
    la, lb = os.path.basename(a_dir), os.path.basename(b_dir)
    per = pd.read_csv(per_csv).set_index(['exp_label', 'sca'])
    tr = pd.read_csv(f'{trend_dir}/01043_aper_dumo_trend.csv').query('cell_x == -1')
    key = lambda lab: 1000 * int(lab[5:7]) + int(lab[7:10])
    filt = la[-4:]
    rows, allr = [], []
    for sca in range(1, 19):
        A, B = cat(a_dir, sca), cat(b_dir, sca)
        if A is None or B is None or not len(A) or not len(B):
            continue
        ca, cb = SkyCoord(A.ra.values * u.deg, A.dec.values * u.deg), SkyCoord(B.ra.values * u.deg, B.dec.values * u.deg)
        i, sep, _ = cb.match_to_catalog_sky(ca)
        m = sep.arcsec < 0.1
        a, b = A.iloc[i[m]].reset_index(drop=True), B[m].reset_index(drop=True)
        r = {'sca': sca, 'n': int(m.sum())}
        for c in COLS:
            q = b[c].values / a[c].values
            r[c] = 100 * (np.nanmedian(q) - 1)
        allr.append(pd.DataFrame({'sca': sca, 'r': 100 * (b.aper08_flux.values / a.aper08_flux.values - 1),
                                  'flux': a.aper08_flux.values}))
        # our roman-phot trend, this SCA, epoch of B vs epoch of A (as delivered)
        t = tr[(tr['filter'] == filt) & (tr.sca == sca)].set_index('epoch_key').pct
        r['romanphot_trend'] = 100 * ((1 + t.get(key(lb), np.nan) / 100) / (1 + t.get(key(la), np.nan) / 100) - 1)
        fa, fb = per.loc[(la, sca)], per.loc[(lb, sca)]
        # flux_on_ref = flux / factor; so flat-only change B/A in delivered flux = factor_B / factor_A
        r['flat_step'] = 100 * (fb.factor / fa.factor - 1)
        r['l4_aper08_flat_removed'] = 100 * ((1 + r['aper08_flux'] / 100) / (fb.factor / fa.factor) - 1)
        r['flat_A'], r['flat_B'] = fa.flat_k, fb.flat_k
        rows.append(r)
    d = pd.DataFrame(rows).set_index('sca')
    d.to_csv(f'{out}.csv')
    s = pd.concat(allr)
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    x = d.index.values
    ax[0].plot(x, d.aper08_flux, 'o', label='L4 romancal aper08 (as delivered)')
    ax[0].plot(x, d.psf_flux, 'x', label='L4 romancal psf_flux')
    ax[0].plot(x, d.romanphot_trend, 's', mfc='none', label='our roman-phot trend (as delivered)')
    ax[0].plot(x, d.flat_step, '_', ms=14, mew=2, color='C2', label='flat-median step (flat_ref/flat_k ratio)')
    ax[0].plot(x, d.l4_aper08_flat_removed, 'D', ms=4, color='C3', label='L4 aper08, flat step removed')
    ax[0].axhline(0, color='k', lw=0.5)
    ax[0].set_xlabel('SCA'); ax[0].set_ylabel(f'{lb[:10]} / {la[:10]} − 1 (%)')
    ax[0].set_xticks(x)
    ax[0].legend(fontsize=7)
    ax[0].grid(alpha=0.3)
    ax[0].set_title(f'{filt.upper()}: {la} → {lb}', fontsize=8)
    ax[1].hexbin(np.log10(s.flux), s.r, gridsize=60, extent=(np.log10(s.flux.min()), np.log10(s.flux.max()), -30, 50),
                 bins='log', cmap='Greys')
    ax[1].axhline(np.median(s.r), color='C0', label=f'median {np.median(s.r):+.2f} %')
    ax[1].axhline(np.median(d.flat_step), color='C2', ls='--', label=f'flat step (median SCA) {np.median(d.flat_step):+.2f} %')
    ax[1].set_xlabel('log10 aper08 flux at A (MJy/sr·px)'); ax[1].set_ylabel('per-star ratio − 1 (%)')
    ax[1].legend(fontsize=7)
    ax[1].set_title('all SCAs, matched L4 point sources (aper08)', fontsize=8)
    fig.tight_layout()
    fig.savefig(f'{out}.png', dpi=150)
    print(d.round(2).to_string())
    print('median over SCAs:', d.median(numeric_only=True).round(2).to_dict())


if __name__ == '__main__':
    main(*sys.argv[1:6])
