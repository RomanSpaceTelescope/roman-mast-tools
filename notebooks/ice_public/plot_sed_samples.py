"""Sample SEDs with the photometry they were built from, for checking by eye.

    python -I plot_sed_samples.py SED_SOURCES.csv OUT.png --sed NAME=SEDS.npz [--sed ...]
        [--fit sed_fit.csv] [--zp-dmag roman_zp_dmag.csv] [--per-row 6] [--seed 1]

SED_SOURCES.csv = roman-seds' {prefix}_sed_sources.csv (Roman catalogue mags + PS1 /
Gaia / 2MASS). Each --sed is an npz in the roman-seds layout (roman_source_id, lam_um,
logfnu, arbitrary scale): e.g. pivot=snapshot/seds/01043_seds.npz,
pickles=seds_pickles/01043_seds.npz. Each SED is shifted onto the star's Roman mags
(median offset at the Roman pivots), so the curves show shape only. --zp-dmag
(fit_seds' per-star flux-scale correction) adds dmag to the Roman points; the
uncorrected ones are drawn hollow.

Rows: stars whose optical SED came from Roman mags only, stars with PS1, and stars
with fitted A_V >= 1 (needs --fit), each spread over F062 - F213 colour.
"""
import argparse

import numpy as np
import pandas as pd

ROMAN = {'f062': 0.620, 'f087': 0.869, 'f106': 1.060, 'f129': 1.293, 'f146': 1.464,
         'f158': 1.577, 'f184': 1.842, 'f213': 2.125}
ROMAN_EDGES = {'f062': (0.48, 0.76), 'f087': (0.76, 0.98), 'f106': (0.93, 1.19),
               'f129': (1.13, 1.45), 'f146': (0.93, 2.00), 'f158': (1.38, 1.77),
               'f184': (1.68, 2.00), 'f213': (1.95, 2.30)}
EXT = {  # mag column, pivot um, AB - Vega
    'PS1 g': ('g_mean_psf_mag', 0.481, 0.0), 'PS1 r': ('r_mean_psf_mag', 0.617, 0.0),
    'PS1 i': ('i_mean_psf_mag', 0.752, 0.0), 'PS1 z': ('z_mean_psf_mag', 0.866, 0.0),
    'PS1 y': ('y_mean_psf_mag', 0.962, 0.0),
    'Gaia BP': ('phot_bp_mean_mag', 0.511, 25.3540 - 25.3385),
    'Gaia G': ('phot_g_mean_mag', 0.622, 25.8010 - 25.6874),
    'Gaia RP': ('phot_rp_mean_mag', 0.777, 25.1040 - 24.7479),
    '2MASS J': ('j_m', 1.235, 0.91), '2MASS H': ('h_m', 1.662, 1.39),
    '2MASS Ks': ('ks_m', 2.159, 1.85),
}
STYLE = [('0.15', '-', 1.1), ('C1', '--', 1.1), ('C2', ':', 1.3), ('C4', '-.', 1.0)]


def load_sed(path):
    z = np.load(path, allow_pickle=True)
    return {s: i for i, s in enumerate(z['roman_source_id'])}, z['lam_um'], z['logfnu']


def pick(df, n, rng):
    """n stars spread over F062 - F213 colour (one per equal-count bin, random in it)."""
    if len(df) == 0:
        return []
    df = df.sort_values('col')
    out = []
    for part in np.array_split(np.arange(len(df)), min(n, len(df))):
        out.append(df.index[rng.choice(part)])
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('sources')
    ap.add_argument('out')
    ap.add_argument('--sed', action='append', required=True, metavar='NAME=NPZ')
    ap.add_argument('--fit', help='fit_seds sed_fit.csv (template, A_V, chi2r in titles)')
    ap.add_argument('--zp-dmag', help="fit_seds' roman_zp_dmag.csv (per star dmag_<filter>)")
    ap.add_argument('--per-row', type=int, default=6)
    ap.add_argument('--seed', type=int, default=1)
    a = ap.parse_args(argv)
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    cols = ['roman_source_id', 'optical', 'nir'] + [f'{b}_mag' for b in ROMAN] + \
        [f'{b}_mag_err' for b in ROMAN] + [c for c, _, _ in EXT.values()]
    src = pd.read_csv(a.sources, usecols=lambda c: c in cols)
    src['col'] = src.f062_mag - src.f213_mag
    seds = [(n, *load_sed(p)) for n, p in (s.split('=', 1) for s in a.sed)]
    for _, idx, _, _ in seds:
        src = src[src.roman_source_id.isin(idx)]
    src = src[np.isfinite(src.col)]
    fit = None
    if a.fit:
        fit = pd.read_csv(a.fit, usecols=['roman_source_id', 'template', 'sptype', 'av', 'chi2r'])
        src = src.merge(fit, on='roman_source_id', how='left')
    if a.zp_dmag:
        src = src.merge(pd.read_csv(a.zp_dmag), on='roman_source_id', how='left')
    rng = np.random.default_rng(a.seed)
    rows = [('optical SED from Roman mags only', src[src.optical == 'roman']),
            ('optical SED from PS1', src[src.optical.isin(['ps1', 'xp'])])]
    if fit is not None:
        rows.append(('fitted A_V >= 1', src[src.av >= 1]))
    rows = [(t, d) for t, d in rows if len(d)]
    n = a.per_row
    fig, ax = plt.subplots(len(rows), n, figsize=(3.1 * n, 3.0 * len(rows) + 0.6),
                           squeeze=False)
    for r, (title, d) in enumerate(rows):
        for c, i in enumerate(pick(d, n, rng)):
            s, axc = src.loc[i], ax[r, c]
            rm = np.array([s[f'{b}_mag'] for b in ROMAN])
            if a.zp_dmag:
                raw = rm.copy()
                rm = rm + np.array([s.get(f'dmag_{b}', 0.0) for b in ROMAN], float)
            rl = np.array(list(ROMAN.values()))
            for b, (lo, hi) in ROMAN_EDGES.items():
                if b in ('f062', 'f087'):
                    axc.axvspan(lo, hi, color='C3' if b == 'f062' else 'C0', alpha=0.07, lw=0)
            for k, (name, idx, lam, lf) in enumerate(seds):
                m = -2.5 * lf[idx[s.roman_source_id]].astype(float)
                ok = np.isfinite(m)
                at = np.interp(np.log(rl), np.log(lam[ok]), m[ok])
                good = np.isfinite(rm)
                m = m + np.nanmedian(rm[good] - at[good])
                colr, ls, lw = STYLE[k % len(STYLE)]
                axc.plot(lam, m, color=colr, ls=ls, lw=lw, label=name)
            for name, (cn, lp, off) in EXT.items():
                v = s.get(cn, np.nan)
                if np.isfinite(v):
                    axc.plot(lp, v + off, 's', ms=4, mfc='none', mec='C0',
                             label='PS1 / Gaia / 2MASS' if name == 'PS1 g' else None)
            er = np.array([s[f'{b}_mag_err'] for b in ROMAN])
            if a.zp_dmag:
                axc.plot(rl, raw, 'o', ms=4, mfc='none', mec='C3', alpha=0.7,
                         label='Roman, no zp correction')
            axc.errorbar(rl, rm, yerr=np.nan_to_num(er), fmt='o', ms=4, color='C3',
                         label='Roman (catalogue mean' + (', zp-corrected)' if a.zp_dmag else ')'),
                         zorder=5)
            axc.set_xscale('log')
            axc.set_xlim(0.38, 2.5)
            axc.set_xticks([0.4, 0.6, 1, 1.5, 2], ['0.4', '0.6', '1', '1.5', '2'])
            yl = np.nanmin(rm) - 0.6, np.nanmax(rm) + 0.8
            axc.set_ylim(yl[1], yl[0])
            t = f'{s.roman_source_id[6:]}\nF062-F213 {s.col:.2f}'
            if fit is not None and isinstance(s.get('sptype'), str):
                t += f', {s.sptype} A_V {s.av:.2f}, chi2r {s.chi2r:.1f}'
            axc.set_title(t, fontsize=7)
            axc.tick_params(labelsize=7)
            if c == 0:
                axc.set_ylabel(f'{title}\nAB mag', fontsize=8)
            if r == len(rows) - 1:
                axc.set_xlabel('wavelength (µm)', fontsize=8)
        for c in range(len(pick(d, n, np.random.default_rng(0))), n):
            ax[r, c].set_visible(False)
    h, l = ax[0, 0].get_legend_handles_labels()
    fig.suptitle('Sample SEDs (each shifted onto the Roman mags; shaded red = F062, blue = F087)',
                 y=0.995, fontsize=10)
    fig.legend(h, l, loc='upper center', bbox_to_anchor=(0.5, 0.975), ncol=len(l), fontsize=8,
               frameon=False)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(a.out, dpi=120)
    print(f'wrote {a.out}')


if __name__ == '__main__':
    main()
