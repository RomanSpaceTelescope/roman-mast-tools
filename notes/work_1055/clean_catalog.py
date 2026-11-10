"""Clean 4-band star catalog + CMDs for M13 SCA 2 (1055), with the F146 transient candidates marked.

Same per-filter cuts as select_cmd_sources.py (mag_err < 0.1, chi2nu < 1.5x and mag_err < 1.3x the running
median in 0.25-mag bins), except the nobs floor: 6 in F087/F158/F213, F146_NOBS (default 2) in F146, because
F146 obs 3 has only 2 exposures per dither pointing (pointings 2-4); inside pointing 1 F146 has >= 18 anyway.
Clean = class star and passing in all four filters.
Candidates (star_id, label, ra, dec) matched to the nearest catalog source within 0.1"; `transient_label`
column on every source (empty if none), plotted on every CMD whether or not the source is clean.
Every plot is written twice: `_nomark` (clean stars only) and the default with the candidates plus known variables
(KNOWN.csv: name, ra, dec, otype, e.g. SIMBAD RR* / V* / EB*; matched within 0.3", drawn as black-edged x/+ markers).
python -I clean_catalog.py CATALOG.csv CANDIDATES.csv OUT_DIR [F146_NOBS] [KNOWN.csv] [FORCED_TARGETS.csv]
FORCED_TARGETS.csv (forced_targets.py merge): marker magnitudes = forced CrowdPhot means, every target with one is
plotted; filled = forced_clean in forced_cuts.csv next to it (forced_clean.py: clean cuts without chi2).
"""
import os
import sys
import itertools
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from astropy.coordinates import SkyCoord
import astropy.units as u

cat, cand_path, out = sys.argv[1:4]
F146_NOBS = int(sys.argv[4]) if len(sys.argv) > 4 else 2
KNOWN = sys.argv[5] if len(sys.argv) > 5 else None
FORCED = sys.argv[6] if len(sys.argv) > 6 else None   # forced_targets.csv: target mags from forced CrowdPhot
os.makedirs(out, exist_ok=True)
FILTERS = ('f087', 'f146', 'f158', 'f213')
NOBS = {'f087': 6, 'f146': F146_NOBS, 'f158': 6, 'f213': 6}
CHI_REL, ERR_REL, ERR_MAX, WIDTH, MATCH = 1.5, 1.3, 0.1, 0.25, 0.1
cols = ['roman_source_id', 'ra', 'dec', 'class'] + [
    f'{f}_{c}' for f in FILTERS for c in ('mag', 'mag_err', 'nobs', 'chi2nu')]
d = pd.read_csv(cat, usecols=cols)


def rel(f, col):
    m, v = d[f'{f}_mag'].to_numpy(), d[col].to_numpy()
    ref = pd.Series(v).groupby(np.floor(m / WIDTH)).transform('median').to_numpy()
    return v / ref


for f in FILTERS:
    d[f'{f}_pass'] = (np.isfinite(d[f'{f}_mag']) & (d[f'{f}_mag_err'] < ERR_MAX) & (d[f'{f}_nobs'] >= NOBS[f])
                      & (rel(f, f'{f}_chi2nu') < CHI_REL) & (rel(f, f'{f}_mag_err') < ERR_REL))
d['clean'] = (d['class'] == 'star') & np.logical_and.reduce([d[f'{f}_pass'] for f in FILTERS])

# transient candidates
cand = pd.read_csv(cand_path)
cc = SkyCoord(cand.ra.values * u.deg, cand.dec.values * u.deg)
sc = SkyCoord(d.ra.values * u.deg, d.dec.values * u.deg)
idx, sep, _ = cc.match_to_catalog_sky(sc)
cand['sep_arcsec'] = sep.arcsec
cand['matched'] = cand.sep_arcsec < MATCH
cand['roman_source_id'] = np.where(cand.matched, d.roman_source_id.values[idx], '')
cand['clean'] = np.where(cand.matched, d.clean.values[idx], False)
for f in FILTERS:
    cand[f'{f}_mag'] = np.where(cand.matched, d[f'{f}_mag'].values[idx], np.nan)
    cand[f'{f}_pass'] = np.where(cand.matched, d[f'{f}_pass'].values[idx], False)
d['transient_label'] = ''
d['transient_star_id'] = ''
for i, r in cand[cand.matched].iterrows():
    j = idx[i]
    d.iat[j, d.columns.get_loc('transient_label')] = r['label']
    d.iat[j, d.columns.get_loc('transient_star_id')] = str(r['star_id'])
cand.to_csv(os.path.join(out, '01055_sca02_transients_matched.csv'), index=False)
known = pd.DataFrame(columns=['name', 'ra', 'dec', 'otype', 'matched', 'clean'] + [f'{f}_mag' for f in FILTERS])
if KNOWN:
    known = pd.read_csv(KNOWN)
    kc = SkyCoord(known.ra.values * u.deg, known.dec.values * u.deg)
    ki, ks, _ = kc.match_to_catalog_sky(sc)
    known['sep_arcsec'] = ks.arcsec
    known['matched'] = known.sep_arcsec < 0.3
    known['roman_source_id'] = np.where(known.matched, d.roman_source_id.values[ki], '')
    known['clean'] = np.where(known.matched, d.clean.values[ki], False)
    for f in FILTERS:
        known[f'{f}_mag'] = np.where(known.matched, d[f'{f}_mag'].values[ki], np.nan)
    known.to_csv(os.path.join(out, '01055_sca02_known_variables_matched.csv'), index=False)
    print(f'known variables matched: {int(known.matched.sum())}/{len(known)}, clean: {int(known.clean.sum())}',
          known[known.matched].otype.value_counts().to_dict(), flush=True)

keep = [c for c in d.columns if not c.endswith('_pass')]
d.loc[d.clean, [c for c in keep if c != 'clean']].to_csv(
    os.path.join(out, '01055_sca02_clean_stars.csv'), index=False)
d.to_csv(os.path.join(out, '01055_sca02_catalog_flags.csv.gz'), index=False)  # every source + _pass/clean/transient
n_clean = int(d.clean.sum())
print(f'clean (star, all 4 filters pass; F146 nobs >= {F146_NOBS}): {n_clean} of {len(d)}', flush=True)
print('per-filter pass among stars:', {f: int((d[f'{f}_pass'] & (d['class'] == 'star')).sum()) for f in FILTERS})
print(f'transients matched: {int(cand.matched.sum())}/{len(cand)}, clean: {int(cand.clean.sum())}', flush=True)
print(cand[['star_id', 'label', 'sep_arcsec', 'clean'] + [f'{f}_pass' for f in FILTERS]].to_string(), flush=True)

if FORCED:
    fz = pd.read_csv(FORCED).set_index('target')
    # marker fill = forced_clean from forced_clean.py (same cuts, no chi2: the targets are variable by selection)
    fc = pd.read_csv(os.path.join(os.path.dirname(FORCED), 'forced_cuts.csv')).set_index('target').forced_clean
    for tab, ids in ((cand, 'cand_' + cand.star_id.astype(str)), (known, ['known_%02d' % i for i in range(len(known))])):
        if not len(tab):
            continue
        g = fz.reindex(list(ids))
        for f in FILTERS:
            tab[f'{f}_mag'] = g[f'{f}_forced_mag'].values
        tab['matched'] = np.isfinite(g[[f'{f}_forced_mag' for f in FILTERS]].values).any(axis=1)
        tab['clean'] = fc.reindex(list(ids)).fillna(False).astype(bool).values
    print('forced magnitudes used for the markers:', int(cand.matched.sum()), 'candidates,',
          int(known.matched.sum()), 'known', flush=True)
    cand.to_csv(os.path.join(out, '01055_sca02_transients_forced.csv'), index=False)
    known.to_csv(os.path.join(out, '01055_sca02_known_variables_forced.csv'), index=False)

sel = d[d.clean]
TITLE = (f'M13 (1055) SCA 2, CrowdPhot, ZP-corrected, clean in all 4 bands '
         f'(nobs ≥ 6, F146 ≥ {F146_NOBS}; χ²ν < 1.5×, err < 1.3× median); N = {n_clean:,}')
F = str.upper
LABELS = sorted(cand.label[cand.matched].astype(str).unique())
MARK = dict(zip(LABELS, ['*', 'o', 's', 'D', '^', 'v', 'P', 'X']))
COL = dict(zip(LABELS, ['#d62728', '#1f77b4', '#2ca02c', '#ff7f0e', '#9467bd', '#8c564b', '#e377c2', '#17becf']))


def scatter(ax, x, y):
    ax.scatter(x, y, s=0.4, c='black', alpha=0.3, lw=0, rasterized=True)
    ax.text(0.03, 0.97, f'N = {len(x):,}', transform=ax.transAxes, va='top', fontsize=9)
    ax.grid(alpha=0.3)


KGROUP = {'RR*': ('RR Lyrae', 'X', '#00c8ff'), 'EB*': ('known eclipsing', 'P', '#ff00c8')}
MARKS = True


def overlay(ax, fx, fy, legend=False):
    if not MARKS:
        return
    km = known[known.matched]
    for g in ('RR Lyrae', 'known eclipsing', 'other known variable'):
        k = km[km.otype.map(lambda o: KGROUP.get(o, ('other known variable',))[0]) == g]
        if not len(k):
            continue
        mk, col = {v[0]: v[1:] for v in KGROUP.values()}.get(g, ('h', '#ffb000'))
        x, y = fx(k), fy(k)
        ok = np.isfinite(x) & np.isfinite(y)
        cl = k.clean.values[ok]
        for filled in (True, False):
            sl = cl == filled
            if sl.any():
                ax.scatter(x[ok][sl], y[ok][sl], marker=mk, s=70, lw=1.6, zorder=4,
                           facecolor=col if filled else 'none', edgecolor=col,
                           label=f'{g} ({"clean" if filled else "not clean"})' if legend else None)
    m = cand[cand.matched]
    for lab in LABELS:
        k = m[m.label.astype(str) == lab]
        x, y = fx(k), fy(k)
        ok = np.isfinite(x) & np.isfinite(y)
        if not ok.any():
            continue
        cl = k.clean.values[ok]
        for filled in (True, False):
            s = cl == filled
            if s.any():
                ax.scatter(x[ok][s], y[ok][s], marker=MARK[lab], s=70, lw=1.2, zorder=5,
                           facecolor=COL[lab] if filled else 'none', edgecolor=COL[lab],
                           label=f'{lab} ({"clean" if filled else "not clean"})' if legend else None)
    if legend:
        ax.legend(fontsize=7, loc='lower left', framealpha=0.85)


def save(fig, name):
    fig.tight_layout()
    if not MARKS:
        name += '_nomark'
    fig.savefig(os.path.join(out, name + '.png'), dpi=150, facecolor='white')
    fig.savefig(os.path.join(out, name + '.pdf'), facecolor='white')
    plt.close(fig)


def xlim(x):
    return np.nanpercentile(x, 0.01) - 0.3, np.nanpercentile(x, 99.8) + 0.3


for MARKS in (False, True):
    cmds = []
    for a, b in itertools.combinations(FILTERS, 2):
        for yf in (a, b):
            x, y = sel[f'{a}_mag'] - sel[f'{b}_mag'], sel[f'{yf}_mag']
            fx = lambda k, a=a, b=b: (k[f'{a}_mag'] - k[f'{b}_mag']).to_numpy(float)
            fy = lambda k, yf=yf: k[f'{yf}_mag'].to_numpy(float)
            cmds.append((a, b, yf, x, y, fx, fy))
            fig, ax = plt.subplots(figsize=(7, 9), facecolor='white')
            scatter(ax, x, y)
            overlay(ax, fx, fy, legend=True)
            ax.set_xlim(xlim(x))
            ax.set_ylim(np.nanmax(y) + 0.3, np.nanmin(y) - 0.3)
            ax.set_xlabel(f'{F(a)} − {F(b)} (AB)')
            ax.set_ylabel(f'{F(yf)} (AB)')
            fig.suptitle(TITLE, fontsize=7)
            save(fig, f'01055_sca02_clean_cmd_{yf}_vs_{a}-{b}')

    fig, axs = plt.subplots(3, 4, figsize=(20, 18), facecolor='white')
    for i, (ax, (a, b, yf, x, y, fx, fy)) in enumerate(zip(axs.flat, cmds)):
        scatter(ax, x, y)
        overlay(ax, fx, fy, legend=(i == 0))
        ax.set_xlim(xlim(x))
        ax.set_ylim(np.nanmax(y) + 0.3, np.nanmin(y) - 0.3)
        ax.set_xlabel(f'{F(a)} − {F(b)}')
        ax.set_ylabel(F(yf))
    fig.suptitle(TITLE, fontsize=11)
    save(fig, '01055_sca02_clean_cmd_all')

    fig, axs = plt.subplots(2, 2, figsize=(13, 12), facecolor='white')
    for i, (ax, (a, b, c)) in enumerate(zip(axs.flat, itertools.combinations(FILTERS, 3))):
        x, y = sel[f'{a}_mag'] - sel[f'{b}_mag'], sel[f'{b}_mag'] - sel[f'{c}_mag']
        scatter(ax, x, y)
        overlay(ax, lambda k: (k[f'{a}_mag'] - k[f'{b}_mag']).to_numpy(float),
                lambda k: (k[f'{b}_mag'] - k[f'{c}_mag']).to_numpy(float), legend=(i == 0))
        ax.set_xlim(np.nanpercentile(x, 0.2) - 0.2, np.nanpercentile(x, 99.8) + 0.2)
        ax.set_ylim(np.nanpercentile(y, 0.2) - 0.2, np.nanpercentile(y, 99.8) + 0.2)
        ax.set_xlabel(f'{F(a)} − {F(b)} (AB)')
        ax.set_ylabel(f'{F(b)} − {F(c)} (AB)')
    fig.suptitle(TITLE, fontsize=10)
    save(fig, '01055_sca02_clean_ccd_all')

    # sky map: clean stars + F146 nobs (coverage check)
    fig, axs = plt.subplots(1, 2, figsize=(15, 7), facecolor='white')
    st = d[d['class'] == 'star']
    for ax, (lab, z) in zip(axs, [('clean', d.clean[st.index].astype(float)), ('F146 nobs', st.f146_nobs.clip(upper=30))]):
        im = ax.scatter(st.ra, st.dec, c=z, s=0.2, lw=0, cmap='viridis', rasterized=True)
        plt.colorbar(im, ax=ax, label=lab)
        ax.invert_xaxis(); ax.set_xlabel('RA'); ax.set_ylabel('Dec'); ax.set_title(f'class star: {lab}')
        overlay(ax, lambda k: k.ra.to_numpy(float), lambda k: k.dec.to_numpy(float), legend=(lab == 'clean'))
    save(fig, '01055_sca02_clean_skymap')
print('wrote', out)
