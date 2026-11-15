"""Record source selection for the M13 SCA 2 (1055) CMDs, plus every CMD and color-color diagram.

Per filter, a star passes if mag_err < 0.1, nobs >= 6, chi2nu < 1.5 x and mag_err < 1.3 x their
running median in 0.25-mag bins of that filter (see notes/cmd_1055_sca02_2026-11-04_quality.md).
Record selection = class star and passing in F087 and F213. Each plot also requires the
filters it uses to pass.
python -I notes/work_1055/select_cmd_sources.py CATALOG.csv OUT_DIR
"""
import os
import sys
import itertools
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

cat, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
FILTERS = ('f087', 'f146', 'f158', 'f213')
RECORD = ('f087', 'f213')
NOBS, CHI_REL, ERR_REL, ERR_MAX, WIDTH = 6, 1.5, 1.3, 0.1, 0.25
cols = ['roman_source_id', 'ra', 'dec', 'class'] + [
    f'{f}_{c}' for f in FILTERS for c in ('mag', 'mag_err', 'nobs', 'chi2nu')]
d = pd.read_csv(cat, usecols=cols)


def rel(f, col):
    m, v = d[f'{f}_mag'].to_numpy(), d[col].to_numpy()
    b = np.floor(m / WIDTH)
    ref = pd.Series(v).groupby(b).transform('median').to_numpy()
    return v / ref


ok = {}
for f in FILTERS:
    d[f'{f}_chi2nu_rel'] = rel(f, f'{f}_chi2nu')
    d[f'{f}_err_rel'] = rel(f, f'{f}_mag_err')
    ok[f] = (np.isfinite(d[f'{f}_mag']) & (d[f'{f}_mag_err'] < ERR_MAX) & (d[f'{f}_nobs'] >= NOBS)
             & (d[f'{f}_chi2nu_rel'] < CHI_REL) & (d[f'{f}_err_rel'] < ERR_REL))
    d[f'{f}_pass'] = ok[f]
star = d['class'] == 'star'
record = star & np.logical_and.reduce([ok[f] for f in RECORD])
d['record'] = record
sel = d[record]
sel.to_csv(os.path.join(out, '01055_sca02_cmd_selection.csv'), index=False)
print(f'record selection: {len(sel)} of {len(d)}; per-filter pass among it:',
      {f: int(sel[f'{f}_pass'].sum()) for f in FILTERS}, flush=True)

TITLE = 'M13 (1055) SCA 2, CrowdPhot, record selection (nobs ≥ 6, χ²ν < 1.5×, err < 1.3× median)'
F = lambda f: f.upper()


def scatter(ax, x, y, n):
    ax.scatter(x, y, s=0.4, c='black', alpha=0.3, lw=0, rasterized=True)
    ax.text(0.03, 0.97, f'N = {n:,}', transform=ax.transAxes, va='top', fontsize=9)
    ax.grid(alpha=0.3)


def save(fig, name):
    fig.tight_layout()
    fig.savefig(os.path.join(out, name + '.png'), dpi=150, facecolor='white')
    fig.savefig(os.path.join(out, name + '.pdf'), facecolor='white')
    plt.close(fig)


def xlim(x):
    # blue side from the 0.01 percentile so the blue HB fits (F087 − F213 out to −2)
    return np.nanpercentile(x, 0.01) - 0.3, np.nanpercentile(x, 99.8) + 0.3


pairs = list(itertools.combinations(FILTERS, 2))
cmd_all = []
for a, b in pairs:
    for yf in (a, b):
        k = sel[sel[f'{a}_pass'] & sel[f'{b}_pass']]
        x, y = k[f'{a}_mag'] - k[f'{b}_mag'], k[f'{yf}_mag']
        cmd_all.append((a, b, yf, x, y))
        fig, ax = plt.subplots(figsize=(7, 9), facecolor='white')
        scatter(ax, x, y, len(k))
        ax.set_xlim(xlim(x))
        ax.set_ylim(np.nanmax(y) + 0.3, np.nanmin(y) - 0.3)
        ax.set_xlabel(f'{F(a)} − {F(b)} (AB)')
        ax.set_ylabel(f'{F(yf)} (AB)')
        fig.suptitle(TITLE, fontsize=8)
        save(fig, f'01055_sca02_cmd_{yf}_vs_{a}-{b}')

fig, axs = plt.subplots(3, 4, figsize=(20, 18), facecolor='white')
for ax, (a, b, yf, x, y) in zip(axs.flat, cmd_all):
    scatter(ax, x, y, len(x))
    ax.set_xlim(xlim(x))
    ax.set_ylim(np.nanmax(y) + 0.3, np.nanmin(y) - 0.3)
    ax.set_xlabel(f'{F(a)} − {F(b)}')
    ax.set_ylabel(F(yf))
fig.suptitle(TITLE, fontsize=11)
save(fig, '01055_sca02_cmd_all')

trip = list(itertools.combinations(FILTERS, 3))
fig, axs = plt.subplots(2, 2, figsize=(13, 12), facecolor='white')
for ax, (a, b, c) in zip(axs.flat, trip):
    k = sel[sel[f'{a}_pass'] & sel[f'{b}_pass'] & sel[f'{c}_pass']]
    x, y = k[f'{a}_mag'] - k[f'{b}_mag'], k[f'{b}_mag'] - k[f'{c}_mag']
    for axx in (ax,):
        scatter(axx, x, y, len(k))
        axx.set_xlim(np.nanpercentile(x, 0.2) - 0.2, np.nanpercentile(x, 99.8) + 0.2)
        axx.set_ylim(np.nanpercentile(y, 0.2) - 0.2, np.nanpercentile(y, 99.8) + 0.2)
        axx.set_xlabel(f'{F(a)} − {F(b)} (AB)')
        axx.set_ylabel(f'{F(b)} − {F(c)} (AB)')
    f1, a1 = plt.subplots(figsize=(7, 7), facecolor='white')
    scatter(a1, x, y, len(k))
    a1.set_xlim(ax.get_xlim()); a1.set_ylim(ax.get_ylim())
    a1.set_xlabel(ax.get_xlabel()); a1.set_ylabel(ax.get_ylabel())
    f1.suptitle(TITLE, fontsize=8)
    save(f1, f'01055_sca02_ccd_{a}-{b}_vs_{b}-{c}')
fig.suptitle(TITLE, fontsize=11)
save(fig, '01055_sca02_ccd_all')
print('wrote', out)
