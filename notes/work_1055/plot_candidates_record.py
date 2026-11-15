"""F146 variable candidates on the record-selection CMDs of M13 SCA 2 (1055).

Background = select_cmd_sources.py's record selection (same plot style and limits). Candidates =
candidate_colors.py on the same single_dumo catalog (confident matches only: match_ok); filled if the
candidate itself passes the record selection + the plot's filters, hollow if not.
python -I notes/work_1055/plot_candidates_record.py SELECTION.csv CANDIDATES.csv OUT_DIR
"""
import os
import sys
import itertools
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sel_path, cand_path, out = sys.argv[1:4]
os.makedirs(out, exist_ok=True)
FILTERS = ('f087', 'f146', 'f158', 'f213')
LABEL = {224443, 355793, 473599, 481245, 521876, 582044, 586541}   # eclipse / EB
sel = pd.read_csv(sel_path, usecols=['roman_source_id'] + [f'{f}_{c}' for f in FILTERS for c in ('mag', 'pass')])
c = pd.read_csv(cand_path)
c = c[c.match_ok].copy()
passes = sel.set_index('roman_source_id')
c['in_record'] = c.roman_source_id.isin(passes.index)
for f in FILTERS:
    c[f'{f}_pass'] = c.roman_source_id.map(passes[f'{f}_pass']).fillna(False).astype(bool)
print(c[['star_id', 'roman_source_id', 'in_record'] + [f'{f}_pass' for f in FILTERS]].to_string(index=False))
TITLE = 'M13 (1055) SCA 2, record selection, F146 variable candidates (filled = candidate passes the selection)'
F = lambda f: f.upper()


def xlim(x):
    return np.nanpercentile(x, 0.01) - 0.3, np.nanpercentile(x, 99.8) + 0.3


def draw(ax, a, b, yf, fs=6.5):
    k = sel[sel[f'{a}_pass'] & sel[f'{b}_pass']]
    x, y = k[f'{a}_mag'] - k[f'{b}_mag'], k[f'{yf}_mag']
    ax.scatter(x, y, s=0.4, c='black', alpha=0.3, lw=0, rasterized=True)
    ax.text(0.03, 0.97, f'N = {len(k):,}', transform=ax.transAxes, va='top', fontsize=9)
    ax.grid(alpha=0.3)
    cx, cy = c[f'{a}_mag'] - c[f'{b}_mag'], c[f'{yf}_mag']
    good = c.in_record & c[f'{a}_pass'] & c[f'{b}_pass']
    ecl = c.star_id.isin(LABEL)
    for m, s, col, lab, msk in (('*', 90, 'tab:red', 'NEW', ~ecl), ('o', 55, 'tab:blue', 'eclipse / EB', ecl)):
        ax.scatter(cx[msk & good], cy[msk & good], s=s, marker=m, c=col, ec='k', lw=0.5, zorder=5, label=lab)
        ax.scatter(cx[msk & ~good], cy[msk & ~good], s=s, marker=m, facecolors='none', ec=col, lw=1.0, zorder=5,
                   label=lab + ' (fails selection)')
    for xi, yi, sid in zip(cx, cy, c.star_id):
        if np.isfinite(xi) and np.isfinite(yi):
            ax.annotate(str(sid), (xi, yi), xytext=(4, 2), textcoords='offset points', fontsize=fs, color='tab:red')
    ax.set_xlim(xlim(x))
    ax.set_ylim(np.nanmax(y) + 0.3, np.nanmin(y) - 0.3)


def save(fig, name):
    fig.tight_layout()
    fig.savefig(os.path.join(out, name + '.png'), dpi=150, facecolor='white')
    fig.savefig(os.path.join(out, name + '.pdf'), facecolor='white')
    plt.close(fig)


panels = [(a, b, yf) for a, b in itertools.combinations(FILTERS, 2) for yf in (a, b)]
for a, b, yf in panels:
    fig, ax = plt.subplots(figsize=(7, 9), facecolor='white')
    draw(ax, a, b, yf)
    ax.set_xlabel(f'{F(a)} − {F(b)} (AB)'); ax.set_ylabel(f'{F(yf)} (AB)')
    ax.legend(fontsize=7, loc='lower left')
    fig.suptitle(TITLE, fontsize=7)
    save(fig, f'01055_sca02_cmd_{yf}_vs_{a}-{b}_candidates')
fig, axs = plt.subplots(3, 4, figsize=(20, 18), facecolor='white')
for ax, (a, b, yf) in zip(axs.flat, panels):
    draw(ax, a, b, yf, fs=5.5)
    ax.set_xlabel(f'{F(a)} − {F(b)}'); ax.set_ylabel(F(yf))
axs.flat[0].legend(fontsize=7, loc='lower left')
fig.suptitle(TITLE, fontsize=11)
save(fig, '01055_sca02_cmd_all_candidates')
print('wrote', out)
