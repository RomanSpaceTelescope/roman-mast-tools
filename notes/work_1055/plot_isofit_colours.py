"""Six-colour CMDs (vs F146) of the M13 SCA 2 clean stars with the fitted MIST v2.5 models of fit_isochrone.py:
best with free DM, and best with DM fixed to the literature 14.35, each with its own fitted per-filter offsets
(data - model, F146 = 0) applied to the model. Lower row of each panel pair: ridge - model.
python -I plot_isofit_colours.py EXPORT.csv GROUPS.csv ISO_DIR GRID.csv OUT_PREFIX"""
import sys
import itertools
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

src, groups, isod, grid, pre = sys.argv[1:6]
F = ('f087', 'f146', 'f158', 'f213')
PAIRS = list(itertools.combinations(F, 2))
AF = {'f087': 0.40, 'f146': 0.18, 'f158': 0.16, 'f213': 0.10}
TAG = {-1.25: 'm125', -1.5: 'm150', -1.75: 'm175'}


def read_iso(path):
    cols, blocks, cur = None, [], []
    for line in open(path):
        if line.startswith('# EEP'):
            cols = line[1:].split()
            if cur:
                blocks.append(cur); cur = []
        elif not line.startswith('#') and line.strip():
            cur.append([float(v) for v in line.split()])
    blocks.append(cur)
    return [pd.DataFrame(b, columns=cols) for b in blocks if b]


import os
R = pd.read_csv(grid)
dof = R.n.iloc[0] - 7
# literature [Fe/H] / E(B-V) held fixed (ISO_FEH, ISO_EBV); the free fit is degenerate without the bright RGB
Y = os.environ.get('ISOFIT_Y', 'f146')
if os.environ.get('ISO_FEH'):       # optional: hold [Fe/H] / E(B-V) at given values
    R = R[(R.feh == float(os.environ['ISO_FEH'])) & (R.ebv.round(2) == float(os.environ.get('ISO_EBV', 0.02)))]
free = R.iloc[0]
lit = R[(R.dm.round(2) == 14.35) & (R.feh == free.feh)]
fixed = lit.iloc[0]
eye = lit[(lit.age - 14.1).abs() < 0.2].iloc[0]
SUB = R[(R.feh == free.feh) & (R.ebv == free.ebv)]
MODELS = [('best fit, DM free', free, '#d62728', '-'), ('best fit, DM = 14.35 (literature)', fixed, '#1f77b4', '--'),
          ('14.1 Gyr, DM = 14.35', eye, '#2ca02c', ':')]
isos = {}
for _, m, _, _ in MODELS:
    if m.feh not in isos:
        isos[m.feh] = read_iso(f'{isod}/feh_{TAG[m.feh]}_afe_p4_vvcrit0.0_full.iso.Roman')


def model_mags(m):
    d = min(isos[m.feh], key=lambda x: abs(10 ** (x.log10_isochrone_age_yr.iat[0] - 9) - m.age))
    d = d[d.phase.isin([0, 2])]
    off = {f: m.get(f'off_{f}', 0.0) for f in F}
    return {f: d[f'Roman_{f.upper()}'].to_numpy() + 3.1 * m.ebv * AF[f] + off[f] for f in F}   # absolute + A + offset


e = pd.read_csv(src, low_memory=False)
g = pd.read_csv(groups)[['roman_source_id', 'group']]
e = e[e.target_id.isna()].merge(g, on='roman_source_id')
RA0, DE0, RMIN = 250.42346, 36.46131, 150.0      # same stars as the fit
e['r'] = np.hypot((e.ra - RA0) * np.cos(np.radians(DE0)), e.dec - DE0) * 3600
seq = e.group.isin(['main sequence', 'turnoff', 'subgiant branch', 'red giant branch']) & (e.r >= RMIN)
edges = np.arange(float(os.environ.get('ISOFIT_MAGLO', 16.4)), float(os.environ.get('ISOFIT_MAGHI', 22.6)) + 0.01, 0.2); mid = 0.5 * (edges[1:] + edges[:-1])
fig = plt.figure(figsize=(17, 13), facecolor='white')
gs = fig.add_gridspec(4, 3, height_ratios=[3, 1, 3, 1], hspace=0.08, wspace=0.22)
for i, (a, b) in enumerate(PAIRS):
    ax = fig.add_subplot(gs[2 * (i // 3), i % 3]); axr = fig.add_subplot(gs[2 * (i // 3) + 1, i % 3])
    c = e[f'{a}_mag'] - e[f'{b}_mag']
    yd = e[f'{Y}_mag']
    okb = (e.f146_mag > 17.8) if ('f146' in (a, b) and Y != 'f146') else np.ones(len(e), bool)   # F146 bright: unreliable
    ax.scatter(c[okb], yd[okb], s=0.3, c='0.3', alpha=0.35, lw=0, rasterized=True)
    ax.scatter(c[~okb], yd[~okb], s=0.3, c='#e8a0a0', alpha=0.5, lw=0, rasterized=True)
    ridge = np.array([np.median(c[seq & okb & (yd >= lo) & (yd < hi)]) if (seq & okb & (yd >= lo) & (yd < hi)).sum() >= 8
                      else np.nan for lo, hi in zip(edges[:-1], edges[1:])])
    ax.plot(ridge, mid, 'k.', ms=3, label='ridge (median per 0.2 mag, stars > 150")')
    for name, m, col, ls in MODELS:
        mm = model_mags(m)
        x, y = mm[a] - mm[b], mm[Y] + m.dm
        ax.plot(x, y, color=col, ls=ls, lw=1.3,
                label=f'{name}: [Fe/H] {m.feh:+.2f}, {m.age:.1f} Gyr, DM {m.dm:.2f}, E(B−V) {m.ebv:.2f}, χ²ν {m.chi2 / dof:.1f}')
        to = np.argmin(np.where(y < 21.5, mm['f087'] - mm['f213'], 9))
        res = np.full(len(mid), np.nan)
        for br, sel in ((slice(0, to + 1), mid >= y[to]), (slice(to, None), mid < y[to])):
            o = np.argsort(y[br]); res[sel] = np.interp(mid[sel], y[br][o], x[br][o], left=np.nan, right=np.nan)
        axr.plot(mid, ridge - res, color=col, ls=ls, marker='.', ms=3, lw=1)
    lo_, hi_ = np.nanpercentile(c[seq], [0.2, 99.8])
    ax.set_xlim(lo_ - 0.1, hi_ + 0.15); ax.set_ylim(24.4, 15.4)
    ax.set_ylabel(f'{Y.upper()} (AB)'); ax.grid(alpha=0.25); ax.tick_params(labelbottom=False)
    ax.text(0.97, 0.97, f'{a.upper()} − {b.upper()}', transform=ax.transAxes, ha='right', va='top', fontsize=11, fontweight='bold')
    axr.axhline(0, color='k', lw=0.6); axr.set_ylim(-0.15, 0.15); axr.set_xlim(edges[0] - 0.2, edges[-1] + 0.2); axr.grid(alpha=0.25)
    axr.set_xlabel(f'{Y.upper()} (AB)   [lower: ridge − model in {a.upper()} − {b.upper()}]', fontsize=8); axr.set_ylabel('Δ colour', fontsize=8)
    if i == 0:
        ax.legend(fontsize=6.5, loc='lower left', framealpha=0.9)
fig.suptitle(f'M13 (1055) SCA 2 clean stars vs fitted MIST v2.5 Roman isochrones ([α/Fe] = +0.4), magnitude axis {Y.upper()}; '
             f'fit on stars > 150" from the centre, {Y.upper()} {edges[0]:.1f}–{edges[-1]:.1f}; pink = F146 < 17.8 (unreliable, not fitted);\n'
             'models include their fitted per-filter offsets (data − model, ' + Y.upper() + ' = 0): '
             + ';  '.join(f'{n}: ' + ', '.join(f'{f.upper()} {m.get(f"off_{f}", 0):+.3f}' for f in F if f != Y)
                          for n, m, _, _ in MODELS), fontsize=9)
for ext in ('png', 'pdf'):
    fig.savefig(f'{pre}_cmd_all_colours_isofit_y{Y}.{ext}', dpi=130, facecolor='white', bbox_inches='tight')
for n, m, _, _ in MODELS:
    print(n, dict(feh=m.feh, age=round(m.age, 2), dm=m.dm, ebv=m.ebv, chi2r=round(m.chi2 / dof, 2),
                  off=(round(m.off_f087, 3), round(m.off_f158, 3), round(m.off_f213, 3))))
