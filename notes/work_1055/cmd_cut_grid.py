"""CMD cut variants for M13 SCA 2 (1055) from the uncut single-exposure catalog.

Per-star cuts that scale with magnitude (a fixed per-detection cp_chisq cut removes every
star brighter than F213 ~ 19: CrowdPhot's chi2 grows with flux).
python -I notes/work_1055/cmd_cut_grid.py CATALOG.csv OUT_PREFIX
"""
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

cat, out = sys.argv[1], sys.argv[2]
F = ('f087', 'f213')
cols = ['class'] + [f'{f}_{c}' for f in F for c in ('mag', 'mag_err', 'nobs', 'chi2nu')]
d = pd.read_csv(cat, usecols=cols)
d = d[np.isfinite(d.f087_mag) & np.isfinite(d.f213_mag)].reset_index(drop=True)
print(len(d), 'sources with both filters')
for f in F:
    print(f, 'nobs quantiles', d[f'{f}_nobs'].quantile([.1, .5, .9, 1]).tolist())


def rel(f, col, q=0.5, width=0.25):
    """col / its running quantile vs the filter's magnitude (bins of `width` mag)."""
    m, v = d[f'{f}_mag'].to_numpy(), d[col].to_numpy()
    b = np.floor(m / width).astype(int)
    ref = pd.Series(v).groupby(b).transform(lambda s: s.quantile(q)).to_numpy()
    return v / ref


for f in F:
    d[f'{f}_chi_rel'] = rel(f, f'{f}_chi2nu')
    d[f'{f}_err_rel'] = rel(f, f'{f}_mag_err')
nmax = {f: d[f'{f}_nobs'].max() for f in F}
star = d['class'] == 'star'
err01 = (d.f087_mag_err < 0.1) & (d.f213_mag_err < 0.1)
nobs = np.logical_and.reduce([d[f'{f}_nobs'] >= 0.75 * nmax[f] for f in F])
chi = np.logical_and.reduce([d[f'{f}_chi_rel'] < 1.5 for f in F])
errr = np.logical_and.reduce([d[f'{f}_err_rel'] < 1.3 for f in F])
tight = (d.f087_mag_err < 0.03) & (d.f213_mag_err < 0.03)
def nob(n):
    return np.logical_and.reduce([d[f'{f}_nobs'] >= n for f in F])


variants = [
    ('star, err < 0.1 (old)', star & err01),
    ('nobs >= 3, chi + errrel', star & err01 & nob(3) & chi & errr),
    ('nobs >= 4, chi + errrel', star & err01 & nob(4) & chi & errr),
    ('nobs >= 6, chi + errrel', star & err01 & nob(6) & chi & errr),
    ('nobs >= 3, chi < 2x, errrel < 1.5', star & err01 & nob(3)
     & np.logical_and.reduce([d[f'{f}_chi_rel'] < 2 for f in F])
     & np.logical_and.reduce([d[f'{f}_err_rel'] < 1.5 for f in F])),
    ('nobs >= 75 %, chi + errrel (previous)', star & err01 & nobs & chi & errr),
]
fig, axs = plt.subplots(2, 3, figsize=(15, 13), facecolor='white', sharex=True, sharey=True)
for ax, (name, k) in zip(axs.flat, variants):
    x = (d.f087_mag - d.f213_mag)[k]
    y = d.f213_mag[k]
    ax.scatter(x, y, s=0.3, c='black', alpha=0.3, lw=0, rasterized=True)
    ax.set_title(f'{name}\nN = {k.sum():,}', fontsize=9)
    ax.grid(alpha=0.3)
    print(f'{name}: {k.sum()}')
axs[0, 0].set_xlim(-2.5, 2.5)
axs[0, 0].set_ylim(24.5, 12.5)
for ax in axs[1]:
    ax.set_xlabel('F087 − F213 (AB)')
for ax in axs[:, 0]:
    ax.set_ylabel('F213 (AB)')
fig.suptitle('M13 (1055) SCA 2, CrowdPhot single exposures (data + dumo): per-star cuts relative to the magnitude trend', fontsize=10)
fig.tight_layout()
fig.savefig(out + '.png', dpi=130, facecolor='white')
