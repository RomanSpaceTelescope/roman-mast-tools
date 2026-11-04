"""Map of the M13 SCA 2 variable candidates on the F146 stack, plus stamps.

python notes/work_1055/candidate_map.py STACK_SCA02.fits CANDIDATES.csv OUT_PREFIX
"""
import sys
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

img_path, cand_path, out = sys.argv[1:4]
h = fits.open(img_path)
im = h[0].data.astype(float)
w = WCS(h[0].header)
c = pd.read_csv(cand_path)
x, y = w.all_world2pix(c.ra, c.dec, 0)
c['x'], c['y'] = x, y
M13 = (250.4235, 36.4613)
mx, my = w.all_world2pix([M13[0]], [M13[1]], 0)
ECL = {'eclipse', 'eclipsing binary'}
LAB = {224443: 'eclipse', 355793: 'eclipse', 473599: 'eclipse', 481245: 'eclipse',
       521876: 'eclipse', 582044: 'eclipsing binary', 586541: 'eclipse'}
ecl = c.star_id.isin(LAB)


def stretch(a, lo_pct=5, hi_pct=99.7):
    lo, hi = np.nanpercentile(a, [lo_pct, hi_pct])
    return np.arcsinh(np.clip((a - lo) / (hi - lo), 0, None) * 30) / np.arcsinh(30)


# --- full SCA map
fig, ax = plt.subplots(figsize=(10, 10), facecolor='white')
ax.imshow(stretch(im[::2, ::2]), origin='lower', cmap='gray_r', extent=(0, im.shape[1], 0, im.shape[0]),
          interpolation='nearest', vmin=0, vmax=1)
ax.scatter(x[~ecl], y[~ecl], s=160, marker='o', facecolors='none', edgecolors='tab:red', lw=1.2, label='NEW')
ax.scatter(x[ecl], y[ecl], s=160, marker='s', facecolors='none', edgecolors='tab:blue', lw=1.2,
           label='eclipse / eclipsing binary')
for _, r in c.iterrows():
    ax.annotate(f'{r.star_id}', (r.x, r.y), xytext=(7, 5), textcoords='offset points', fontsize=7,
                color='tab:blue' if r.star_id in LAB else 'tab:red',
                bbox=dict(boxstyle='round,pad=0.1', fc='white', ec='none', alpha=0.7))
ax.plot(mx, my, '+', color='tab:green', ms=18, mew=2, label='M13 centre (Harris 2010)')
# 1' and 3' circles around the centre (0.11"/px)
for rad in (1, 3):
    ax.add_patch(plt.Circle((mx[0], my[0]), rad * 60 / 0.11, fill=False, ls='--', color='tab:green', lw=0.8))
    ax.text(mx[0] + rad * 60 / 0.11 * 0.71, my[0] + rad * 60 / 0.11 * 0.71, f"{rad}′", color='tab:green', fontsize=9)
# compass: north and east from the WCS
cx0, cy0 = 3700, 300
for dra, ddec, lab in ((0, 30 / 3600, 'N'), (30 / 3600 / np.cos(np.radians(M13[1])), 0, 'E')):
    ra0, dec0 = w.all_pix2world([cx0], [cy0], 0)
    x1, y1 = w.all_world2pix(ra0 + dra, dec0 + ddec, 0)
    ax.annotate('', (x1[0], y1[0]), (cx0, cy0), arrowprops=dict(arrowstyle='->', color='k'))
    ax.text(x1[0], y1[0], lab, fontsize=10)
ax.set_xlim(0, im.shape[1]); ax.set_ylim(0, im.shape[0])
ax.set_xlabel('x (SCA 2 pixel, 0.11″)'); ax.set_ylabel('y (SCA 2 pixel)')
ax.legend(loc='upper left', fontsize=8, framealpha=0.9)
ax.set_title('M13, WFI SCA 2, F146 stack (8 exposures): variable candidates', fontsize=11)
fig.tight_layout()
fig.savefig(out + '_map.png', dpi=150, facecolor='white')
fig.savefig(out + '_map.pdf', facecolor='white')

# --- stamps: 3" (27 px) half-width
HW = 14
n = len(c)
ncol = 6
nrow = int(np.ceil(n / ncol))
fig, axes = plt.subplots(nrow, ncol, figsize=(2.1 * ncol, 2.3 * nrow), facecolor='white')
for ax in axes.flat:
    ax.axis('off')
for ax, (_, r) in zip(axes.flat, c.iterrows()):
    xi, yi = int(round(r.x)), int(round(r.y))
    st = im[max(0, yi - HW):yi + HW + 1, max(0, xi - HW):xi + HW + 1]
    if st.size == 0:
        continue
    ax.imshow(stretch(st, 1, 99.8), origin='lower', cmap='gray_r', interpolation='nearest',
              extent=(xi - HW - 0.5 - xi, xi + HW + 0.5 - xi, yi - HW - 0.5 - yi, yi + HW + 0.5 - yi))
    ax.plot(r.x - xi, r.y - yi, '+', color='tab:red', ms=12, mew=1.2)
    col = 'tab:blue' if r.star_id in LAB else 'tab:red'
    good = isinstance(r.get('match_ok'), (bool, np.bool_)) and r.match_ok
    ax.set_title(f'{r.star_id}  F146 {r.f146_lc_mag:.2f}', fontsize=7.5, color=col)
    ax.text(0.03, 0.03, f'r = {r.r_arcmin:.2f}′' + ('' if good else '  match?'), transform=ax.transAxes,
            fontsize=6.5, color='k', bbox=dict(fc='white', ec='none', alpha=0.7, pad=0.5))
fig.suptitle('Candidates on the F146 stack (3″ boxes; + = light-curve position)', fontsize=10)
fig.tight_layout()
fig.savefig(out + '_stamps.png', dpi=150, facecolor='white')
