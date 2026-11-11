"""Candidate stamps from the F146 720-exposure drizzle (x4, 0.0275"/px) of M13 SCA 2.

python notes/work_1055/candidate_stamps_drz.py DRIZZLE_SCA02.fits CANDIDATES.csv CATALOG.csv OUT.png [HALF_ARCSEC]

Each stamp is scaled to the candidate's own peak (within 0.1"), so faint ones next to bright
neighbours stay visible; catalog sources are circled (filled = the matched one).
"""
import sys
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

img_path, cand_path, cat_path, out = sys.argv[1:5]
half = float(sys.argv[5]) if len(sys.argv) > 5 else 1.5
h = fits.open(img_path, memmap=True)
w = WCS(h[0].header)
scale = 3600 * np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix)))
HW = int(round(half / scale))
c = pd.read_csv(cand_path)
x, y = w.all_world2pix(c.ra, c.dec, 0)
cat = pd.read_csv(cat_path, usecols=['roman_source_id', 'ra', 'dec', 'f146_mag'])
box = (cat.ra.between(c.ra.min() - 0.01, c.ra.max() + 0.01) & cat.dec.between(c.dec.min() - 0.01, c.dec.max() + 0.01))
cat = cat[box]
cx_all, cy_all = w.all_world2pix(cat.ra, cat.dec, 0)
LAB = {224443, 355793, 473599, 481245, 521876, 582044, 586541}
ncol = 6
nrow = int(np.ceil(len(c) / ncol))
fig, axes = plt.subplots(nrow, ncol, figsize=(2.3 * ncol, 2.5 * nrow), facecolor='white')
for ax in axes.flat:
    ax.axis('off')
data = h[0].data
for ax, (_, r), xc, yc in zip(axes.flat, c.iterrows(), x, y):
    xi, yi = int(round(xc)), int(round(yc))
    st = np.array(data[max(0, yi - HW):yi + HW + 1, max(0, xi - HW):xi + HW + 1], dtype=float)
    if st.size == 0 or not np.isfinite(st).any():
        continue
    lo = np.nanpercentile(st, 5)
    k = int(round(0.1 / scale)); j0, i0 = yi - max(0, yi - HW), xi - max(0, xi - HW)
    peak = np.nanmax(st[max(0, j0 - k):j0 + k + 1, max(0, i0 - k):i0 + k + 1]) - lo
    hi = lo + 2.5 * max(peak, 1e-6)
    img = np.arcsinh(np.clip((st - lo) / (hi - lo), 0, None) * 30) / np.arcsinh(30)
    ext = np.array([-HW - 0.5, HW + 0.5, -HW - 0.5, HW + 0.5]) * scale
    ax.imshow(img, origin='lower', cmap='gray_r', interpolation='nearest', extent=ext, vmin=0, vmax=1)
    near = (np.abs(cx_all - xc) < HW) & (np.abs(cy_all - yc) < HW)
    for ccx, ccy, sid in zip(cx_all[near], cy_all[near], cat.roman_source_id.values[near]):
        matched = sid == r.roman_source_id and bool(r.match_ok)
        ax.plot((ccx - xi) * scale, (ccy - yi) * scale, 'o', ms=7 if matched else 5, mfc='none',
                mec='tab:orange' if matched else 'tab:cyan', mew=1.4 if matched else 0.6)
    ax.plot((xc - xi) * scale, (yc - yi) * scale, '+', color='tab:red', ms=14, mew=1.2)
    ax.axis('on'); ax.set_xticks([]); ax.set_yticks([])
    ax.set_title(f'{r.star_id}  F146 {r.f146_lc_mag:.2f}', fontsize=7.5,
                 color='tab:blue' if r.star_id in LAB else 'tab:red')
    tag = '' if bool(r.match_ok) else '  match?'
    ax.text(0.03, 0.03, f"r = {r.r_arcmin:.2f}'{tag}", transform=ax.transAxes, fontsize=6.5,
            bbox=dict(fc='white', ec='none', alpha=0.7, pad=0.5))
    # 0.5" scale bar
    ax.plot([HW * scale - 0.65, HW * scale - 0.15], [-HW * scale + 0.2] * 2, color='tab:green', lw=2)
fig.suptitle(f'Candidates on the F146 drizzle (720 exposures, x4, {scale:.4f}"/px; '
             f'{2 * half:.0f}" boxes, green bar 0.5"; + = light-curve position, circles = catalog sources, orange = matched; stretch to each candidate\'s peak)', fontsize=9.5)
fig.tight_layout()
fig.savefig(out, dpi=170, facecolor='white')
print('scale', scale, 'half-width px', HW)
