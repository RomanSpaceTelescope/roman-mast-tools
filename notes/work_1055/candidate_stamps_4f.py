"""Four-filter drizzle stamps of the M13 SCA 2 candidates: one row per candidate, F087 | F146 | F158 | F213.

python notes/work_1055/candidate_stamps_4f.py CANDIDATES.csv CATALOG.csv OUT_PREFIX F087=DRZ.fits F146=DRZ.fits ...

CANDIDATES.csv: candidate_colors.py output (ra/dec, f*_mag, match_ok). Each stamp is scaled to the
candidate's own peak (within 0.1"); catalog sources circled, orange = the matched one. 11 rows per page.
"""
import sys
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

cand_path, cat_path, out = sys.argv[1:4]
drz = dict(a.split('=', 1) for a in sys.argv[4:])
FILTERS = [f for f in ('F087', 'F146', 'F158', 'F213') if f in drz]
HALF = 1.5   # arcsec
LAB = {224443, 355793, 473599, 481245, 521876, 582044, 586541}
PER_PAGE = 11

c = pd.read_csv(cand_path)
cat = pd.read_csv(cat_path, usecols=['roman_source_id', 'ra', 'dec'])
cat = cat[cat.ra.between(c.ra.min() - 0.01, c.ra.max() + 0.01) & cat.dec.between(c.dec.min() - 0.01, c.dec.max() + 0.01)]
imgs = {}
for f in FILTERS:
    h = fits.open(drz[f], memmap=True)
    w = WCS(h[0].header)
    sc = 3600 * np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix)))
    imgs[f] = (h[0].data, w, sc, w.all_world2pix(cat.ra, cat.dec, 0))

for page in range(int(np.ceil(len(c) / PER_PAGE))):
    rows = c.iloc[page * PER_PAGE:(page + 1) * PER_PAGE]
    fig, axes = plt.subplots(len(rows), len(FILTERS), figsize=(2.2 * len(FILTERS) + 1.6, 2.25 * len(rows)),
                             facecolor='white', squeeze=False)
    for i, (_, r) in enumerate(rows.iterrows()):
        for j, f in enumerate(FILTERS):
            ax = axes[i, j]
            data, w, sc, (cx, cy) = imgs[f]
            HW = int(round(HALF / sc))
            (xc,), (yc,) = w.all_world2pix([r.ra], [r.dec], 0)
            xi, yi = int(round(xc)), int(round(yc))
            ax.set_xticks([]); ax.set_yticks([])
            if not (HW <= xi < data.shape[1] - HW and HW <= yi < data.shape[0] - HW):
                ax.text(0.5, 0.5, 'off the image', ha='center', va='center', transform=ax.transAxes, fontsize=7)
                continue
            st = np.array(data[yi - HW:yi + HW + 1, xi - HW:xi + HW + 1], dtype=float)
            if not np.isfinite(st).any():
                ax.text(0.5, 0.5, 'no data', ha='center', va='center', transform=ax.transAxes, fontsize=7)
                continue
            lo = np.nanpercentile(st, 5)
            k = int(round(0.1 / sc))
            peak = np.nanmax(st[HW - k:HW + k + 1, HW - k:HW + k + 1]) - lo
            hi = lo + 2.5 * max(peak, 1e-6)
            img = np.arcsinh(np.clip((st - lo) / (hi - lo), 0, None) * 30) / np.arcsinh(30)
            ext = np.array([-HW - 0.5, HW + 0.5, -HW - 0.5, HW + 0.5]) * sc
            ax.imshow(img, origin='lower', cmap='gray_r', interpolation='nearest', extent=ext, vmin=0, vmax=1)
            near = (np.abs(cx - xc) < HW) & (np.abs(cy - yc) < HW)
            for ccx, ccy, sid in zip(cx[near], cy[near], cat.roman_source_id.values[near]):
                hit = sid == r.roman_source_id and bool(r.match_ok)
                ax.plot((ccx - xi) * sc, (ccy - yi) * sc, 'o', ms=7 if hit else 5, mfc='none',
                        mec='tab:orange' if hit else 'tab:cyan', mew=1.4 if hit else 0.6)
            ax.plot((xc - xi) * sc, (yc - yi) * sc, '+', color='tab:red', ms=13, mew=1.1)
            mag = r.get(f'{f.lower()}_mag', np.nan)
            ax.text(0.03, 0.03, f'{f} ' + (f'{mag:.2f}' if np.isfinite(mag) else '—'), transform=ax.transAxes,
                    fontsize=6.5, bbox=dict(fc='white', ec='none', alpha=0.7, pad=0.5))
            if i == 0:
                ax.set_title(f, fontsize=9)
        col = 'tab:blue' if r.star_id in LAB else 'tab:red'
        lab = 'eclipse/EB' if r.star_id in LAB else 'NEW'
        axes[i, 0].set_ylabel(f'{r.star_id}\n{lab}\nr={r.r_arcmin:.2f}′' + ('' if bool(r.match_ok) else '\nmatch?'),
                              fontsize=7.5, color=col, rotation=0, ha='right', va='center', labelpad=8)
    fig.suptitle('M13 SCA 2 candidates on the data + dumo drizzles (x4; 3″ boxes; + = DIA position, '
                 'circles = stack catalog, orange = matched)', fontsize=9)
    fig.tight_layout()
    fig.savefig(f'{out}_p{page + 1}.png', dpi=150, facecolor='white')
    plt.close(fig)
