#!/usr/bin/env python
"""Where is the +10 px x offset of GDPS traces vs 1088 L2 coming from?

Per L2 file:
 (a) star position: model ref_pos_sca (undispersed, FPA->SCA) vs the L2 gWCS world_to_pixel
 (b) 2-D stack of the data at the predicted order-0 and order-1 reference points (chips of 121x121)
     -> 2-D offset of each order separately.
Usage: offset_2d.py L2.asdf "gaia*.ecsv (glob)" out.png [max_mag]
"""
import sys, warnings
import numpy as np, asdf
from astropy.table import Table
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import roman_gdps as g
l2, cat, out = sys.argv[1:4]; maxmag = float(sys.argv[4]) if len(sys.argv) > 4 else 17.5
f = asdf.open(l2); img = np.array(f['roman']['data'], float); wcs = f['roman']['meta']['wcs']
ptg = g.pointing_from_l2(l2); sca = ptg['sca']
from astropy.table import vstack, unique; import glob
c = unique(vstack([Table.read(p) for p in sorted(glob.glob(cat))]), keys='source_id'); c = c[c['phot_g_mean_mag'] < maxmag]
model = g.load_model(n_wl=200)
fx, fy = model.coords.calculate_fpa_pos(ra=np.array(c['ra'], float), dec=np.array(c['dec'], float),
    pointing_ra=ptg['ptg_ra'], pointing_dec=ptg['ptg_dec'], pointing_pa=ptg['ptg_pa'], va_scale_factor=ptg['va_scale'])
mx, my = model.coords.convert_fpa_to_sca(np.atleast_1d(fx), np.atleast_1d(fy), sca=sca)
wx, wy = wcs.world_to_pixel_values(np.array(c['ra'], float), np.array(c['dec'], float))
on = (wx > 50) & (wx < 4038) & (wy > 50) & (wy < 4038)
d = np.c_[mx - wx, my - wy][on]
print(f'SCA {sca}: model ref_pos_sca - gWCS pixel (0-based): dx={np.median(d[:,0]):+.2f} dy={np.median(d[:,1]):+.2f} '
      f'(rms {d[:,0].std():.2f},{d[:,1].std():.2f}, n={on.sum()})')
H = 40; res = {}
fig, axs = plt.subplots(1, 3, figsize=(12, 4))
for k, order in enumerate(['0', '1']):
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        tr = model.get_beam_trace(xref_fpa=np.atleast_1d(fx), yref_fpa=np.atleast_1d(fy), order=order)
    st = []; refs = []
    for t in tr:
        if int(t['sca']) != sca: continue
        x, y = (float(v) for v in np.ravel(t['ref_trace_sca'])[:2])
        if not (np.isfinite(x) and np.isfinite(y)): continue
        xi, yi = int(round(x)), int(round(y))
        if H < xi < 4087 - H and H < yi < 4087 - H:
            s = img[yi - H:yi + H + 1, xi - H:xi + H + 1]; s = s - np.nanmedian(s)
            st.append(np.nan_to_num(s)); refs.append((x, y))
    S = np.nanmedian(st, axis=0) if order == '1' else np.nanmean(np.clip(st, -50, 50), axis=0)
    yy, xx = np.unravel_index(np.argmax(S), S.shape)
    res[order] = (xx - H, yy - H, len(st))
    print(f'  order {order}: {len(st)} stamps, stacked peak at dx={xx-H:+d} dy={yy-H:+d} (relative to ref_trace_sca)')
    axs[k].imshow(S, origin='lower', extent=[-H - .5, H + .5, -H - .5, H + .5], cmap='gray_r',
                  vmin=np.percentile(S, 5), vmax=np.percentile(S, 99.8))
    axs[k].axvline(0, c='r', lw=.5); axs[k].axhline(0, c='r', lw=.5)
    axs[k].set_title(f'order {order} stack (n={len(st)}), peak ({xx-H:+d},{yy-H:+d})', fontfamily='serif')
    axs[k].set_xlabel('x - predicted [px]', fontfamily='serif')
axs[2].quiver(wx[on], wy[on], d[:, 0], d[:, 1], angles='xy', scale_units='xy', scale=0.02)
axs[2].set_title(f'model - gWCS undispersed pos, med ({np.median(d[:,0]):+.1f},{np.median(d[:,1]):+.1f})', fontfamily='serif', fontsize=9)
axs[2].set_aspect('equal'); axs[2].set_xlim(0, 4088); axs[2].set_ylim(0, 4088)
fig.suptitle(f'1088 grism SCA {sca}', fontfamily='serif'); fig.tight_layout(); fig.savefig(out, dpi=120)
