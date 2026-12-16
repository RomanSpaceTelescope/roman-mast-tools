#!/usr/bin/env python
"""Example stars showing how the raw GDPS model registers on 1091 grism data (Update 6 of the GDPS note).
Per star (one row): (a) order-1 trace (dispersion horizontal) with the model trace and the model rows of the
reference band edges; (b) order-0 stamp with the model position; (c, d) boxcar profile across the blue / red edge
vs the model row of the reference edge wavelength (global medians Lb, Lr from calib_summary_o1.py).
Usage: registration_examples.py STARS_CSV GAIA_DIR L2_DIR OUT.png SOURCE_ID [SOURCE_ID ...]
"""
import sys, warnings, numpy as np, pandas as pd, asdf; warnings.filterwarnings('ignore')
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'serif'
from astropy.table import Table
import roman_gdps as g
st, gdir, l2dir, out = sys.argv[1:5]; ids = [int(v) for v in sys.argv[5:]]
S = pd.read_csv(st); Lb, Lr = S.lam_blue.median(), S.lam_red.median()
model = g.load_model(n_wl=1100)
fig, axs = plt.subplots(len(ids), 4, figsize=(18, 3.6 * len(ids)), gridspec_kw=dict(width_ratios=[3.2, 1, 1.3, 1.3]))
for k, sid in enumerate(ids):
    r = S[S.source_id == sid].iloc[0]; e = r.exp; l2 = f'{l2dir}/{r.file}'
    with asdf.open(l2) as f:
        img = np.array(f['roman']['data'], float); yr = f['roman']['meta']['exposure']['start_time'].jyear
    ptg = g.pointing_from_l2(l2)
    c = Table.read(f'{gdir}/{e}_gaia.ecsv'); c = c[c['source_id'] == sid][0]; dt = yr - c['ref_epoch']
    dec = c['dec'] + np.nan_to_num(c['pmdec']) * dt / 3.6e6; ra = c['ra'] + np.nan_to_num(c['pmra']) * dt / 3.6e6 / np.cos(np.radians(dec))
    fx, fy = model.coords.calculate_fpa_pos(ra=np.array([ra]), dec=np.array([dec]), pointing_ra=ptg['ptg_ra'], pointing_dec=ptg['ptg_dec'],
                                            pointing_pa=ptg['ptg_pa'], va_scale_factor=ptg['va_scale'])
    t1 = model.get_beam_trace(xref_fpa=np.atleast_1d(fx), yref_fpa=np.atleast_1d(fy), order='1')[0]
    t0 = model.get_beam_trace(xref_fpa=np.atleast_1d(fx), yref_fpa=np.atleast_1d(fy), order='0')[0]
    wl = np.asarray(model.wl_grid); ty, tx = np.ravel(t1['trace_sca_y']), np.ravel(t1['trace_sca_x']); o = np.argsort(ty); ty, tx, tw = ty[o], tx[o], wl[o]
    yb, yr_ = np.interp(Lb, tw, ty), np.interp(Lr, tw, ty)                 # model rows of the reference edges
    # (a) trace strip, transposed: detector row along x-axis
    y0, y1 = int(min(yb, yr_)) - 60, int(max(yb, yr_)) + 60; xm = int(round(np.median(tx[(ty > y0) & (ty < y1)])))
    y0, y1 = max(y0, 0), min(y1, 4087); strip = img[y0:y1, xm - 25:xm + 26].T
    lo, hi = np.nanpercentile(strip, [5, 99.7]); a = axs[k, 0]
    a.imshow(strip, origin='lower', aspect='auto', cmap='gray_r', vmin=lo, vmax=hi, extent=[y0, y1, xm - 25.5, xm + 25.5])
    a.plot(ty, tx, 'r-', lw=.8, label='model order 1 (raw)')
    for yy, lab in ((yb, f'model row of λ={Lb*1e3:.0f} nm'), (yr_, f'model row of λ={Lr*1e3:.0f} nm')): a.axvline(yy, color='c', lw=1, ls='--')
    a.axvline(yb + r.dyb, color='orange', lw=1); a.axvline(yr_ + r.dyr, color='orange', lw=1, label='measured half-max edges')
    a.set_xlim(y0, y1); a.set_ylim(xm - 25, xm + 25); a.set_xlabel('detector row y [px]'); a.set_ylabel('x [px]')
    a.set_title(f'SCA {int(r.sca)}  Gaia {sid}  G={r.G:.1f}: order 1 (x offset {r.dx1:+.1f} px; edges {r.dyb:+.1f} / {r.dyr:+.1f} px, stretch {r.st:+.1f})', fontsize=9)
    if k == 0: a.legend(fontsize=7, loc='upper right')
    # (b) order 0
    x0, y0_ = (float(v) for v in np.ravel(t0['ref_trace_sca'])[:2]); H = 25; xi, yi = int(round(x0)), int(round(y0_)); a = axs[k, 1]
    s = img[yi - H:yi + H + 1, xi - H:xi + H + 1]; lo, hi = np.nanpercentile(s, [5, 99.8])
    a.imshow(s, origin='lower', cmap='gray_r', vmin=lo, vmax=hi, extent=[xi - H - .5, xi + H + .5, yi - H - .5, yi + H + .5])
    a.plot(x0, y0_, 'r+', ms=14, mew=2, label='model'); a.plot(x0 + r.dx0, y0_ + r.dy0, 'x', color='orange', ms=10, mew=2, label='measured')
    a.set_title(f'order 0: ({r.dx0:+.1f}, {r.dy0:+.1f}) px', fontsize=9); a.set_xlabel('x [px]'); a.set_ylabel('y [px]')
    if k == 0: a.legend(fontsize=7)
    # (c, d) edge profiles
    rows = np.arange(y0, y1); xc = np.interp(rows, ty, tx) + r.dx1
    F = np.array([np.nansum(img[rr, int(round(x)) - 6:int(round(x)) + 7]) - 13 * np.nanmedian(np.r_[img[rr, int(round(x)) - 18:int(round(x)) - 9], img[rr, int(round(x)) + 10:int(round(x)) + 19]]) for rr, x in zip(rows, xc)])
    lam = np.interp(rows, ty, tw)
    for j, (yy, dy, L, name, win) in enumerate(((yb, r.dyb, Lb, 'blue', (1.05, 1.15)), (yr_, r.dyr, Lr, 'red', (1.78, 1.86)))):
        a = axs[k, 2 + j]; ref = np.nanmedian(F[(lam > win[0]) & (lam < win[1])]); m = abs(rows - yy) < 40
        a.plot(rows[m] - yy, F[m] / ref, 'k.-', ms=3, lw=.6); a.axhline(.5, color='gray', lw=.5)
        a.axvline(0, color='c', ls='--', label=f'model row of {L*1e3:.0f} nm'); a.axvline(dy, color='orange', label=f'measured {dy:+.1f} px')
        a.set_xlabel('row − model edge row [px]'); a.set_ylabel('flux / band level'); a.set_title(f'{name} edge', fontsize=9); a.legend(fontsize=7)
fig.suptitle('Raw GDPS model on 1091 grism exposure (no shift): order 1 lands across the dispersion; order 0 is ~(+3, +16) px off; '
             'the band edges move with SCA (stretch)', fontsize=11)
fig.tight_layout(); fig.savefig(out, dpi=110); print('wrote', out)
