#!/usr/bin/env python
"""GDPS model vs 1091 data with the pointing ANCHORED ON THE ORDER-1 TRACE (not order 0).

Per star (from calib_measure.py CSVs):
  x anchor  ax = dx1                                    cross-dispersion centroid of order 1 vs the model [px]
  edge rows dyb = (lam_blue - Lb)/g_b, dyr = (lam_red - Lr)/g_r     row offset of each band edge [px]
            (g = model dlam/drow, signed; Lb, Lr = global median edge wavelengths, see below)
  y anchor  ay = (dyb + dyr)/2      midpoint of the two edges: a dispersion-scale error cancels to first order
  stretch   st = dyr - dyb          trace length error [px]: dispersion scale (or edge position) per SCA
Per exposure: affine (ax, ay) = shift + linear(field x, y), 3-sigma clipped -> pointing.
Then per SCA: order-1 x / y-mid residuals, stretch, and order 0 relative to the order-1 fit (model's 0-vs-1 placement).
Absolute y: no reference gives the true edge wavelengths (absflux curves stop at 1003/1907 nm, inside the edges), so
Lb, Lr are the medians over all stars: y shifts are absolute up to one constant common to all exposures.
Usage: calib_summary_o1.py MEAS_DIR OUT_STEM
"""
import sys, glob, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'serif'
D, stem = sys.argv[1:3]
d = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(f'{D}/*.csv')) if open(f).read(10)], ignore_index=True)
d['exp'] = d.file.str.slice(1, 25); d['X'] = d.fx * 3600 / 0.11; d['Y'] = d.fy * 3600 / 0.11
mad = lambda v: 1.4826 * np.nanmedian(np.abs(np.asarray(v) - np.nanmedian(v)))
Lb, Lr = d.lam_blue.median(), d.lam_red.median()
d['dyb'] = (d.lam_blue - Lb) / d.dlam_drow_blue; d['dyr'] = (d.lam_red - Lr) / d.dlam_drow_red
d['ax'] = d.dx1; d['ay'] = (d.dyb + d.dyr) / 2; d['st'] = d.dyr - d.dyb
fits = []
for c in ('fx_x', 'fx_y', 'r1x', 'r1y', 'r0x', 'r0y'): d[c] = np.nan
for e, s in d.groupby('exp'):
    m = s.dropna(subset=['ax', 'ay']); keep = (abs(m.ax - m.ax.median()) < 5) & (abs(m.ay - m.ay.median()) < 8)
    for it in range(5):
        A = np.c_[np.ones(keep.sum()), m.X[keep], m.Y[keep]]
        cx, *_ = np.linalg.lstsq(A, m.ax[keep], rcond=None); cy, *_ = np.linalg.lstsq(A, m.ay[keep], rcond=None)
        Af = np.c_[np.ones(len(m)), m.X, m.Y]; rx, ry = m.ax - Af @ cx, m.ay - Af @ cy
        sx, sy = mad(rx[keep]), mad(ry[keep]); keep = (abs(rx) < 3 * sx + .2) & (abs(ry) < 3 * sy + .3)
    As = np.c_[np.ones(len(s)), s.X, s.Y]; d.loc[s.index, 'fx_x'] = As @ cx; d.loc[s.index, 'fx_y'] = As @ cy
    d.loc[m.index, 'r1x'] = np.where(keep, rx, np.nan); d.loc[m.index, 'r1y'] = np.where(keep, ry, np.nan)
    fits.append(dict(exp=e, n=int(keep.sum()), shift_x=cx[0], shift_y=cy[0], dxdX_ppm=cx[1] * 1e6, dxdY_ppm=cx[2] * 1e6,
                     dydX_ppm=cy[1] * 1e6, dydY_ppm=cy[2] * 1e6, rms_x=sx, rms_y=sy))
fit = pd.DataFrame(fits)
# order 0 relative to the order-1-anchored pointing (clip blends)
d['o0x'] = d.dx0 - d.fx_x; d['o0y'] = d.dy0 - d.fx_y
ok0 = (abs(d.o0x - d.o0x.median()) < 4) & (abs(d.o0y - d.o0y.median()) < 4)
d.loc[ok0, 'r0x'] = d.o0x[ok0]; d.loc[ok0, 'r0y'] = d.o0y[ok0]
d['st_ok'] = np.where(abs(d.st - d.st.median()) < 25, d.st, np.nan)
per = d.groupby('sca').agg(n1=('r1x', 'count'), r1x=('r1x', 'median'), s1x=('r1x', mad), r1y=('r1y', 'median'), s1y=('r1y', mad),
                           n_st=('st_ok', 'count'), stretch=('st_ok', 'median'), s_st=('st_ok', mad),
                           n0=('r0x', 'count'), o0x=('r0x', 'median'), s0x=('r0x', mad), o0y=('r0y', 'median'), s0y=('r0y', mad),
                           X=('X', 'median'), Y=('Y', 'median'))
L = (Lr - Lb) / np.nanmedian(np.abs(d.dlam_drow_red)); per['stretch_pct'] = per.stretch / L * 100
pd.set_option('display.width', 250)
print(f'reference edges (global medians): blue {Lb*1e3:.1f} nm, red {Lr*1e3:.1f} nm; trace length blue->red {L:.0f} px')
print('== per exposure: order-1-anchored pointing (px; linear terms ppm; clipped rms px)'); print(fit.round(2).to_string(index=False))
print('\n== per SCA'); print(per.drop(columns=['X', 'Y']).round(3).to_string())
print('\n== global: order-1 x rms %.2f px, y-mid rms %.2f px; stretch spread over SCAs %.2f px; order 0 vs order-1 fit: x %+.2f (SCA spread %.2f), y %+.2f (SCA spread %.2f) px'
      % (mad(d.r1x), mad(d.r1y), per.stretch.std(), d.r0x.median(), per.o0x.std(), d.r0y.median(), per.o0y.std()))
fit.to_csv(stem + '_exposures.csv', index=False); per.to_csv(stem + '_scas.csv'); d.to_csv(stem + '_stars.csv', index=False)
# ---------------- figure
fig, ax = plt.subplots(2, 3, figsize=(16, 10)); x = per.index.values
a = ax[0, 0]
for e, s in d.groupby('exp'): a.scatter(s.ax, s.ay, s=5, alpha=.5, label=e)
a.set_xlim(-6, 6); a.set_ylim(-25, 25); a.set_xlabel('order-1 x offset [px]'); a.set_ylabel('order-1 edge-midpoint y offset [px]')
a.legend(fontsize=7); a.set_title('(a) order-1 anchors per star (raw model)')
a = ax[0, 1]
a.errorbar(x - .15, per.r1x, per.s1x, fmt='o', label='order 1 x'); a.errorbar(x + .15, per.r1y, per.s1y, fmt='s', label='order 1 y (edge midpoint)')
a.axhline(0, color='k', lw=.5); a.set_xticks(x); a.set_xlabel('SCA'); a.set_ylabel('residual after pointing fit [px]'); a.legend(fontsize=8)
a.set_title('(b) order-1 residuals per SCA (median ± star spread)')
a = ax[0, 2]
a.errorbar(x - .15, per.o0x, per.s0x, fmt='o', label='order 0 x'); a.errorbar(x + .15, per.o0y, per.s0y, fmt='s', label='order 0 y')
a.axhline(0, color='k', lw=.5); a.set_xticks(x); a.set_xlabel('SCA'); a.set_ylabel('order 0 − order-1-anchored model [px]'); a.legend(fontsize=8)
a.set_title('(c) order 0 relative to order 1, per SCA')
a = ax[1, 0]
a.errorbar(x, per.stretch, per.s_st, fmt='ko'); a.axhline(0, color='k', lw=.5); a.set_xticks(x); a.set_xlabel('SCA')
a.set_ylabel('red − blue edge row offset [px]'); a2 = a.secondary_yaxis('right', functions=(lambda v: v / L * 100, lambda p: p * L / 100))
a2.set_ylabel('dispersion-scale error [%]'); a.set_title('(d) trace-length (stretch) error per SCA')
for j, (col, lab) in enumerate((('r1y', '(e) order-1 y-mid residual [px]'), ('stretch', '(f) stretch [px]'))):
    a = ax[1, 1 + j]; v = per[col]; lim = np.nanmax(abs(v))
    sc = a.scatter(per.X, per.Y, c=v, s=700, marker='s', cmap='RdBu_r', vmin=-lim, vmax=lim)
    for k, r in per.iterrows(): a.text(r.X, r.Y, f'{k}\n{r[col]:+.1f}', ha='center', va='center', fontsize=8)
    plt.colorbar(sc, ax=a); a.set_aspect('equal'); a.set_xlabel('field x [px]'); a.set_ylabel('field y [px]'); a.set_title(lab + ', focal plane')
    a.set_xlim(-20000, 20000); a.set_ylim(-14000, 14000)
fig.suptitle('GDPS model vs 1091 grism, pointing anchored on the order-1 trace (x centroid + band-edge midpoint)')
fig.tight_layout(); fig.savefig(stem + '.png', dpi=110); print('wrote', stem + '.png')
