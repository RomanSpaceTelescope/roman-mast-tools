#!/usr/bin/env python
"""Summarise calib_measure.py CSVs (1091): how good is the GDPS model + L2 pointing?

1. order 0 (pointing + geometry): per exposure, fit dx0, dy0 = affine(fx, fy) to all SCAs (3-sigma clipped:
   order-0 blobs are often blended with other stars' spectra). Constant = pointing error; linear terms = rotation/scale
   error; residual rms per SCA = model geometry error that a pointing fix cannot remove.
2. order 1 vs order 0 (x): dx1 - dx0 per star, which the pointing cancels out of -> the order-1 x origin per SCA.
3. wavelength: band-edge wavelengths with the exposure's fitted y offset undone (lam - dy * dlam/drow) -> per-SCA
   wavelength zero point; spread across stars/exposures = wavelength-calibration repeatability.
Usage: calib_summary.py MEAS_DIR OUT_STEM
"""
import sys, glob, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'serif'
D, stem = sys.argv[1:3]
d = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(f'{D}/*.csv')) if open(f).read(10)], ignore_index=True)
d['exp'] = d.file.str.slice(1, 25)
mad = lambda v: 1.4826 * np.nanmedian(np.abs(v - np.nanmedian(v)))
fit_rows, d['rx0'], d['ry0'], d['dy_fit'], d['dx_fit'] = [], np.nan, np.nan, np.nan, np.nan
for e, s in d.groupby('exp'):
    m = s.dropna(subset=['dx0', 'dy0'])
    keep = (abs(m.dx0 - m.dx0.median()) < 6) & (abs(m.dy0 - m.dy0.median()) < 6)
    for it in range(5):
        A = np.c_[np.ones(keep.sum()), m.fx[keep] * 3600 / 0.11, m.fy[keep] * 3600 / 0.11]   # field px
        cx, *_ = np.linalg.lstsq(A, m.dx0[keep], rcond=None); cy, *_ = np.linalg.lstsq(A, m.dy0[keep], rcond=None)
        Af = np.c_[np.ones(len(m)), m.fx * 3600 / 0.11, m.fy * 3600 / 0.11]
        rx, ry = m.dx0 - Af @ cx, m.dy0 - Af @ cy
        sx, sy = mad(rx[keep]), mad(ry[keep]); keep = (abs(rx) < 3 * sx + 0.3) & (abs(ry) < 3 * sy + 0.3)
    d.loc[m.index, 'rx0'] = np.where(keep, rx, np.nan); d.loc[m.index, 'ry0'] = np.where(keep, ry, np.nan)
    As = np.c_[np.ones(len(s)), s.fx * 3600 / 0.11, s.fy * 3600 / 0.11]
    d.loc[s.index, 'dx_fit'] = As @ cx; d.loc[s.index, 'dy_fit'] = As @ cy
    fit_rows.append(dict(exp=e, n=int(keep.sum()), n_sca=m[keep].sca.nunique(), shift_x=cx[0], shift_y=cy[0],
                         dxdX_ppm=cx[1] * 1e6, dxdY_ppm=cx[2] * 1e6, dydX_ppm=cy[1] * 1e6, dydY_ppm=cy[2] * 1e6,
                         rms_x=sx, rms_y=sy))
fit = pd.DataFrame(fit_rows)
d['d10'] = d.dx1 - d.dx0
d['d10'] = np.where(np.isfinite(d.rx0), d.d10, np.nan)          # only stars whose order 0 is clean
d['dx1r'] = d.dx1 - d.dx_fit                                   # order-1 x after the pointing fit
for b in ('blue', 'red'):
    d[f'lamc_{b}'] = d[f'lam_{b}'] - d.dy_fit * d[f'dlam_drow_{b}']
per = d.groupby('sca').agg(n0=('rx0', 'count'), rms_rx0=('rx0', mad), rms_ry0=('ry0', mad), med_rx0=('rx0', 'median'),
                           med_ry0=('ry0', 'median'), n1=('dx1r', 'count'), med_dx1r=('dx1r', 'median'), sig_dx1r=('dx1r', mad),
                           trace_rms=('dx1_rms', 'median'), slope=('dx1_slope', 'median'),
                           nb=('lamc_blue', 'count'), blue=('lamc_blue', 'median'), sblue=('lamc_blue', mad),
                           nr=('lamc_red', 'count'), red=('lamc_red', 'median'), sred=('lamc_red', mad))
pd.set_option('display.width', 250)
print('== per exposure: order-0 focal-plane fit (shift px; linear terms in px per 1e6 px = ppm; clipped rms px)'); print(fit.round(2).to_string(index=False))
print('\n== per SCA (all exposures)'); print(per.round(4).to_string())
print('\n== global: rx0 rms %.2f px, ry0 rms %.2f px | order-1 x after fit: median %+.2f, spread %.2f px, along-trace rms %.3f px'
      % (mad(d.rx0), mad(d.ry0), d.dx1r.median(), mad(d.dx1r), d.dx1_rms.median()))
for b in ('blue', 'red'):
    print('   %s edge: %.4f um, star spread %.4f um, SCA-median spread %.4f um (raw, no y fix: %.4f, spread %.4f)'
          % (b, d[f'lamc_{b}'].median(), mad(d[f'lamc_{b}']), per[b].std(), d[f'lam_{b}'].median(), mad(d[f'lam_{b}'])))
fit.to_csv(stem + '_exposures.csv', index=False); per.to_csv(stem + '_scas.csv'); d.to_csv(stem + '_stars.csv', index=False)
# ---- money plot
fig, ax = plt.subplots(2, 3, figsize=(16, 10))
a = ax[0, 0]
for e, s in d.groupby('exp'):
    a.scatter(s.dx0, s.dy0, s=6, alpha=.5, label=e)
a.set_xlim(-15, 15); a.set_ylim(-10, 30); a.set_xlabel('order-0 dx [px]'); a.set_ylabel('order-0 dy [px]'); a.legend(fontsize=7)
a.set_title('(a) order-0 offset per star (raw model)')
a = ax[0, 1]; k = np.isfinite(d.rx0)
q = a.quiver(d.fx[k] * 3600 / 0.11, d.fy[k] * 3600 / 0.11, d.rx0[k], d.ry0[k], angles='xy', scale_units='xy', scale=1 / 3000, width=.004)
a.quiverkey(q, .85, 1.03, 2, '2 px', labelpos='E'); a.set_aspect('equal'); a.set_xlabel('field x [px]'); a.set_ylabel('field y [px]')
for sc, s in d[k].groupby('sca'): a.text(s.fx.median() * 3600 / .11, s.fy.median() * 3600 / .11, str(sc), color='r', fontsize=9)
a.set_title('(b) order-0 residual after per-exposure affine (×3000)')
a = ax[0, 2]; x = per.index.values
a.errorbar(x - .15, per.med_rx0, per.rms_rx0, fmt='o', label='order 0 x'); a.errorbar(x + .15, per.med_ry0, per.rms_ry0, fmt='s', label='order 0 y')
a.errorbar(x, per.med_dx1r, per.sig_dx1r, fmt='^', label='order 1 x'); a.axhline(0, color='k', lw=.5)
a.set_xticks(x); a.set_xlabel('SCA'); a.set_ylabel('residual [px] (median ± star spread)'); a.legend(fontsize=8)
a.set_title('(c) per-SCA position residuals after pointing fit')
for j, b in enumerate(('blue', 'red')):
    a = ax[1, j]
    for e, s in d.groupby('exp'): a.plot(s.sca + np.random.uniform(-.25, .25, len(s)), s[f'lamc_{b}'] * 1e3, '.', ms=4, alpha=.6)
    a.errorbar(x, per[b] * 1e3, per['s' + b] * 1e3, fmt='ko', ms=5)
    md = d[f'lamc_{b}'].median() * 1e3; a.set_ylim(md - 15, md + 15); a.axhline(md, color='k', lw=.5)
    a.set_xticks(x); a.set_xlabel('SCA'); a.set_ylabel(f'{b} half-max edge [nm]'); a.set_title(f'({"de"[j]}) {b} band edge, pointing y undone')
a = ax[1, 2]; a.hist(d.dx1_rms.dropna(), bins=40, range=(0, .3)); a.set_xlabel('order-1 x rms about a line along the trace [px]')
a.set_title('(f) trace shape residual per star'); a.set_ylabel('stars')
fig.suptitle('GDPS optical model vs 1091 grism data (5 exposures × 18 SCAs, Gaia G < 17.5)'); fig.tight_layout(); fig.savefig(stem + '.png', dpi=110)
print('wrote', stem + '.png')
