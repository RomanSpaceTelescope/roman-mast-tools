#!/usr/bin/env python
"""Standard grism product for one compact emission-line source, one SCA: direct-image thumbnail | rectified 2-D spectrum
with line ticks | 1-D order-1 spectrum with H/He line labels. Also writes the spectrum CSV and measured line centres.
Input: rect npz from smp20_rect.py (cutout along the GDPS order-1 trace, raw model, no shift).
Usage: smp20_product.py RECT.npz THUMB.npy OUTSTEM [hw=4]"""
import sys, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
plt.rcParams['font.family'] = 'serif'
# vacuum wavelengths [um]
LINES = [('Paδ', 1.00521), ('HeI', 1.08333), ('Paγ', 1.09411), ('HeI', 1.19700), ('HeI', 1.25300), ('Paβ', 1.28216), ('HeI', 1.29720),
         ('Br22', 1.5088), ('Br21', 1.5137), ('Br20', 1.5196), ('Br19', 1.5265), ('Br18', 1.5346), ('Br17', 1.5439), ('Br16', 1.5561),
         ('Br15', 1.5705), ('Br14', 1.5885), ('Br13', 1.6114), ('Br12', 1.6416), ('Br11', 1.6811), ('HeI', 1.70069), ('Br10', 1.7367),
         ('Brε', 1.8181), ('HeI', 1.8691), ('Paα', 1.87561)]
# isolated, strong enough to centroid
FIT = {'Paδ', 'Paβ', 'Br11', 'Br12', 'Br13', 'Br14', 'Br15', 'Br10', 'Brε'}
def gauss(x, a, mu, s, c0, c1): return a * np.exp(-0.5 * ((x - mu) / s) ** 2) + c0 + c1 * (x - mu)
def extract(d, hw):
    R = d['rect'].astype(float); x = np.arange(R.shape[1]) - R.shape[1] // 2
    prof = np.nanmedian(R - np.nanmedian(R, axis=1, keepdims=True), axis=0)
    k = np.nanargmax(np.where(np.abs(x) <= 8, prof, -9)); sel = np.abs(x - x[k]) <= 3; dx0 = np.sum(x[sel] * prof[sel]) / np.sum(prof[sel])
    c = int(round(dx0)); sb = (np.abs(x - c) > hw + 8) & (np.abs(x - c) <= hw + 20)
    sky = np.nanmedian(R[:, sb], axis=1); core = np.abs(x - c) <= hw
    D = R[:, core] - sky[:, None]                       # profile-weighted sum: flagged (NaN) pixels are filled from the
    prof2 = np.nanmedian(D, axis=0); W = np.clip(prof2, 0, None); W = W / W.sum()   # median cross-dispersion profile
    g = np.isfinite(D); num = np.nansum(np.where(g, D * W, 0), axis=1); den = np.sum(np.where(g, W ** 2, 0), axis=1)
    fl = num / np.where(den > 0, den, np.nan); fl[(g * W).sum(1) < 0.7] = np.nan   # keep rows with >= 70 % of the profile intact
    return x, dx0, c, sky, fl
def main():
    rect, thumb, stem = sys.argv[1:4]; hw = int(sys.argv[4]) if len(sys.argv) > 4 else 4
    d = np.load(rect, allow_pickle=True); wl = d['wl']; rows = d['rows']; sca = int(d['sca'])
    x, dx0, c, sky, fl = extract(d, hw)
    R2 = d['rect'] - np.nanmedian(d['rect'], axis=1, keepdims=True); sl = (x >= c - 14) & (x <= c + 14)
    # lines: centroids of the isolated ones
    res = []
    for nm, w0 in LINES:
        if nm not in FIT: continue
        m = (wl > w0 - 0.012) & (wl < w0 + 0.012) & np.isfinite(fl)
        if m.sum() < 15: continue
        try:
            p, cov = curve_fit(gauss, wl[m], fl[m], p0=[np.nanmax(fl[m]) - np.nanmedian(fl[m]), w0, 0.001, np.nanmedian(fl[m]), 0], maxfev=4000)
            e = np.sqrt(np.diag(cov))
            if p[0] > 0 and 0.0004 < abs(p[2]) < 0.006 and abs(p[1] - w0) < 0.01 and e[1] < 0.003: res.append((nm, w0, p[1], e[1], p[0], abs(p[2])))
        except Exception: pass
    with open(stem + '_lines.csv', 'w') as f:
        f.write('sca,line,lab_um,meas_um,err_um,amp,sigma_um,dx0_px\n')
        for r in res: f.write(f'{sca},{r[0]},{r[1]:.5f},{r[2]:.5f},{r[3]:.5f},{r[4]:.3f},{r[5]:.5f},{dx0:.2f}\n')
    with open(stem + '_spec.csv', 'w') as f:
        f.write('row,wavelength_um,flux_DN_s_per_row,sky\n')
        for a, b, cc, s in zip(rows, wl, fl, sky): f.write(f'{a},{b:.5f},{cc:.4f},{s:.4f}\n')
    th = np.load(thumb)
    fig = plt.figure(figsize=(13, 6.2)); gs = fig.add_gridspec(2, 2, width_ratios=[1, 6.5], height_ratios=[1, 2.4], hspace=0.08, wspace=0.03)
    a0 = fig.add_subplot(gs[0, 0]); a0.imshow(th, origin='lower', cmap='gray', vmin=np.percentile(th, 2), vmax=np.percentile(th, 99.7)); a0.set_xticks([]); a0.set_yticks([])
    a0.set_title('F158', fontsize=8)
    a1 = fig.add_subplot(gs[0, 1]); lo, hi = 0.98, 1.92
    vm = np.nanpercentile(R2[:, sl], 99.3)
    a1.imshow(np.arcsinh(np.clip(R2[:, sl].T, -0.05, None) / (0.05 * vm)), origin='lower', aspect='auto', cmap='Blues_r' if False else 'Blues', extent=[wl[0], wl[-1], -14.5, 14.5])
    for nm, w0 in LINES: a1.plot([w0, w0], [-14, -9], color='r', lw=0.8)
    a1.set_xlim(lo, hi); a1.set_xticks([]); a1.set_ylabel('x [px]', fontsize=8)
    a2 = fig.add_subplot(gs[1, 1]); ok = np.isfinite(fl)
    a2.plot(wl[ok], fl[ok], 'k', lw=0.9); a2.set_xlim(lo, hi)
    top = np.nanpercentile(fl, 97) * 1.5; a2.set_ylim(0, top)
    for nm, w0 in LINES:
        a2.plot([w0, w0], [top * 0.78, top * 0.9], color='r', lw=0.8); a2.text(w0, top * 0.74, nm, color='r', rotation=90, ha='center', va='top', fontsize=6.5)
    for r in res: a2.plot([r[2]], [r[4] + np.nanmedian(fl[(abs(wl - r[2]) < 0.012)])], 'o', mfc='none', mec='C1', ms=4) if False else a2.plot([r[2]], [np.interp(r[2], wl[ok], fl[ok])], 'o', mfc='none', mec='C1', ms=4)
    a2.set_xlabel('Wavelength [µm]'); a2.set_ylabel(f'Counts [DN/s] (±{hw} px box)')
    fig.suptitle(f'SMC SMP 20 (Gaia DR3 4691699098785371520), program 1014 grism, WFI{sca:02d}, raw GDPS model, x offset {dx0:+.1f} px', fontsize=10)
    fig.savefig(stem + '.png', dpi=130, bbox_inches='tight'); print(sca, 'dx0=%+.2f' % dx0, 'lines', len(res))
main()
