"""Focal-plane mosaic of a roman-psf-grating run with per-SCA wavelength
calibration: λ = r / k_SCA (k from wavecal.py's line fit, else the run's k),
grey = that SCA's own throughput half-max band, halo-outlier exposures
dropped (> 2x off the SCA median), A and B on their own y scales, focal plane
mirrored in x (--flip-x) so SCA 18 is on the left.

usage: python replot_mosaic.py RUN_DIR WAVECAL_CSV OUT.png [--filter F087] [--no-flip-x]
"""
import sys, os, argparse, warnings
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import roman_psf_grating as g
from roman_ice import throughput

warnings.simplefilter('ignore')
ap = argparse.ArgumentParser()
ap.add_argument('run'); ap.add_argument('wavecal'); ap.add_argument('out')
ap.add_argument('--filter', default='F087'); ap.add_argument('--no-flip-x', action='store_true')
ap.add_argument('--spec-dir', default=None, help='roman-grating-spec folder: plot its optimal-extraction '
                'traces (median of the kept exposures x arms) instead of the run strip means')
a = ap.parse_args()
F = a.filter
d = g.load_npz(os.path.join(a.run, f'spectra_{F}.npz'))
rows = pd.DataFrame(d['rows'])
keep = np.ones(len(rows), bool)
for s, gr in rows.groupby('sca'):
    hm = gr.halo.median()
    keep[gr.index[(gr.halo > 2 * hm) | (gr.halo < hm / 2)]] = False
dropped = rows[~keep][['label', 'sca', 'halo']]
d2 = {**d, 'flux': d['flux'][keep], 'err': d['err'][keep], 'rows': [rw for rw, k in zip(d['rows'], keep) if k]}
c = g.prepare(d2)
wc = pd.read_csv(a.wavecal)
dis = pd.read_csv(os.path.join(a.run, 'grating_dispersion.csv'))
k_run = {f: float(dis[(dis.feature == f) & (dis['filter'] == 'all')].k_px_per_um.iloc[0]) for f in 'AB'}
k_sca = {(int(r.sca), r.feature): float(r.k_lines) for _, r in wc.iterrows()}

from roman_phot import _WFI_SCA_LAYOUT
size, fill = 40.88, 0.80
sgn = 1 if a.no_flip_x else -1
xs = [sgn * v[0] for v in _WFI_SCA_LAYOUT.values()]; ys = [v[1] for v in _WFI_SCA_LAYOUT.values()]
x0, x1 = min(xs) - size / 2, max(xs) + size / 2
y0, y1 = min(ys) - size / 2, max(ys) + size / 2
L, R, B, T = 0.035, 0.985, 0.05, 0.89
fig = plt.figure(figsize=(22, 13.5))
sx, sy = (R - L) / (x1 - x0), (T - B) / (y1 - y0)
nb = g._nbin(F)
COL = g.FEATURE_COLORS
XL = (0.70, 1.05)
for sca, (cx, cy, _) in _WFI_SCA_LAYOUT.items():
    w, h = size * fill * sx, size * fill * sy
    ax = fig.add_axes((L + (sgn * cx - x0) * sx - w / 2, B + (cy - y0) * sy - h / 2, w, h))
    m = np.flatnonzero(c['sca'] == sca)
    lt, tt = throughput(F, sca)
    hm = np.flatnonzero(tt >= 0.5 * tt.max())
    ax.axvspan(lt[hm[0]], lt[hm[-1]], color='0.9', zorder=0)
    ax.set_xlim(*XL); ax.tick_params(labelsize=7)
    if m.size == 0:
        ax.set_title(f'SCA {sca:02d}', fontsize=9, color='0.5')
        ax.set_yticks([]); ax.text(0.5, 0.5, 'no star', transform=ax.transAxes, ha='center', color='0.5')
        continue
    axb = ax.twinx()
    spec = os.path.join(a.spec_dir, f'grating_spec_{F}_sca{sca:02d}_traces.npz') if a.spec_dir else None
    if spec and os.path.exists(spec):
        z = np.load(spec)
        okl = np.array([lb not in set(dropped.label) for lb in z['labels']])
        n_used = int(okl.sum())
    else:
        z = None
    titles = []
    per_star = {f: g.star_feature(c, f) for f in 'AB'}
    for feat, axx in (('A', ax), ('B', axb)):
        k = k_sca.get((sca, feat), k_run[feat])
        lam = c['r'] / k
        if z is not None:
            lam = z['r'] / k
            tr = np.concatenate([z[x][okl] for x in ('A1', 'A2', 'B1', 'B2') if x.startswith(feat)])
            mean = np.nanmedian(tr, axis=0)
            err = 1.25 * 1.4826 * np.nanmedian(np.abs(tr - mean), axis=0) / np.sqrt(np.isfinite(tr).sum(0).clip(1))
            for t1 in tr:
                axx.plot(g._bin(lam, 3 * nb), g._bin(t1, 3 * nb), lw=0.4, alpha=0.25, color=COL[feat])
        else:
            mean, err, _, n = g.mean_profile(c, feat, sca)
            for i in m:
                axx.plot(g._bin(lam, 3 * nb), g._bin(per_star[feat][i], 3 * nb), lw=0.4, alpha=0.25, color=COL[feat])
        x, mb, eb = g._binned(lam, mean, err, nb)
        axx.fill_between(x, mb - eb, mb + eb, color=COL[feat], alpha=0.3, lw=0)
        axx.plot(x, mb, lw=1.5, color=COL[feat])
        inb = (x > XL[0]) & (x < XL[1]) & np.isfinite(mb)
        top = np.nanpercentile(mb[inb], 99.5) if inb.any() else 1
        bot = min(0, np.nanpercentile(mb[inb], 0.5))
        axx.set_ylim(bot - 0.08 * (top - bot), top * 1.15)
        axx.tick_params(axis='y', labelsize=7, colors=COL[feat])
        titles.append(f'k$_{feat}$ {k:.1f}' + ('' if (sca, feat) in k_sca else ' (run)'))
    ax.axhline(0, color='0.6', lw=0.5)
    ax.set_title(f'SCA {sca:02d} ({n_used if z is not None else m.size} exp)  ' + ', '.join(titles), fontsize=9)
from matplotlib.lines import Line2D
hand = [Line2D([], [], color=COL['A'], lw=1.5, label='A (left axis)'),
        Line2D([], [], color=COL['B'], lw=1.5, label='B (right axis)'),
        Line2D([], [], color='0.4', lw=0.5, label='single exposures')]
fig.legend(handles=hand, loc='upper right', fontsize=9, ncol=3, frameon=False)
drop = '; '.join(f'{r.label[13:19]} SCA{int(r.sca):02d}' for _, r in dropped.iterrows())
fig.suptitle(f'1028 {F} 11 UMi: grating spectra per SCA ({"optimal extraction, median of exposures x arms" if a.spec_dir else "run strip means"}), λ = r / k$_{{SCA}}$ (k from the absorption-line fit, px/µm); '
             f'grey = the SCA\'s throughput half-max band; y: flux per radial px / halo\n'
             f'focal plane {"as seen from the front (x mirrored)" if sgn < 0 else "roman_phot layout"}; '
             f'dropped (halo > 2x off): {drop or "none"}', x=0.03, ha='left', fontsize=11)
fig.savefig(a.out, dpi=110)
print('wrote', a.out, 'dropped', drop)
