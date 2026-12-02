"""CAR140-style per-SCA histograms of star magnitude offsets (red = no flat,
black = with flat). usage: python resid_plot.py OUT_DIR FLATKEY [FILTERS]"""
import sys, os, glob, numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
out, key = sys.argv[1], sys.argv[2]
LABEL = {'own1008_heldout': '1008 own fit (held-out stars)', 'm1059': '1059 master flat',
         'd1006': '1006 default flat alone', 'k_d1006': 'zp table + 1006 default flat (as roman-mosaic)', 'k_only': 'zp table only'}
COLS = [[16, 17, 18], [13, 14, 15], [10, 11, 12], [1, 2, 3], [4, 5, 6], [7, 8, 9]]
YOFF = [0.0, 0.025, 0.05, 0.05, 0.025, 0.0]          # focal-plane stagger
files = sorted(glob.glob(os.path.join(out, 'resid_*.npz')))
if len(sys.argv) > 3:
    files = [f for f in files if f.split('_')[-1][:4] in sys.argv[3].split(',')]
bins = np.arange(-0.25, 0.2501, 0.005)
rs = lambda a: 1.4826 * np.median(np.abs(a - np.median(a)))
summary = []
for fn in files:
    filt = fn.split('_')[-1][:4]; d = np.load(fn)
    if key not in d:
        continue
    fig = plt.figure(figsize=(19, 14))
    fig.suptitle(f'Program 1008 {filt}: {LABEL[key]}', fontsize=22, y=0.985)
    w, h = 0.125, 0.225
    for c, col in enumerate(COLS):
        for r, s in enumerate(col):
            ax = fig.add_axes([0.07 + c * 0.152, 0.73 - r * 0.29 - YOFF[c], w, h])
            k = d['sca'] == s
            b, a = d['before'][k], d[key][k]
            b, a = b[np.isfinite(b)], a[np.isfinite(a)]
            ax.hist(-b, bins, histtype='step', color='red', lw=1.0)
            ax.hist(-a, bins, histtype='step', color='black', lw=1.0)
            ax.set_title(f'WFI{s:02d}', fontsize=14); ax.set_xlim(-0.25, 0.25)
            ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, p: f'{v/1e3:g}'))
            ax.minorticks_on()
            if len(a):
                ax.text(0.03, 0.95, f'σ {1e3*rs(b):.0f}→{1e3*rs(a):.0f}\nμ {1e3*np.median(b):+.0f}→{1e3*np.median(a):+.0f}',
                        transform=ax.transAxes, va='top', fontsize=8.5)
                summary.append((filt, s, len(a), 1e3*rs(b), 1e3*rs(a), 1e3*np.median(b), 1e3*np.median(a)))
    fig.text(0.02, 0.5, 'Number of measurements (x1000)', rotation=90, va='center', fontsize=18)
    fig.text(0.5, 0.005, 'Magnitude offset (detection − star mean;  red: no flat, black: with flat;  σ, μ in mmag)',
             ha='center', fontsize=16)
    p = os.path.join(out, f'hist_{key}_{filt}.png'); fig.savefig(p, dpi=90); plt.close(fig); print(p)
with open(os.path.join(out, f'summary_{key}.csv'), 'w') as fh:
    fh.write('filter,sca,n,rstd_before_mmag,rstd_after_mmag,med_before_mmag,med_after_mmag\n')
    for t in summary:
        fh.write('%s,%d,%d,%.2f,%.2f,%.2f,%.2f\n' % t)
