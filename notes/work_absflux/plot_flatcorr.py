"""Standards count-rate ratio per WFI SCA, before and after multiplying by each SCA's CRDS flat median (undoes the flat's per-SCA level).
corrected dmag = dmag − 2.5 log10(flat median[filter, SCA])  (L2 = raw / flat: a flat level f makes the SCA read 2.5 log f faint)
python -I notes/work_absflux/plot_flatcorr.py DETECTIONS_CSV FLAT_DIR OUT_PREFIX [COL=dmag_model] [FILTERS=all]"""
import glob, os, sys
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
src, fdir, out = sys.argv[1:4]
col = sys.argv[4] if len(sys.argv) > 4 else 'dmag_model'
want = sys.argv[5].split(',') if len(sys.argv) > 5 and sys.argv[5] != 'all' else None
d = pd.read_csv(src)
d = d[(d.table != 'none') & (d.exp_start >= '2026-10-01')].dropna(subset=[col])
d = d[d[col].abs() < 0.6]
fl = pd.concat([pd.read_csv(p).assign(filter=os.path.basename(p)[-8:-4])
                for p in sorted(glob.glob(os.path.join(fdir, 'flat_vs_gain_F*.csv')))])
d = d.merge(fl[['filter', 'sca', 'flat_median', 'flat']], on=['filter', 'sca'], how='left')
d['r_before'] = 10 ** (-0.4 * d[col])
d['r_after'] = 10 ** (-0.4 * (d[col] - 2.5 * np.log10(d.flat_median)))
colors = {'WD1657+343': '#1a9a1a', 'WDFS1557+55': '#17b5b5', 'SNAP-2': '#e000e0', 'NGC2506-G31': 'k',
          'WD1057+719': '#e08000', 'WDFS0458-56': '#3060e0'}
filters = [f for f in ['F062', 'F087', 'F106', 'F129', 'F146', 'F158', 'F184', 'F213'] if f in set(d['filter'])
           and (want is None or f in want)]


def stats(g, c):
    m = g.groupby('sca')[c].median()       # per-SCA median over standards and detections
    return m, np.std(2.5 * np.log10(m)) * 1e3, m.median()


def panel(ax, g, c, title):
    for name, cc in colors.items():
        s = g[g.standard == name].groupby('sca')[c].median()
        if len(s):
            ax.plot(s.index, s, 'o', color=cc, ms=6, label=name)
    m, rms, med = stats(g, c)
    ax.plot(m.index, m, '_', color='r', ms=16, mew=2, label='SCA median')
    ax.axhline(med, color='r', lw=0.8, ls='--')
    ax.text(0.01, 0.95, f'{title}   SCA-to-SCA rms {rms:.0f} mmag, median ratio {med:.3f}',
            transform=ax.transAxes, fontweight='bold', fontsize=11, va='top')
    ax.grid(color='0.7', lw=0.6); ax.set_xticks(range(1, 19)); ax.set_xlim(0.7, 18.3)
    return rms


rows = []
for f in filters:                               # one before/after figure per filter
    g = d[d['filter'] == f]
    fig, axs = plt.subplots(2, 1, figsize=(12, 9), sharex=True, sharey=True)
    a = panel(axs[0], g, 'r_before', f'{f} as delivered')
    b = panel(axs[1], g, 'r_after', f'{f} × CRDS flat median per SCA')
    axs[0].set_ylim(0.85, 1.45)
    for ax in axs: ax.set_ylabel('Count Rate ratio (Roman / CALSPEC)', fontweight='bold')
    axs[1].set_xlabel('WFI', fontweight='bold')
    ax2 = axs[1].twinx(); ax2.plot(fl[fl['filter'] == f].sca, fl[fl['filter'] == f].flat_median, 's', mfc='none',
                                   color='0.5', ms=5); ax2.set_ylabel('CRDS flat median (grey squares)', color='0.4')
    axs[0].legend(loc='upper right', ncol=4, fontsize=8)
    fig.tight_layout(); fig.savefig(f'{out}_{f}.png', dpi=110); plt.close(fig)
    rows.append(dict(filter=f, n_det=len(g), rms_before_mmag=round(a, 1), rms_after_mmag=round(b, 1),
                     median_before=round(stats(g, 'r_before')[2], 4), median_after=round(stats(g, 'r_after')[2], 4)))
    print(rows[-1], flush=True)

if len(filters) > 1:                            # all filters: before | after
    fig, axs = plt.subplots(len(filters), 2, figsize=(22, 3.6 * len(filters)), sharex=True, sharey=True)
    for i, f in enumerate(filters):
        g = d[d['filter'] == f]
        panel(axs[i, 0], g, 'r_before', f'{f} as delivered')
        panel(axs[i, 1], g, 'r_after', f'{f} × flat median')
        axs[i, 0].set_ylabel('Count Rate ratio', fontweight='bold')
    axs[0, 0].set_ylim(0.85, 1.45)
    for ax in axs[-1]: ax.set_xlabel('WFI', fontweight='bold')
    axs[0, 0].legend(loc='upper right', ncol=4, fontsize=8)
    fig.tight_layout(); fig.savefig(f'{out}_grid.png', dpi=80); plt.close(fig)
    pd.DataFrame(rows).to_csv(f'{out}_summary.csv', index=False)
    d.to_csv(f'{out}_detections.csv', index=False)
