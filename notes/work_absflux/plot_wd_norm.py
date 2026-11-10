"""White dwarfs only: Roman/CALSPEC ratio per SCA divided by that SCA's median over the WDs, F062 and F213."""
import sys, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
src, out = sys.argv[1], sys.argv[2]
col = sys.argv[3] if len(sys.argv) > 3 else 'dmag_model'
filters = sys.argv[4].split(',') if len(sys.argv) > 4 else ['F062', 'F213']
colors = {'WD1657+343': '#1a9a1a', 'WDFS1557+55': '#17b5b5', 'WD1057+719': '#e08000', 'WDFS0458-56': '#3060e0'}
for x in (sys.argv[5].split(',') if len(sys.argv) > 5 else []):
    colors.pop(x)
d = pd.read_csv(src)
d = d[(d.table != 'none') & (d.exp_start >= '2026-10-01')].dropna(subset=[col])
d = d[(d[col].abs() < 0.6) & d.standard.isin(colors)]
d['ratio'] = 10 ** (-0.4 * d[col])
import os
by_visit = os.environ.get('BY_VISIT') == '1'          # one point per visit (its back-to-back dithers), not pooled over days
d['visit'] = d.exp_label.str.split('_').str[0]
d['day'] = d.exp_start.str[:10]
# observing session per standard: visits separated by > 12 h start a new one (a session can cross midnight UTC)
_t = pd.to_datetime(d.exp_start)
for _name, _i in d.groupby('standard').groups.items():
    _s = _t[_i].sort_values()
    _sess = (_s.diff() > pd.Timedelta(hours=12)).cumsum()
    _first = _s.groupby(_sess).transform('min').dt.strftime('%Y-%m-%d')
    d.loc[_s.index, 'day'] = _first
keys = ['filter', 'sca', 'standard'] + (['visit'] if by_visit else [])
g = d.groupby(keys).ratio
t = pd.DataFrame({'med': g.median(), 'err': g.std() / np.sqrt(g.size()), 'n': g.size()}).reset_index()
if by_visit:
    t['day'] = t.visit.map(d.groupby('visit').day.first())
t['sca_med'] = t.groupby(['filter', 'sca']).med.transform('median')
t['n_std'] = t.groupby(['filter', 'sca']).med.transform('size')
ref = os.environ.get('REF')                        # e.g. WD1657+343@2026-10-28: divide each SCA by that star+session
if ref:
    rs, rd = ref.split('@')
    r = t[(t.standard == rs) & (t.day == rd)].groupby(['filter', 'sca']).med.median()
    t['sca_med'] = [r.get((f, k), np.nan) for f, k in zip(t['filter'], t.sca)]
t['norm'] = t.med / t.sca_med; t['norm_err'] = t.err / t.sca_med
t.to_csv(out.replace('.png', '.csv'), index=False)
fig, axes = plt.subplots(len(filters), 1, figsize=(13, 4.5 * len(filters)), sharex=True)
for ax, f in zip(np.atleast_1d(axes), filters):
    s = t[t['filter'] == f]
    for k, (name, c) in enumerate(colors.items()):
        q = s[s.standard == name]
        if len(q) and by_visit:
            for j, (v, qv) in enumerate(q.groupby('day')):
                ax.errorbar(qv.sca + (k - 1.5) * 0.12 + j * 0.05, qv.norm, yerr=qv.norm_err, fmt='os^'[j % 3], color=c,
                            ms=7, lw=1, mfc=c if j == 0 else 'none', label=f'{name} {v} ({len(qv)} SCAs, median {qv.norm.median():.4f})')
        elif len(q):
            rms = 100 * 1.4826 * np.median(np.abs(q.norm[q.n_std > 1] - 1))
            ax.errorbar(q.sca + (k - 1.5) * 0.08, q.norm, yerr=q.norm_err, fmt='o', color=c, ms=7, lw=1,
                        label=f'{name} (median {q.norm.median():.4f}, rms {rms:.2f} %)')
    ax.axhline(1, color='k', lw=0.8); ax.grid(color='0.7', lw=0.6); ax.legend(fontsize=9, loc='upper right')
    ax.set_ylabel(f'{f}: ratio / ' + (os.environ['REF'] if os.environ.get('REF') else 'SCA median over WDs'), fontweight='bold')
    ax.text(0.01, 0.95, f, transform=ax.transAxes, fontweight='bold', fontsize=14, va='top')
ax.set_xticks(range(1, 19)); ax.set_xlim(0.5, 18.5); ax.set_xlabel('WFI', fontweight='bold')
fig.suptitle(f'White dwarfs, Roman/CALSPEC normalized per SCA to ' + (os.environ.get('REF') or 'the median over WDs') + f' [{col}]')
fig.tight_layout(rect=(0, 0, 1, 0.98)); fig.savefig(out, dpi=110)
print(t[t['filter'].isin(filters)].groupby(['filter', 'standard']).agg(n_sca=('sca', 'size'), norm=('norm', 'median')).round(4).to_string())
