"""Ratio of the two DA WDs' Roman/CALSPEC count-rate ratios, WD1657+343 / WDFS1557+55, per SCA and filter.
The SCA zeropoint cancels; what is left is the colour/SED-dependent (and standard-to-standard) part."""
import sys, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
src, out = sys.argv[1], sys.argv[2]
col = sys.argv[3] if len(sys.argv) > 3 else 'dmag_model'
A = sys.argv[4] if len(sys.argv) > 4 else 'WD1657+343'
B = sys.argv[5] if len(sys.argv) > 5 else 'WDFS1557+55'
d = pd.read_csv(src)
d = d[(d.table != 'none') & (d.exp_start >= '2026-10-01')].dropna(subset=[col])
d = d[d[col].abs() < 0.6]
d['ratio'] = 10 ** (-0.4 * d[col])
g = d[d.standard.isin([A, B])].groupby(['filter', 'sca', 'standard']).ratio
st = pd.DataFrame({'med': g.median(), 'err': g.std() / np.sqrt(g.size()), 'n': g.size()}).unstack('standard')
st = st.dropna(subset=[('med', A), ('med', B)])
r = st['med'][A] / st['med'][B]
e = r * np.hypot(st['err'][A] / st['med'][A], st['err'][B] / st['med'][B])
t = pd.DataFrame({'ratio': r, 'err': e, 'n_a': st['n'][A], 'n_b': st['n'][B]}).reset_index()
t.to_csv(out.replace('.png', '.csv'), index=False)
filters = [f for f in ['F062', 'F087', 'F106', 'F129', 'F146', 'F158', 'F184', 'F213'] if f in set(t['filter'])]
fig, axes = plt.subplots(len(filters), 1, figsize=(12, 2.6 * len(filters)), sharex=True)
for ax, f in zip(np.atleast_1d(axes), filters):
    s = t[t['filter'] == f]
    m = np.median(s.ratio); rms = 1.4826 * np.median(np.abs(s.ratio - m))
    ax.errorbar(s.sca, s.ratio, yerr=s.err, fmt='o', color='#1a9a1a', ms=6, lw=1)
    ax.axhline(1, color='k', lw=0.8); ax.axhline(m, color='r', lw=1, ls='--')
    ax.text(0.01, 0.92, f'{f}: median {m:.4f}, robust rms {100 * rms:.2f} %', transform=ax.transAxes,
            fontweight='bold', va='top')
    ax.set_ylabel('ratio'); ax.grid(color='0.7', lw=0.6)
ax.set_xticks(range(1, 19)); ax.set_xlim(0.5, 18.5); ax.set_xlabel('WFI', fontweight='bold')
fig.suptitle(f'({A} Roman/CALSPEC) / ({B} Roman/CALSPEC), median of exposures per SCA [{col}]')
fig.tight_layout(rect=(0, 0, 1, 0.98)); fig.savefig(out, dpi=110); plt.close(fig)
# all filters on one panel
cmap = plt.get_cmap('turbo')
fig, ax = plt.subplots(figsize=(14, 5.5))
for k, f in enumerate(filters):
    s = t[t['filter'] == f]
    ax.errorbar(s.sca + (k - 2) * 0.1, s.ratio, yerr=s.err, fmt='o', ms=6, lw=1,
                color=cmap(0.05 + 0.9 * k / max(len(filters) - 1, 1)), label=f)
ax.axhline(1, color='k', lw=0.8); ax.grid(color='0.7', lw=0.6); ax.legend(ncol=len(filters))
ax.set_xticks(range(1, 19)); ax.set_xlim(0.5, 18.5); ax.set_xlabel('WFI', fontweight='bold')
ax.set_ylabel(f'{A} / {B}', fontweight='bold'); fig.tight_layout()
fig.savefig(out.replace('.png', '_all.png'), dpi=110)
print(t.groupby('filter').ratio.agg(['median', 'std', 'count']).round(4).to_string())
