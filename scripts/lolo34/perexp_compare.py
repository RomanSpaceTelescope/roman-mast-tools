"""Per-exposure star-mode CRNL (one lamp-on exposure per level vs both lamp-off), pass 27 and pass 34, dumo.
Runs: <root>/lolo27_perexp_e{1,2}, <root>/lolo34_perexp_e{1,2} (inventories keep lamp-on exposure 1 or 2 of each
pointing), plus the standard 2-exposure runs for reference.
Scatter budget per level (CRNL in % per 4.4 dex, per-level star fit):
  exposure : (e1 − e2)/√2, same visit and pointing          -> within-visit repeatability
  pointing : pass 34, spread of the 3 pointing means minus the exposure part
  pass     : pass 27 − pass 34 (mean of pointings), per SCA
  formal   : median fit error of one exposure
usage: python perexp_compare.py ROOT OUTDIR"""
import json, glob, sys, os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
root, out = sys.argv[1:3]; os.makedirs(out, exist_ok=True)
rows = []
for passn, base in ((27, 'lolo27'), (34, 'lolo34')):
    for e in (1, 2):
        for f in glob.glob(f'{root}/{base}_perexp_e{e}/*/sca_*/dumo/fit.json'):
            d = json.load(open(f)); s = d['set']; pt = int(s[-1]) if s[-3:-1] == '_p' else 1
            for l in d['levels']:
                st = l.get('star') or {}
                if 'crnl_pct_4p4dex' not in st: continue
                rows.append(dict(passn=passn, pointing=pt, exp=e, sca=d['sca'], counts=l['counts'],
                                 crnl=st['crnl_pct_4p4dex'], err=st['crnl_pct_4p4dex_err'], k=st['k']))
D = pd.DataFrame(rows); D.to_csv(f'{out}/perexp_crnl.csv', index=False)
print(D.groupby(['passn', 'pointing', 'exp', 'counts']).crnl.agg(['median', 'count']).round(2).unstack('counts').to_string())
B = []
for c in sorted(D.counts.unique()):
    q = D[D.counts == c]
    w = q.pivot_table(index=['passn', 'pointing', 'sca'], columns='exp', values='crnl').dropna()
    dexp = (w[1] - w[2]) / np.sqrt(2)
    rec = {'counts': c, 'formal_err': q.err.median(), 'n_pairs': len(w)}
    for pn in (27, 34):
        x = dexp.xs(pn, level='passn') if pn in dexp.index.get_level_values(0) else pd.Series(dtype=float)
        rec[f'exposure_rms_p{pn}'] = 1.4826 * np.median(np.abs(x - np.median(x))) if len(x) else np.nan
    m = w.mean(1)
    if 34 in m.index.get_level_values(0):
        m34 = m.xs(34, level='passn').unstack('pointing')
        sp = m34.std(1)                         # spread of the 3 pointing means per SCA
        rec['pointing_rms_p34'] = float(np.sqrt(max(np.median(sp) ** 2 - rec['exposure_rms_p34'] ** 2 / 2, 0)))
        if 27 in m.index.get_level_values(0):
            m27 = m.xs(27, level='passn').xs(1, level='pointing')
            diff = (m27 - m34.mean(1)).dropna()
            rec['pass27_minus_34_median'] = diff.median(); rec['pass_rms'] = diff.std()
            rec['r_pass27_vs_34'] = np.corrcoef(m27.loc[diff.index], m34.mean(1).loc[diff.index])[0, 1]
    B.append(rec)
B = pd.DataFrame(B); B.to_csv(f'{out}/scatter_budget.csv', index=False); print(B.round(3).to_string())

# figure: every exposure's CRNL per SCA, grouped by level / pass / pointing / exposure
LV = sorted(D.counts.unique())
fig, axs = plt.subplots(len(LV), 1, figsize=(16, 3.2 * len(LV)), sharex=True)
mk = {(27, 1): 'o', (34, 1): 's', (34, 2): '^', (34, 3): 'D'}
for ax, c in zip(axs, LV):
    q = D[D.counts == c]
    for (pn, pt), g in q.groupby(['passn', 'pointing']):
        for e, col in ((1, '#c0392b'), (2, '#2471a3')):
            h = g[g.exp == e]
            off = {27: -.3, 34: -.15 + .1 * (pt - 1)}[pn] + (.03 if e == 2 else 0)
            ax.errorbar(h.sca + off, h.crnl, h.err, fmt=mk[(pn, pt)], ms=4, c=col, mfc='none' if pn == 34 else col,
                        elinewidth=.6, label=f'pass {pn}' + (f' p{pt}' if pn == 34 else '') + f' exp {e}')
    ax.axhline(0, c='k', lw=.5); ax.set_ylabel(f'LED {c}\nCRNL (% / 4.4 dex)')
    b = B[B.counts == c].iloc[0]
    ax.set_title(f"LED {c}: formal ±{b.formal_err:.2f}; exposure-to-exposure rms p27 {b.exposure_rms_p27:.2f}, "
                 f"p34 {b.get('exposure_rms_p34', np.nan):.2f}; pointing rms {b.get('pointing_rms_p34', np.nan):.2f}; "
                 f"pass 27 − 34: median {b.get('pass27_minus_34_median', np.nan):+.2f}, rms {b.get('pass_rms', np.nan):.2f}", fontsize=9)
    lo, hi = np.nanpercentile(q.crnl, [1, 99]); ax.set_ylim(lo - 1, hi + 1)
axs[0].legend(fontsize=7, ncol=8, loc='upper left'); axs[-1].set_xticks(range(1, 19)); axs[-1].set_xlabel('SCA')
fig.suptitle('Star-mode CRNL fitted per lamp-on exposure (dumo, 3 px aperture): red = exposure 1, blue = exposure 2')
fig.tight_layout(); fig.savefig(f'{out}/perexp_crnl.png', dpi=110); plt.close(fig)

# budget bar chart
fig, ax = plt.subplots(figsize=(9, 4.8)); x = np.arange(len(B)); wd = .16
for i, (col, lab) in enumerate([('formal_err', 'formal fit error'), ('exposure_rms_p27', 'exposure-to-exposure, pass 27'),
                                ('exposure_rms_p34', 'exposure-to-exposure, pass 34'), ('pointing_rms_p34', 'pointing-to-pointing, pass 34'),
                                ('pass_rms', 'pass 27 vs 34 (per SCA rms)')]):
    if col in B: ax.bar(x + (i - 2) * wd, B[col], wd, label=lab)
ax.set_xticks(x); ax.set_xticklabels([f'LED {c}' for c in B.counts]); ax.set_ylabel('CRNL scatter (% per 4.4 dex)')
ax.set_title('Where the CRNL error comes from'); ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(f'{out}/scatter_budget.png', dpi=120)
