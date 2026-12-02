"""Pass 27, all filters: star-mode CRNL per filter (one LED each) and the panel (c) residual shape.

usage: python allfilt_p27.py <allfilt run dir> <F106 hybrid dumo run dir> <out.png>
"""
import sys, glob, json
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt

run, run106, out = sys.argv[1:4]
PIV = {'F062': .620, 'F087': .869, 'F106': 1.060, 'F129': 1.293, 'F146': 1.464, 'F158': 1.577, 'F184': 1.842}
COL = dict(zip(PIV, plt.cm.turbo(np.linspace(.05, .95, len(PIV)))))
a = pd.read_csv(f'{run}/lolo_summary.csv'); b = pd.read_csv(f'{run106}/lolo_summary.csv')
d = pd.concat([a, b]); d = d[(d.method == 'star') & d.level.astype(str).isin(['0', '1', '2']) & (d.image == 'dumo')]
d.to_csv(out.replace('.png', '_per_sca.csv'), index=False)

fig, (ax, bx) = plt.subplots(1, 2, figsize=(15, 5.6), gridspec_kw=dict(width_ratios=[1, 1.15]))
rng = np.random.default_rng(1)
for (f, c), q in d.groupby(['filter', 'counts']):
    x = PIV[f] + (0 if f != 'F106' else {300: -.025, 600: 0, 1200: .025}[int(c)])
    mk = 'o' if int(c) in (300, 700) else ('s' if c == 600 else '^')
    ax.scatter(x + rng.normal(0, .006, len(q)), q.crnl_pct_4p4dex, s=9, color=COL[f], alpha=.35)
    m = q.crnl_pct_4p4dex.median(); e = 1.4826 * (q.crnl_pct_4p4dex - m).abs().median() / np.sqrt(len(q))
    led = int(q.led.iloc[0])
    ax.errorbar(x, m, e, fmt=mk, color=COL[f], ms=9, mec='k', capsize=3, zorder=5)
    ax.annotate(f'LED {led}\n{int(c)}', (x, m), xytext=(7, -4), textcoords='offset points', fontsize=7)
ax.axhline(0, c='k', lw=.6)
ax.set_xticks(list(PIV.values())); ax.set_xticklabels([f'{k}\n{v:.2f} µm' for k, v in PIV.items()], fontsize=8)
ax.set_ylabel('star CRNL (% per 4.4 dex), dumo, r = 3 px'); ax.set_ylim(-5, 3)
ax.set_title('pass 27 (one field, 145 s): star CRNL per filter / LED\n'
             'dots = SCAs, big = median ± robust error of median; o = level 300 (F184: 700), □ 600, △ 1200 (F106 only)\n'
             'F106 uses the hybrid pedestal, the others their own polynomial', fontsize=9.5, loc='left')

e = np.geomspace(3, 2500, 16); xc = np.sqrt(e[:-1] * e[1:])
fits = [(f, 0) for f in sorted(glob.glob(f'{run}/*/sca_*/dumo/fit.json'))] + \
       [(f, 1) for f in sorted(glob.glob(f'{run106}/*f106/sca_*/dumo/fit.json'))]
cur = {}
for fj, is106 in fits:
    js = json.load(open(fj)); s = pd.read_csv(fj.rsplit('/', 1)[0] + '/stars.csv'); s = s[s['kept_joint' if 'kept_joint' in s else 'kept'] == 1]
    filt = fj.split('/')[-4].split('_')[-1].upper()
    for i, l in enumerate(js['levels']):
        if is106 and l['counts'] != 300:
            continue
        t = s[s.level == i]; r = 100 * (t.delta_sum - t.model_sum) / t.pedestal_sum
        r = r - np.median(r[t.flux_off < t.flux_off.quantile(1 / 3)])
        cur.setdefault(filt, []).append(pd.DataFrame({'F': t.flux_off.values, 'r': r.values}))
rows = []
for f in PIV:
    if f not in cur:
        continue
    g = pd.concat(cur[f])
    m = [g.r[(g.F >= lo) & (g.F < hi)].median() if ((g.F >= lo) & (g.F < hi)).sum() >= 30 else np.nan for lo, hi in zip(e[:-1], e[1:])]
    rows += [dict(filter=f, F=x, resid=v) for x, v in zip(xc, m)]
    bx.plot(xc, m, 'o-', color=COL[f], lw=2.4 if f == 'F106' else 1.6, ms=4,
            label=f'{f} (LED {int(d[d["filter"] == f].led.iloc[0])}{", level 300" if f == "F106" else ""})')
pd.DataFrame(rows).to_csv(out.replace('.png', '_resid.csv'), index=False)
bx.axhline(0, c='k', lw=.6); bx.set_xscale('log'); bx.set_ylim(-.15, .25); bx.legend(fontsize=8, ncol=2, loc='upper left')
bx.set_xlabel('lamp-off aperture flux F (DN/s, r = 3 px)'); bx.set_ylabel('(Δ − CRNL model) / ΣP, %  (median of 18 SCAs)')
bx.set_title('residual after each filter\'s own power-law fit (as panel (c));\n'
             'each SCA set to 0 on its faintest third of stars', fontsize=9.5, loc='left')
fig.tight_layout(); fig.savefig(out, dpi=130, bbox_inches='tight'); print(out)
print(d.groupby('filter').crnl_pct_4p4dex.median().round(2))
