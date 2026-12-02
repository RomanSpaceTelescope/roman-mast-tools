"""Persistence test for panel (c): LED 300 (visit 015) follows LED 600 (014). If the dip is decaying
persistence from 014, the two LED 300 exposures differ: (on2 − on1)/ΣP vs F should mirror the residual.
Plots residual (Δ − model)/ΣP and null (on2 − on1)/ΣP, both re-centred on the faint third, per level.
usage: python panel_c_persistence.py RUN OUTPNG [dumo|data]"""
import json, glob, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
run, out = sys.argv[1:3]; sub = 'dumo/' if (sys.argv[3:] or ['dumo'])[0] == 'dumo' else ''
R = []
for f in glob.glob(f'{run}/*f106/sca_*/{sub}fit.json'):
    d = json.load(open(f)); s = pd.read_csv(f.rsplit('/', 1)[0] + '/stars.csv'); s = s[s.kept_joint == 1].copy()
    s['counts'] = s.level.map({i: l['counts'] for i, l in enumerate(d['levels'])})
    for (lv,), g in s.groupby(['level']):
        fa = g.flux_off < g.flux_off.quantile(1/3)
        r = 100 * (g.delta_sum - g.model_sum) / g.pedestal_sum; n = 100 * g.null_sum / g.pedestal_sum
        R.append(pd.DataFrame({'F': g.flux_off, 'c': g.counts, 'res': r - r[fa].median(), 'null': n - n[fa].median()}))
S = pd.concat(R); e = np.geomspace(3, 2500, 16); xc = np.sqrt(e[:-1] * e[1:])
fig, axs = plt.subplots(1, 3, figsize=(17, 5), sharey=True)
order = {600: 'after LED 60 (dimmer)', 300: 'after LED 600 (BRIGHTER)', 1200: 'after LED 300 (dimmer)'}
for ax, c in zip(axs, [600, 300, 1200]):
    g = S[S.c == c]
    for col, fmt, lab in [('res', 'ko-', 'Δ − CRNL model (panel c)'), ('null', 'rs-', 'on2 − on1 (same level)'), ]:
        m = [g[col][(g.F >= a) & (g.F < b)].median() for a, b in zip(e[:-1], e[1:])]
        er = [1.858 * (v - v.median()).abs().median() / np.sqrt(len(v)) for v in (g[col][(g.F >= a) & (g.F < b)] for a, b in zip(e[:-1], e[1:]))]
        ax.errorbar(xc, m, er, fmt=fmt, ms=4, label=lab); print(c, col, np.round(m, 3).tolist())
    ax.axhline(0, c='k', lw=.5); ax.set_xscale('log'); ax.set_xlabel('lamp-off aperture flux F (DN/s)')
    ax.set_title(f'LED {c}: taken {order[c]}'); ax.legend(fontsize=9)
axs[0].set_ylabel('% of aperture pedestal ΣP (faint third = 0)'); axs[0].set_ylim(-.2, .2)
fig.suptitle('Persistence test: does the residual go with the lamp level that came just before?'); fig.tight_layout(); fig.savefig(out, dpi=120)
