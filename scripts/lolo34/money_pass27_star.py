"""Star-mode money plot, pass 27 F106 (hybrid pedestal): (a) focal plane of joint CRNL in % / 4.4 dex,
(b) CRNL per SCA vs pass 34, (c) median aperture residual of all stars (18 SCAs) vs lamp-off flux,
per lamp level, each (SCA, level) re-centred to 0 on its faintest third of stars.
usage: python scripts/lolo34/money_pass27_star.py RUN27 RUN34 OUT_PNG [data|dumo]
(RUN34: pass 34 run folder; its 3 pointings are combined per SCA, errors inflated by their chi2)"""
import json, glob, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import matplotlib.patches as mp
from matplotlib.colors import Normalize
sys.path.insert(0, '.')
from roman_phot import _WFI_SCA_LAYOUT
run, run34, out = sys.argv[1:4]
img = sys.argv[4] if len(sys.argv) > 4 else 'data'
sub = 'dumo/' if img == 'dumo' else ''
c44 = lambda a: 100 * (10 ** (4.4 * (a - 1)) - 1)
fits = {}
for f in glob.glob(f'{run}/*f106/sca_*/{sub}fit.json'):
    d = json.load(open(f)); fits[d['sca']] = (d, f.rsplit('/', 1)[0])
fig = plt.figure(figsize=(19, 6.2))
gs = fig.add_gridspec(1, 3, width_ratios=[1.05, 1.2, 1.1])
# (a) focal plane
ax = fig.add_subplot(gs[0]); vmax = 2.5
norm, cmap = Normalize(-vmax, vmax), plt.cm.RdBu_r
for sca, (cx, cy, _) in _WFI_SCA_LAYOUT.items():
    j = fits[sca][0]['joint']['star']; v = c44(j['alpha'])
    ax.add_patch(mp.Rectangle((cx - 20, cy - 20), 40, 40, fc=cmap(norm(v)), ec='k', lw=.6))
    ax.text(cx, cy + 7, f'SCA {sca:02d}', ha='center', fontsize=8, weight='bold')
    ax.text(cx, cy - 6, f'{v:+.2f}', ha='center', fontsize=10)
xs = [p[0] for p in _WFI_SCA_LAYOUT.values()]; ys = [p[1] for p in _WFI_SCA_LAYOUT.values()]
ax.set_xlim(max(xs) + 40, min(xs) - 40); ax.set_ylim(min(ys) - 40, max(ys) + 40)
ax.set_aspect('equal'); ax.set_xticks([]); ax.set_yticks([])
fig.colorbar(plt.cm.ScalarMappable(norm, cmap), ax=ax, shrink=.7, label='CRNL (% per 4.4 dex)')
ax.set_title('(a) star-mode CRNL per SCA\n(joint fit, LED 300–1200)', fontsize=10)
# (b) per SCA
ax = fig.add_subplot(gs[1])
g34 = {}
for f in glob.glob(f'{run34}/*6034*f106_p*/sca_*/{sub}fit.json'):
    d = json.load(open(f)); j = d['joint']['star']
    g34.setdefault(d['sca'], []).append((c44(j['alpha']), 1013 * j['alpha_err']))
rows = []
for sca in sorted(fits):
    v, e = np.array(g34[sca]).T; w = 1 / e ** 2; mu = (w * v).sum() / w.sum()
    chi = ((v - mu) ** 2 * w).sum() / max(len(v) - 1, 1)
    j = fits[sca][0]['joint']['star']
    rows.append({'sca': sca, 'crnl p27 hybrid': c44(j['alpha']), 'err p27 hybrid': 1013 * j['alpha_err'],
                 'crnl34': mu, 'err34': np.sqrt(max(chi, 1) / w.sum())})
q = pd.DataFrame(rows)
ax.errorbar(q.sca - .12, q['crnl p27 hybrid'], q['err p27 hybrid'], fmt='o', c='#c0392b', ms=7, label='pass 27 (1 pointing)')
ax.errorbar(q.sca + .12, q.crnl34, q.err34, fmt='D', c='0.3', mfc='none', label='pass 34 (3 pointings combined)')
ax.axhline(0, c='k', lw=.6)
r = np.corrcoef(q['crnl p27 hybrid'], q.crnl34)[0, 1]
ax.set_xticks(range(1, 19)); ax.set_xlabel('SCA'); ax.set_ylabel('CRNL (% per 4.4 dex)')
ax.set_title(f'(b) per SCA: pass 27 median {q["crnl p27 hybrid"].median():+.2f}, '
             f'pass 34 {q.crnl34.median():+.2f}; r = {r:.2f}', fontsize=10)
ax.legend(fontsize=9, loc='upper left')
# (c) stacked star residuals
ax = fig.add_subplot(gs[2]); cols = {300: '#4c72b0', 600: '#dd8452', 1200: '#55a868'}
X, Y, M, Lv, O = [], [], [], [], []
for sca, (d, ud) in fits.items():
    s = pd.read_csv(f'{ud}/stars.csv'); s = s[s.kept_joint == 1]
    for i, lv in enumerate(d['levels']):
        t = s[s.level == i]
        if len(t) < 30: continue
        y = t.delta_sum / t.pedestal_sum; m = t.model_joint_sum / t.pedestal_sum
        faint = t.flux_off < t.flux_off.quantile(1 / 3)
        o = t.model_sum / t.pedestal_sum; o0 = np.median(o[faint])
        O.append(100 * (o / o0 - 1).values)
        y0, m0 = np.median(y[faint]), np.median(m[faint])
        X.append(t.flux_off.values); Y.append(100 * (y / y0 - 1).values)
        M.append(100 * (m / m0 - 1).values); Lv.append(np.full(len(t), lv['counts']))
X, Y, M, Lv, O = map(np.concatenate, (X, Y, M, Lv, O))
e = np.geomspace(np.percentile(X, .5), np.percentile(X, 99.9), 15)
for c in sorted(cols):
    xc, ym, ye, mm, oo = [], [], [], [], []
    for lo, hi in zip(e[:-1], e[1:]):
        k = (Lv == c) & (X >= lo) & (X < hi)
        if k.sum() < 20: continue
        v = Y[k]; md = np.median(v)
        xc.append(np.sqrt(lo * hi)); ym.append(md); mm.append(np.median(M[k])); oo.append(np.median(O[k]))
        ye.append(1.2533 * 1.4826 * np.median(np.abs(v - md)) / np.sqrt(k.sum()))
    ax.errorbar(xc, ym, ye, fmt='o', c=cols[c], label=f'LED {c} counts (n = {(Lv == c).sum()})')
    ax.plot(xc, mm, '-', c=cols[c], lw=1.2)
    ax.plot(xc, oo, '--', c=cols[c], lw=1.2)
ax.axhline(0, c='k', lw=.6); ax.set_xscale('log')
ax.set_xlabel('lamp-off aperture flux (DN/s, r = 3 px)')
ax.set_ylabel('Δ / ΣP, % relative to faint stars')
ax.set_title('(c) all stars, 18 SCAs: median aperture residual\n(points: measured; solid: one α for all levels; dashed: per-level α)', fontsize=10)
ax.legend(fontsize=9, loc='upper left')
fig.suptitle('Roman WFI count-rate non-linearity from lamp-on / lamp-off (program 1024 pass 27, F106): star mode, L2 ' + ('data + dumo (uniform ramp fit)' if img == 'dumo' else 'data (optimal ramp fit)'), fontsize=13)
fig.tight_layout(); fig.savefig(out, dpi=140); print(out, len(X), 'star-levels')
