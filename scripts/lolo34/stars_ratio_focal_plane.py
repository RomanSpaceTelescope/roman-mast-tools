"""One figure for the whole focal plane: per SCA (at its WFI position), the stars of all 3
pointings pooled, binned median of Δ_observed / (k ΣP) − 1 vs star flux, one colour per LED level,
with the joint-fit model curves (same colours) and alpha = 1 at 0.
usage: python scripts/lolo34/stars_ratio_focal_plane.py RUN_DIR PER_SCA_CSV OUT_PNG [CLOUD_COUNTS]
Env (defaults = pass 34): LOLO_SETS = comma list of set labels; LOLO_SUB = 'dumo/' for data + dumo;
LOLO_TITLE = second title line."""
import json, os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, os.getcwd())
from roman_phot import _WFI_SCA_LAYOUT as LAY

run, per_sca, out = sys.argv[1:4]
CLOUD = int(sys.argv[4]) if len(sys.argv) > 4 else 0     # LED counts whose star cloud is drawn (0 = none)
SETS = os.environ.get('LOLO_SETS', ','.join(f'0102406034001002001_f106_p{p}' for p in (1, 2, 3))).split(',')
SUB = os.environ.get('LOLO_SUB', '')
TITLE = os.environ.get('LOLO_TITLE', 'program 1024 pass 34, F106, 3-dither pedestal, LED 300–3000. Panel title: '
    'joint CRNL of the SCA, 3 pointings (% per 4.4 dex); red / blue = more than 2σ above / below 0')
comb = pd.read_csv(per_sca).set_index('sca')
E = np.geomspace(8, 4000, 15); XC = np.sqrt(E[:-1] * E[1:])
COL = {300: '#1b9e77', 600: '#7570b3', 1200: '#e7298a', 3000: '#d95f02'}


def combined(r, nmin=10):
    """Per flux bin: each set (pointing) binned on its own, then the per-set medians of the data and
    of the joint model are averaged with the same inverse-variance weights. Pooling the stars of sets
    with different alpha would make the model median jump with the set mix of each bin.
    A bin is kept only if every set has >= nmin stars in it."""
    m, e, mj = (np.full(len(XC), np.nan) for _ in range(3))
    for b in range(len(XC)):
        vs, ws, js = [], [], []
        for u in np.unique(r['u']):
            q = (r['u'] == u) & (r['F'] >= E[b]) & (r['F'] < E[b + 1])
            if q.sum() < nmin:
                break
            v = r['y'][q]; md = np.median(v)
            er = 1.2533 * 1.4826 * np.median(np.abs(v - md)) / np.sqrt(q.sum())
            vs.append(md); ws.append(1 / max(er, 1e-6) ** 2); js.append(np.median(r['yj'][q]))
        else:
            w = np.array(ws); m[b] = np.dot(w, vs) / w.sum(); e[b] = w.sum() ** -0.5
            mj[b] = np.dot(w, js) / w.sum()
    return m, e, mj


def binned(x, y):
    m, e = np.full(len(XC), np.nan), np.full(len(XC), np.nan)
    for b in range(len(XC)):
        q = (x >= E[b]) & (x < E[b + 1])
        if q.sum() >= 15:
            v = y[q]; md = np.median(v); m[b] = md
            e[b] = 1.2533 * 1.4826 * np.median(np.abs(v - md)) / np.sqrt(q.sum())
    return m, e


rows = {}
for sca in range(1, 19):
    per = {c: dict(F=[], y=[], yj=[]) for c in COL}
    for st in SETS:
        d = f'{run}/{st}/sca_{sca:02d}/{SUB}'.rstrip('/')
        s = pd.read_csv(f'{d}/stars.csv'); j = json.load(open(f'{d}/fit.json'))
        for i, l in enumerate(j['levels']):
            c = l['counts']
            if c not in per:
                continue
            g = s[(s.level == i) & (s.kept_joint == 1)]
            den = j['joint']['star']['k'][i] * g.pedestal_sum.values
            per[c].setdefault('u', []).append(np.full(len(g), SETS.index(st)))
            per[c]['F'].append(g.flux_off.values)
            per[c]['y'].append(100 * (g.delta_sum.values / den - 1))
            per[c]['yj'].append(100 * (g.model_joint_sum.values / den - 1))
    rows[sca] = {c: {k: np.concatenate(v) for k, v in per[c].items()} for c in per if per[c]['F']}
COL = {c: col for c, col in COL.items() if all(c in rows[s] for s in rows)}

# axes at the focal-plane positions (+X left, +Y up, as roman-color)
xs = np.array([-LAY[s][0] for s in LAY]); ys = np.array([LAY[s][1] for s in LAY])
W, H = 44.0, 49.0                                   # mm per panel cell (SCA pitch ~44 mm in X, ~49 in Y)
x0, x1 = xs.min() - W / 2, xs.max() + W / 2; y0, y1 = ys.min() - H / 2, ys.max() + H / 2
fig = plt.figure(figsize=(22, 13))
L, B, Wf, Hf = 0.05, 0.06, 0.9, 0.80
YL = tuple(float(v) for v in os.environ.get('LOLO_YLIM', '-0.6,1.0').split(','))
for sca in range(1, 19):
    cx, cy = -LAY[sca][0], LAY[sca][1]
    fx = L + Wf * ((cx - W / 2 - x0) / (x1 - x0)); fy = B + Hf * ((cy - H / 2 - y0) / (y1 - y0))
    pw, ph = Wf * W / (x1 - x0), Hf * H / (y1 - y0)
    ax = fig.add_axes([fx + 0.10 * pw, fy + 0.10 * ph, 0.84 * pw, 0.68 * ph])
    if CLOUD:
        r = rows[sca][CLOUD]
        ax.hexbin(r['F'], r['y'], gridsize=(40, 30), xscale='log', extent=(np.log10(7), np.log10(5000), YL[0], YL[1]),
                  cmap='Greys', bins='log', mincnt=1, alpha=.55, linewidths=0, zorder=0)
    for c, col in COL.items():
        r = rows[sca][c]
        m, e, mj = combined(r)
        ok = np.isfinite(m)
        ax.errorbar(XC[ok], m[ok], e[ok], fmt='o', ms=3, color=col, elinewidth=.8, capsize=0)
        ax.plot(XC[np.isfinite(mj)], mj[np.isfinite(mj)], '-', color=col, lw=1.6)
    ax.axhline(0, color='k', lw=.9)
    ax.set(xscale='log', xlim=(7, 5000), ylim=YL)
    ax.grid(alpha=.3, which='major')
    ax.tick_params(labelsize=7)
    bottom = sca in (3, 6, 9, 12, 15, 18)
    if not bottom:
        ax.tick_params(labelbottom=False)
    v, er = comb.loc[sca, 'val'], comb.loc[sca, 'err']
    ax.set_title(f'SCA {sca:02d}:  {v:+.2f} ± {er:.2f}', fontsize=9.5, pad=3,
                 color='#b2182b' if v > 2 * er else ('#2166ac' if v < -2 * er else 'k'))
    if sca in (16, 17, 18):
        ax.set_ylabel('Δ / (kΣP) − 1  (%)', fontsize=8)
    if bottom:
        ax.set_xlabel('star flux (DN/s)', fontsize=8)
hs = [plt.Line2D([], [], marker='o', ls='-', color=col, label=f'LED {c}') for c, col in COL.items()]
if CLOUD:
    hs.append(plt.Line2D([], [], marker='s', ls='', ms=9, color='0.6', label=f'grey: density of single stars, LED {CLOUD} (log scale)'))
hs += [plt.Line2D([], [], color='k', lw=.9, label='α = 1 (no CRNL)'),
       plt.Line2D([], [], marker='o', ls='', color='0.4', label='points: binned median of the data' + (' (per pointing, then averaged)' if len(SETS) > 1 else '')),
       plt.Line2D([], [], ls='-', color='0.4', lw=1.6, label='lines: joint-α model of each unit, same bins')]
fig.legend(handles=hs, loc='upper center', bbox_to_anchor=(0.5, 0.93), ncol=4 if CLOUD else 7, fontsize=9, frameon=False)
fig.suptitle('Star-mode CRNL over the WFI focal plane (+X left, +Y up): observed on − off in the 3-px aperture '
             '÷ the no-CRNL prediction\n' + TITLE,
             fontsize=11, y=0.995)
fig.savefig(out, dpi=100)
print('wrote', out)
