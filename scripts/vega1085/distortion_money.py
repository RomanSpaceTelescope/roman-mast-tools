"""Money plot of the field distortion seen by the grating streaks (PID 1085 Vega).
Per feature (A along 60°, B along 0°): focal-plane maps of the measured k
(px/µm) ÷ median, the prediction 1/(local pixel scale) ÷ median, and their
ratio (= sky angle per µm, should be flat), plus measured vs predicted.
Per SCA: median over filters, passes and edges of the well-measured edges
(F062 A excluded: saturated). Usage: python distortion_money.py OUT FIGDIR [MODE]"""
import os, sys, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
from roman_phot import _WFI_SCA_LAYOUT as LAY
plt.rcParams.update({'font.family': 'serif', 'font.size': 10})
out, figs = sys.argv[1:3]; mode = sys.argv[3] if len(sys.argv) > 3 else 'tmpl'
E = pd.read_csv(f'{out}/edges_{mode}.csv', dtype={'visit': str})
PS = pd.read_csv(f'{out}/platescale.csv', dtype={'visit': str})
M = E[E.arm.isin(['A', 'B'])].merge(PS, on=['visit', 'filt', 'sca'])
USE = {'A': [('F087', 'k_red'), ('F087', 'k_blue'), ('F146', 'k_red'), ('F146', 'k_blue')],
       'B': [('F062', 'k_red'), ('F062', 'k_blue'), ('F087', 'k_red'), ('F087', 'k_blue'), ('F146', 'k_blue')]}
SC = {'A': 'scale_60', 'B': 'scale_0'}
LIM = 0.045
fig = plt.figure(figsize=(19, 9.6))
gs = fig.add_gridspec(2, 4, width_ratios=[1, 1, 1, 0.9], wspace=0.12, hspace=0.3, left=0.02, right=0.98, bottom=0.12)
cmap = plt.cm.RdBu_r
stats = {}
for i, feat in enumerate('AB'):
    meas, pred, rat, pts = {}, {}, {}, []
    for f, col in USE[feat]:
        s = M[(M.feature == feat) & (M.filt == f)].dropna(subset=[col])
        # drop >5σ outliers of k×scale (failed edges)
        th = s[col] * s[SC[feat]]
        dev = np.abs(th / th.median() - 1)
        s = s[dev < max(5 * 1.4826 * np.median(dev), 0.01)]
        kn = s[col] / s[col].median()
        pn = (1 / s[SC[feat]]) / (1 / s[SC[feat]]).median()
        for sca, a, b in zip(s.sca, kn, pn):
            pts.append((f, sca, a, b))
    P = pd.DataFrame(pts, columns=['filt', 'sca', 'k', 'pred'])
    g = P.groupby('sca').median(numeric_only=True)
    g['ratio'] = g.k / g.pred
    stats[feat] = (np.std(g.k - 1) * 100, np.std(g.ratio - 1) * 100,
                   np.std(P.k - 1) * 100, np.std(P.k / P.pred - 1) * 100, len(P))
    for j, (vals, title) in enumerate(((g.k, 'measured k'),
                                       (g.pred, 'predicted: 1 / pixel scale'),
                                       (g.ratio, 'measured ÷ predicted'))):
        ax = fig.add_subplot(gs[i, j])
        for sca, (x, y, _) in LAY.items():
            v = vals.get(sca, np.nan)
            X = -x   # same orientation as roman-phot's image mosaics (WFI16 top left)
            c = cmap(0.5 + (v - 1) / (2 * LIM)) if np.isfinite(v) else '0.85'
            ax.add_patch(Rectangle((X - 20.4, y - 20.4), 40.8, 40.8, fc=c, ec='k', lw=0.6))
            ax.text(X, y + 9, f'{sca}', ha='center', va='center', fontsize=8, color='0.25')
            if np.isfinite(v):
                ax.text(X, y - 4, f'{100 * (v - 1):+.1f}%', ha='center', va='center', fontsize=10,
                        weight='bold', color='white' if abs(v - 1) > 0.6 * LIM else 'k')
        ax.set_xlim(-140, 140); ax.set_ylim(-122, 70); ax.set_aspect('equal'); ax.axis('off')
        ax.set_title(f'feature {feat} ({"60°" if feat == "A" else "0°"}): {title}', fontsize=10)
        if j == 2:
            ax.text(0, -116, f'SCA-to-SCA rms: {stats[feat][1]:.2f} %  (measured k: {stats[feat][0]:.2f} %)',
                    ha='center', fontsize=10, weight='bold')
    ax = fig.add_subplot(gs[i, 3])
    for f, c in zip(('F062', 'F087', 'F146'), ('#4060c0', '#30a060', '#c04040')):
        q = P[P.filt == f]
        if q.empty:
            continue
        ax.plot(q.pred, q.k, 'o', ms=3.5, c=c, alpha=0.7, label=f'{f} ({len(q)} edges)')
    lim = (1 - 1.3 * LIM, 1 + 1.3 * LIM)
    ax.plot(lim, lim, 'k--', lw=1, label='k ∝ 1 / pixel scale')
    ax.set_xlim(lim); ax.set_ylim(lim); ax.set_aspect('equal')
    ax.set_xlabel('predicted k ÷ median (from the WCS)'); ax.set_ylabel('measured k ÷ median (band edges)')
    ax.set_title(f'feature {feat}: every exposure and edge', fontsize=10)
    ax.text(0.04, 0.96, f'scatter before: {stats[feat][2]:.2f} %\nafter: {stats[feat][3]:.2f} %',
            transform=ax.transAxes, va='top', fontsize=9)
    ax.legend(fontsize=8, loc='lower right'); ax.grid(alpha=0.3)
sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(-100 * LIM, 100 * LIM))
cax = fig.add_axes([0.12, 0.06, 0.5, 0.018])
fig.colorbar(sm, cax=cax, orientation='horizontal', label='deviation from the median over SCAs (%); grey = no reliable edge')
fig.suptitle('PID 1085, Vega on every SCA: the grating edges move with the field distortion\n'
             'A grating deflects by a fixed sky angle per µm (θ_A = 40.8″/µm, θ_B = 65.1″/µm), so in pixels k = θ / local pixel scale',
             fontsize=12)
p = f'{figs}/money_field_distortion_{mode}.png'
plt.savefig(p, dpi=130, bbox_inches='tight'); print(p, stats)
