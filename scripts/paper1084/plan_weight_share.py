"""Share of mosaic weight per 1084 plan, as a function of depth (input count), from mosaic_inputs.csv.
Each input SCA is drawn as its 4088x4088 box at (x0, y0) on the shared grid, on 64-px cells (an approximation: the SCA's
rotation on the grid is ignored). usage: python plan_weight_share.py MOSAIC_ROOT OUTPNG"""
import sys, glob, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'serif'
root, out = sys.argv[1:3]; B = 64; N = 32730 // B + 1; S = 4088 // B
fig, ax = plt.subplots(1, 2, figsize=(10, 3.8), sharey=True); rows = []
for a, lab in zip(ax, ['F158_n213', 'F184_n108']):
    d = pd.read_csv(f'{root}/filter_{lab}/mosaic_inputs.csv'); d = d[d.used]
    d['plan'] = d.visit_id.astype(str).str.zfill(19).str[5:7].astype(int)
    plans = sorted(d.plan.unique()); W = np.zeros((len(plans), N, N)); C = np.zeros((N, N))
    for _, r in d.iterrows():
        i, j = int(r.y0) // B, int(r.x0) // B
        W[plans.index(r.plan), i:i + S, j:j + S] += r.weight; C[i:i + S, j:j + S] += 1
    nexp = C
    bins = [1, 10, 20, 40, 60, 100, 150, 250]; tot = W.sum(0)
    for lo, hi in zip(bins[:-1], bins[1:]):
        m = (nexp >= lo) & (nexp < hi)
        if m.sum() < 5: continue
        sh = W[:, m].sum(1) / tot[m].sum()
        rows.append(dict(filter=lab[:4], nexp=f'{lo}-{hi}', cells=int(m.sum()), **{f'p{p:02d}': round(s, 3) for p, s in zip(plans, sh)}))
    x = np.arange(len([r for r in rows if r['filter'] == lab[:4]])); bot = np.zeros(len(x)); sub = [r for r in rows if r['filter'] == lab[:4]]
    for p in plans:
        v = np.array([r.get(f'p{p:02d}', 0) for r in sub]); a.bar(x, v, bottom=bot, label=f'plan {p:02d}'); bot += v
    a.set_xticks(x, [r['nexp'] for r in sub], rotation=30); a.set_xlabel('exposures covering the point'); a.set_title(lab[:4])
ax[0].set_ylabel('share of mosaic weight'); ax[1].legend(fontsize=7, bbox_to_anchor=(1, 1), loc='upper left')
fig.tight_layout(); fig.savefig(out, dpi=150)
t = pd.DataFrame(rows).fillna(0); t.to_csv(out.replace('.png', '.csv'), index=False); print(t.to_string(index=False))
