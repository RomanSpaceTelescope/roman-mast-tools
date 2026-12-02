"""Plot core/wing split of pixel-mode CRNL (scripts/lolo34/core_wing_split.py).
usage: python scripts/lolo34/plot_core_wing.py OUT_DIR RUN:TAG [RUN:TAG ...]"""
import json, glob, os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
out = sys.argv[1]; os.makedirs(out, exist_ok=True)
rows = []
for spec in sys.argv[2:]:
    run, tag = spec.split(':')
    star = {}
    for f in glob.glob(f'{run}/*/sca_*/fit.json'):
        d = json.load(open(f))
        for lv in d['levels']:
            if lv.get('star'):
                star[(d['set'], d['sca'], lv['counts'])] = 100 * (10 ** (4.4 * (lv['star']['alpha'] - 1)) - 1)
    for f in glob.glob(f'{run}/core_wing/*.jsonl'):
        for line in open(f):
            r = json.loads(line)
            rows.append(dict(run=tag, set=r['set'], sca=r['sca'], counts=r['counts'],
                             star=star.get((r['set'], r['sca'], r['counts']), np.nan),
                             **{f'{c}_{k}': r[c][k] for c in ('all', 'peak', 'ring1', 'outer')
                                for k in ('crnl', 'err', 'n', 'S_med')}))
D = pd.DataFrame(rows).drop_duplicates(['run', 'set', 'sca', 'counts'])
D.to_csv(f'{out}/core_wing.csv', index=False)
cls = ['peak', 'ring1', 'outer']
# synthetic signatures (scripts in _scratch/width/synth_width.py), per 1e-3 width / pure CRNL
syn_w = {'peak': -10.36, 'ring1': 2.2, 'outer': 4.45}
tags = list(D.run.unique())
fig, ax = plt.subplots(1, len(tags) + 1, figsize=(5 * (len(tags) + 1), 4.6), sharey=False)
for a, tag in zip(ax, tags):
    q = D[D.run == tag]
    for c, g in q.groupby('counts'):
        med = [g[f'{k}_crnl'].median() for k in cls]
        a.plot(range(3), med, 'o-', label=f'{c} counts: all {g.all_crnl.median():+.1f}, star {g.star.median():+.1f}')
        for i, k in enumerate(cls):
            a.scatter(np.full(len(g), i) + np.random.uniform(-.08, .08, len(g)), g[f'{k}_crnl'], s=6, alpha=.3)
    a.set_xticks(range(3), cls); a.axhline(0, c='grey', lw=.5); a.set_title(f'{tag}: pixel CRNL by pixel class')
    a.set_ylabel('CRNL (% / 4.4 dex)'); a.legend(fontsize=7)
    lo, hi = np.nanpercentile(q[[f'{k}_crnl' for k in cls]].values, [3, 97]); a.set_ylim(lo - 2, hi + 2)
a = ax[-1]
a.plot(range(3), [syn_w[k] for k in cls], 'o-', label='width +1e-3, no CRNL')
a.plot(range(3), [2, 2, 2], 's-', label='CRNL +2 %, no width change')
a.set_xticks(range(3), cls); a.axhline(0, c='grey', lw=.5); a.legend(fontsize=8)
a.set_title('synthetic signatures (σ = 0.55 px)')
fig.tight_layout(); fig.savefig(f'{out}/core_wing_split.png', dpi=130)
# width implied by peak-outer contrast; CRNL from a 2-template fit per row
A = np.array([[syn_w[k], 1.0] for k in cls])        # crnl_k = s*W_k + c
sol = np.linalg.lstsq(A, D[[f'{k}_crnl' for k in cls]].values.T, rcond=None)[0]
D['s_impl_1e3'], D['crnl_clean'] = sol[0], sol[1]
D.to_csv(f'{out}/core_wing.csv', index=False)
print(D.groupby(['run', 'counts'])[['all_crnl', 'peak_crnl', 'ring1_crnl', 'outer_crnl', 'star', 's_impl_1e3', 'crnl_clean']].median().round(2))
for tag, q in D.groupby('run'):
    print(tag, 'r(crnl_clean, star) =', round(np.corrcoef(q.crnl_clean, q.star)[0, 1], 2),
          ' r(all, star) =', round(np.corrcoef(q.all_crnl, q.star)[0, 1], 2),
          ' rms(clean-star) =', round(np.std(q.crnl_clean - q.star), 2), ' rms(all-star) =', round(np.std(q.all_crnl - q.star), 2))
fig, ax = plt.subplots(1, 2, figsize=(11, 4.6), sharey=True)
for a, k, lab in zip(ax, ('all_crnl', 'crnl_clean'), ('pixel fit as is', 'pixel fit, width term removed')):
    for (tag, c), q in D.groupby(['run', 'counts']):
        a.scatter(q.star, q[k], s=18, marker='o' if 'p27' in tag else '^', label=f'{tag} {c}')
    lim = [-15, 15]; a.plot(lim, lim, 'k--', lw=.8); a.set_xlim(-6, 8)
    a.set_xlabel('star-mode CRNL (% / 4.4 dex)'); a.set_title(lab)
ax[0].set_ylabel('pixel-mode CRNL'); ax[0].legend(fontsize=7, ncol=2)
fig.tight_layout(); fig.savefig(f'{out}/pixel_vs_star_width_removed.png', dpi=130)
