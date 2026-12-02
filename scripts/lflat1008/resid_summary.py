"""Money plot: per filter, robust scatter of the star offsets (all SCAs) and
spread of per-SCA median offsets, for each flat choice. usage: OUT_DIR"""
import sys, os, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
out = sys.argv[1]
K = [('before', 'no flat', '#c0392b'), ('k_only', 'zp table only', '#e69f00'), ('k_d1006', 'zp table + 1006 flat (default)', '#0072b2'),
     ('m1059', '1059 master flat', '#009e73'), ('own1008_heldout', '1008 own fit, held-out', '#333333')]
F = ['F062', 'F087', 'F106', 'F129', 'F146', 'F158', 'F184', 'F213']
rs = lambda a: 1.4826 * np.median(np.abs(a - np.median(a)))
rows = []
for f in F:
    d = np.load(os.path.join(out, f'resid_{f}.npz'))
    for k, *_ in K:
        if k not in d: continue
        v = d[k]; ok = np.isfinite(v)
        med = [np.median(v[ok & (d['sca'] == s)]) for s in range(1, 19)]
        rows.append(dict(filter=f, flat=k, rstd_mmag=1e3 * rs(v[ok]), sca_med_rms_mmag=1e3 * np.sqrt(np.mean(np.square(med))),
                         sca_med_max_mmag=1e3 * np.max(np.abs(med))))
t = pd.DataFrame(rows); t.to_csv(os.path.join(out, 'summary_all.csv'), index=False); print(t.round(1).to_string())
fig, ax = plt.subplots(1, 2, figsize=(14, 5.2))
x = np.arange(len(F))
for i, (k, lab, c) in enumerate(K):
    s = t[t.flat == k].set_index('filter').reindex(F)
    for j, col in enumerate(['rstd_mmag', 'sca_med_rms_mmag']):
        ax[j].plot(x, s[col], 'o-', color=c, label=lab, lw=1.8)
for a, yl in zip(ax, ['star repeatability, robust σ (mmag)', 'rms of the 18 per-SCA median offsets (mmag)']):
    a.set_xticks(x, F); a.set_ylabel(yl); a.grid(alpha=.3); a.set_ylim(0, None)
ax[0].legend(fontsize=9); fig.suptitle('Program 1008 (LMC, 160 exposures): how flat are the stars after each L-flat?')
fig.tight_layout(); fig.savefig(os.path.join(out, 'money_summary.png'), dpi=110)
