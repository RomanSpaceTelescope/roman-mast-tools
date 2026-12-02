"""stars.png without the model normalisation: per star, (Δ − k ΣP)/F_off in % vs F_off.
alpha = 1 (same k) is the horizontal line 0; dashed: alpha = 1 with k refitted; red: fitted
per-level CRNL model (what stars.png divides by). Writes stars_absolute.png next to stars.png.
usage: python scripts/lolo34/stars_absolute.py UNIT_DIR [UNIT_DIR ...]"""
import json, os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
c44 = lambda a: 100 * (10 ** (4.4 * (a - 1)) - 1)

def binned(x, y, n=14):
    e = np.geomspace(np.percentile(x, 0.5), np.percentile(x, 99.8), n + 1); xc, m, er = [], [], []
    for lo, hi in zip(e[:-1], e[1:]):
        q = (x >= lo) & (x < hi)
        if q.sum() < 8: continue
        v = y[q]; md = np.median(v); xc.append(np.sqrt(lo * hi)); m.append(md)
        er.append(1.2533 * 1.4826 * np.median(np.abs(v - md)) / np.sqrt(q.sum()))
    return np.array(xc), np.array(m), np.array(er)

for d in sys.argv[1:]:
    s = pd.read_csv(f'{d}/stars.csv'); j = json.load(open(f'{d}/fit.json'))
    lv = j['levels']; n = len(lv)
    fig, axes = plt.subplots(n, 1, figsize=(10, 3.6 * n), sharex=True, squeeze=False)
    for i, l in enumerate(lv):
        a = axes[i, 0]; g = s[s.level == i]
        al = l['star']['alpha']; ja = j['joint']['star']
        has_j = 'model_joint_sum' in g
        k = ja['k'][i] if has_j else l['star']['k']          # reference k: the joint fit's, for this level
        F, D, Ps, M, sg = g.flux_off.values, g.delta_sum.values, g.pedestal_sum.values, g.model_sum.values, g.delta_err.values
        keep = (g.kept_joint if has_j else g.kept).values.astype(bool)
        y = 100 * (D - k * Ps) / F; ye = 100 * sg / F; ym = 100 * (M - k * Ps) / F
        w = 1 / sg[keep] ** 2; k1 = np.sum(w * D[keep] * Ps[keep]) / np.sum(w * Ps[keep] ** 2)
        a.scatter(F[keep], y[keep], s=3, c='C0', alpha=.35, rasterized=True, label='each star (kept)')
        a.scatter(F[~keep], y[~keep], s=8, c='r', label='clipped')
        xb, mb, eb = binned(F[keep], y[keep]); a.errorbar(xb, mb, eb, fmt='ko', ms=5, capsize=2, label='binned median')
        o = np.argsort(F); xm, mm, _ = binned(F, ym)
        if has_j:
            xj, mj, _ = binned(F, 100 * (g.model_joint_sum.values - k * Ps) / F)
            a.plot(xj, mj, 'r-', lw=2.6, label=f"joint fit: α = {ja['alpha']:.5f} ({c44(ja['alpha']):+.2f} % per 4.4 dex)")
            a.plot(xm, mm, '-', color='orange', lw=1.3, label=f'this level alone: α = {al:.5f} ({c44(al):+.2f})')
        else:
            a.plot(xm, mm, 'r-', lw=2.2, label=f'fitted CRNL model: α = {al:.5f} ({c44(al):+.2f} % per 4.4 dex)')
        a.axhline(0, color='k', lw=1.2, label='α = 1 (same k)')
        xx = np.geomspace(F.min(), F.max(), 200); pm = np.median(Ps / 1)  # ΣP is ~ the same for every star
        a.plot(xx, 100 * (k1 - k) * pm / xx, 'k--', lw=1, label=f'α = 1, k refitted ({k1:.5f} vs {k:.5f})')
        lim = max(2.0, 1.3 * np.nanmax(np.abs(np.r_[mb, mm])))
        a.set(xscale='log', ylim=(-lim, lim), ylabel='(Δ − k ΣP) / F_off  (%)',
              title=f"LED {l['counts']} (pedestal {l['P_median']:.0f} DN/s): star flux change on − off, 3-px aperture")
        a.grid(alpha=.3, which='both'); a.legend(fontsize=7, loc='upper right', ncol=2)
    axes[-1, 0].set_xlabel('lamp-off star flux, 3-px aperture (DN/s)')
    ja = j['joint']['star']
    fig.suptitle(f"{j['set']} SCA {j['sca']:02d}: per-level fits (joint α = {ja['alpha']:.5f} ± {ja['alpha_err']:.5f}, "
                 f"{c44(ja['alpha']):+.2f} % per 4.4 dex)", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.98)); fig.savefig(f'{d}/stars_absolute.png', dpi=100); plt.close(fig)
print('done', len(sys.argv) - 1)
