"""stars.png divided by the no-CRNL prediction instead of the fitted model:
y = Δ_observed / (k ΣP) per star aperture (k = the joint fit's k of that level).
alpha = 1 (same k) is 1; alpha = 1 with k refitted is the horizontal line k'/k; the joint-alpha
model and the level's own fit are drawn as model / (k ΣP). Needs stars.csv with model_joint_sum
(roman-lolo run after 2026-11-20). Writes stars_ratio.png next to stars.png.
usage: python scripts/lolo34/stars_ratio.py UNIT_DIR [UNIT_DIR ...]"""
import json, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
c44 = lambda a: 100 * (10 ** (4.4 * (a - 1)) - 1)


def binned(x, y, n=16):
    e = np.geomspace(np.percentile(x, 0.5), np.percentile(x, 99.8), n + 1)
    xc, m, er = [], [], []
    for lo, hi in zip(e[:-1], e[1:]):
        q = (x >= lo) & (x < hi)
        if q.sum() < 8:
            continue
        v = y[q]; md = np.median(v)
        xc.append(np.sqrt(lo * hi)); m.append(md)
        er.append(1.2533 * 1.4826 * np.median(np.abs(v - md)) / np.sqrt(q.sum()))
    return np.array(xc), np.array(m), np.array(er)


for d in sys.argv[1:]:
    s = pd.read_csv(f'{d}/stars.csv'); j = json.load(open(f'{d}/fit.json'))
    if 'model_joint_sum' not in s:
        print(f'{d}: no model_joint_sum in stars.csv (rerun roman-lolo run)'); continue
    ja = j['joint']['star']; lv = j['levels']; n = len(lv)
    fig, axes = plt.subplots(n, 1, figsize=(10, 3.4 * n), sharex=True, squeeze=False)
    for i, l in enumerate(lv):
        a = axes[i, 0]; g = s[s.level == i]
        k = ja['k'][i]; al = l['star']['alpha']
        F, D, Ps, sg = g.flux_off.values, g.delta_sum.values, g.pedestal_sum.values, g.delta_err.values
        den = k * Ps
        keep = g.kept_joint.values.astype(bool)
        y = D / den
        yj = g.model_joint_sum.values / den
        yl = g.model_sum.values / den
        w = 1 / sg[keep] ** 2
        k1 = np.sum(w * D[keep] * Ps[keep]) / np.sum(w * Ps[keep] ** 2)
        a.scatter(F[keep], y[keep], s=2, c='C0', alpha=.25, rasterized=True, label='each star aperture')
        a.scatter(F[~keep], y[~keep], s=6, c='r', alpha=.6, label='clipped in the joint fit')
        xb, mb, eb = binned(F[keep], y[keep])
        a.errorbar(xb, mb, eb, fmt='ko', ms=5, capsize=2, zorder=5, label='binned median (data)')
        xj, mj, _ = binned(F, yj); xl, ml, _ = binned(F, yl)
        a.plot(xj, mj, 'r-', lw=2.6, zorder=4,
               label=f"joint fit, reported: α = {ja['alpha']:.5f} ({c44(ja['alpha']):+.2f} % per 4.4 dex)")
        a.plot(xl, ml, '-', color='orange', lw=1.3, zorder=4, label='fit of this level alone (α in each title)')
        a.axhline(1, color='k', lw=1.2, label='α = 1 (no CRNL), same k')
        a.axhline(k1 / k, color='k', ls='--', lw=1, label="α = 1 with k refitted (k′/k in each title)")
        span = np.r_[mb - eb, mb + eb, mj, ml, 1, k1 / k]
        lo, hi = np.nanmin(span), np.nanmax(span); pad = 0.25 * (hi - lo) + 2e-4
        a.set(xscale='log', ylim=(lo - pad, hi + pad), ylabel='Δ observed / (k ΣP)',
              title=f"LED {l['counts']} (pedestal {l['P_median']:.0f} DN/s)   |   this level alone: α = {al:.5f} "
                    f"({c44(al):+.2f} % per 4.4 dex)   |   α = 1 refit: k′/k = {k1 / k:.5f}")
        a.title.set_fontsize(9.5)
        a.grid(alpha=.3, which='both')
        if i == 0:
            h, lab = a.get_legend_handles_labels()
    axes[-1, 0].set_xlabel('lamp-off star flux, 3-px aperture (DN/s)')
    leg = fig.legend(h, lab, loc='upper center', bbox_to_anchor=(0.5, 0.975), ncol=3, fontsize=8, frameon=False)
    for lh in leg.legend_handles:
        lh.set_alpha(1)
        if hasattr(lh, 'set_sizes'):
            lh.set_sizes([25])          # scatter dots only; the errorbar marker keeps its size
    fig.suptitle(f"{j['set']} SCA {j['sca']:02d}: joint α = {ja['alpha']:.5f} ± {ja['alpha_err']:.5f} "
                 f"({c44(ja['alpha']):+.2f} ± {1013 * ja['alpha_err']:.2f} % per 4.4 dex)", fontsize=11, y=0.995)
    fig.text(0.5, 0.925, 'y = Δ observed (on − off, 3-px aperture) ÷ the no-CRNL prediction k·ΣP', ha='center', fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.915)); fig.savefig(f'{d}/stars_ratio.png', dpi=100); plt.close(fig)
print('done')
