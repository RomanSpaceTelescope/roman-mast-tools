"""Same layout as money_grating_contrast.png (contrast.py), but from the mf_glow
extraction (OUT/matched/matched_<F>_<feat>.npz):
  top: η(λ) per arm for features A and B (traces, median, per-filter power law);
       in-band arm contrast as Δm below Vega (median ± sd)
  bottom: arm contrast vs SCA per filter (A1, A2, B1, B2, mean of 2 passes)
Usage: python money_contrast_glow.py OUT FIGDIR -> money_grating_contrast_mfglow.png"""
import os, sys, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import roman_psf_grating as g
plt.rcParams.update({'font.family': 'serif', 'font.size': 10})
out, figs = sys.argv[1:3]
FILTERS = ('F062', 'F087', 'F146')
FC = {'F062': '#4060c0', 'F087': '#30a060', 'F146': '#c04040'}
AC = {'A1': '#f07030', 'A2': '#a04010', 'B1': '#3090f0', 'B2': '#104080'}
Z = {(f, ft): np.load(f'{out}/matched/matched_{f}_{ft}.npz') for f in FILTERS for ft in 'AB'}
fig = plt.figure(figsize=(17, 10))
gs = fig.add_gridspec(2, 3, height_ratios=[1.25, 1], hspace=0.3, wspace=0.25)
for i, feat in enumerate('AB'):
    ax = fig.add_subplot(gs[0, i]); ally = []
    for f in FILTERS:
        z = Z[(f, feat)]; grid = z['grid']; E = z['eta_mf_glow']; lo, hi, piv = g.band(f)
        for e in E:
            ax.plot(grid, e, c=FC[f], lw=0.25, alpha=0.25)
        med = np.nanmedian(E, 0)
        ok = np.isfinite(med) & (grid > lo + 0.02) & (grid < hi - 0.02) & (med > 0)
        ally += list(np.nanpercentile(E[:, ok], 5, 0)) + list(np.nanpercentile(E[:, ok], 95, 0))
        sat = f == 'F062' and feat == 'A'
        C = np.nanmedian(z['C_mf_glow'])
        ax.plot(grid, med, c=FC[f], lw=2, label=f'{f}: arm contrast ' + ('— (saturated)' if sat else f'{C:.2e}'))
        if not sat:
            pf = np.polyfit(np.log(grid[ok] / piv), np.log(med[ok]), 1)
            xx = np.linspace(lo, hi, 50)
            ax.plot(xx, np.exp(np.polyval(pf, np.log(xx / piv))), 'k--', lw=0.9)
            ax.text(piv, np.exp(pf[1]) * 1.6, f'λ$^{{{pf[0]:.1f}}}$', ha='center', fontsize=9)
    ally = np.array(ally); ally = ally[np.isfinite(ally) & (ally > 0)]
    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(0.45, 2.1); ax.set_ylim(ally.min() / 1.5, ally.max() * 1.5)
    ax.set_xticks([0.5, 0.6, 0.8, 1.0, 1.2, 1.5, 2.0]); ax.set_xticklabels(['0.5', '0.6', '0.8', '1.0', '1.2', '1.5', '2.0'])
    ax.set_xlabel('λ (µm)'); ax.set_ylabel("η(λ): fraction of Vega's light per arm")
    ax.set_title(f'feature {feat}: efficiency η(λ) per arm', fontsize=10)
    ax.legend(fontsize=7.5, loc='lower left'); ax.grid(alpha=0.3, which='both')
ax = fig.add_subplot(gs[0, 2])
for k, (feat, mk) in enumerate((('A', 'o'), ('B', 's'))):
    xs, ys, es = [], [], []
    for j, f in enumerate(FILTERS):
        C = Z[(f, feat)]['C_mf_glow']; C = C[np.isfinite(C) & (C > 0)]
        if len(C) < 3:
            continue
        m = -2.5 * np.log10(C)
        xs.append(j + 0.1 * (2 * k - 1)); ys.append(np.median(m)); es.append(np.std(m))
    ax.errorbar(xs, ys, es, fmt=mk, ms=8, capsize=3, label=f'feature {feat} (one arm)')
ax.invert_yaxis(); ax.set_xticks(range(3)); ax.set_xticklabels(FILTERS)
ax.set_ylabel('Δm = −2.5 log$_{10}$(C) below Vega'); ax.grid(alpha=0.3); ax.legend(fontsize=8, loc='upper left')
ax.set_title('in-band contrast of one arm (median, ± sd)', fontsize=10)
ax.text(0.02, 0.03, 'F062 A: saturated, no contrast', transform=ax.transAxes, fontsize=8)
for j, f in enumerate(FILTERS):
    ax = fig.add_subplot(gs[1, j])
    for feat in 'AB':
        z = Z[(f, feat)]
        for arm in (feat + '1', feat + '2'):
            s_ = z['sca'][z['arm'] == arm]; C = z['C_mf_glow'][z['arm'] == arm]
            sc = np.arange(1, 19); m = [np.nanmean(C[s_ == q]) if (s_ == q).any() else np.nan for q in sc]
            if np.isfinite(m).any():
                ax.plot(sc, m, 'o-', c=AC[arm], ms=4, lw=1, label=arm)
    ax.set_yscale('log'); ax.set_xticks(range(1, 19)); ax.grid(alpha=0.3, which='both')
    ax.set_xlabel('SCA'); ax.set_ylabel('arm contrast C'); ax.legend(fontsize=8, ncol=4)
    ax.set_title(f'{f}: contrast per arm vs SCA (mean of 2 passes)')
fig.suptitle("PID 1085: brightness of the PSF grating features relative to Vega — mf_glow extraction "
             "(core matched filter + glow templates, STPSF far-wing correction)", y=0.995)
plt.savefig(f'{figs}/money_grating_contrast_mfglow.png', dpi=120, bbox_inches='tight')
