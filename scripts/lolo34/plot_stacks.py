"""Figures from scripts/lolo34/stacks.py outputs.
usage: python scripts/lolo34/plot_stacks.py STACK_DIR FIG_DIR"""
import glob, os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

sd, fd = sys.argv[1], sys.argv[2]
os.makedirs(fd, exist_ok=True)
R, CORE = 10, 4
cut = np.s_[R - CORE:R + CORE + 1, R - CORE:R + CORE + 1]
ORDER = ['off2-off1', '60:1', '60:2', '300:1', '300:2', '600:1', '600:2', '1200:1', '1200:2',
         '3000:1', '3000:2', 'off9']
C = {1: '#1f77b4', 2: '#d62728', 3: '#2ca02c'}

M, S = [], {}
for f in sorted(glob.glob(f'{sd}/p*/sca_*/stack_metrics.csv')):
    p = int(f.split('/p')[-1][0]); sca = int(f.split('sca_')[-1][:2])
    m = pd.read_csv(f); m['p'] = p; m['sca'] = sca; M.append(m)
    S[(p, sca)] = dict(np.load(f.replace('stack_metrics.csv', 'stacks.npz')))
M = pd.concat(M, ignore_index=True)
M.to_csv(f'{fd}/stack_metrics_all.csv', index=False)
print(len(S), 'units')


def tags(p, st=None):
    return [t for t in ORDER if (t != 'off9' or p == 1) and (st is None or f'{t}|peak|2' in st)]


# ---- 1. one unit, all exposures, the four versions (bright tercile)
for (p, sca) in [(1, 2), (2, 2), (3, 10)]:
    if (p, sca) not in S:
        continue
    st = S[(p, sca)]; tg = tags(p, st)
    rows = [('peak', 'integer peak\n(as now)'), ('global', 'one shift per\nexposure removed'),
            ('star', 'per-star shift\nremoved'), ('over_peak', '4x oversampled\nraw'),
            ('over_global', '4x oversampled\nglobal removed')]
    fig, ax = plt.subplots(len(rows), len(tg), figsize=(1.55 * len(tg) + 1, 1.6 * len(rows) + 0.9))
    mm = M[(M.p == p) & (M.sca == sca)].set_index('tag')
    vm = 1.0
    for j, t in enumerate(tg):
        for i, (k, lab) in enumerate(rows):
            im = st[f'{t}|{k}|2'][cut] if not k.startswith('over') else st[f'{t}|{k}']
            h = ax[i, j].imshow(100 * im, origin='lower', cmap='RdBu_r', vmin=-vm, vmax=vm)
            ax[i, j].set_xticks([]); ax[i, j].set_yticks([])
            if j == 0:
                ax[i, j].set_ylabel(lab, fontsize=8)
        r = mm.loc[t]
        ax[0, j].set_title(f'{t}\nδ=({r.gdx:+.3f},{r.gdy:+.3f})', fontsize=7)
    fig.colorbar(h, ax=ax, fraction=0.015, label='median R/F (% of star flux per px)')
    fig.suptitle(f'SCA {sca:02d}, pointing {p}: median residual (on − off) of the brightest third of '
                 f'isolated stars, ±{vm} %, time order', fontsize=10)
    fig.savefig(f'{fd}/stacks_sca{sca:02d}_p{p}.png', dpi=110, bbox_inches='tight')
    plt.close(fig)

# ---- 2. MONEY: median over the 18 SCAs, per pointing: raw vs global-corrected, bright tercile
for k, lab in (('peak', 'raw (integer peak)'), ('global', 'one shift per exposure removed'),
               ('star', 'per-star shift removed')):
    fig, ax = plt.subplots(3, len(ORDER), figsize=(1.5 * len(ORDER) + 1, 5.6))
    for i, p in enumerate((1, 2, 3)):
        for j, t in enumerate(ORDER):
            a = ax[i, j]; a.set_xticks([]); a.set_yticks([])
            st = [S[(p, s)][f'{t}|{k}|2'][cut] for s in range(1, 19) if (p, s) in S and f'{t}|{k}|2' in S[(p, s)]]
            if not st:
                a.set_axis_off(); continue
            h = a.imshow(100 * np.median(st, 0), origin='lower', cmap='RdBu_r', vmin=-0.6, vmax=0.6)
            if i == 0:
                a.set_title(t, fontsize=8)
            if j == 0:
                a.set_ylabel(f'pointing {p}', fontsize=9)
    fig.colorbar(h, ax=ax, fraction=0.015, label='median over SCAs of median R/F (%)')
    fig.suptitle(f'Bright-star residual, median over 18 SCAs: {lab}', fontsize=11)
    fig.savefig(f'{fd}/focalplane_stack_{k}.png', dpi=110, bbox_inches='tight')
    plt.close(fig)

# ---- 3. noise: per-star shift error vs the global shift and its error
ex = M[M.tag != 'off2-off1'].copy()
ex['g'] = np.hypot(ex.gdx, ex.gdy); ex['gerr'] = np.hypot(ex.gdx_err, ex.gdy_err) / np.sqrt(2)
fig, ax = plt.subplots(1, 3, figsize=(17, 5))
cc = ex.counts.replace(0, 30)
for lab, col, mk in (('per-star error, bright third', 'star_err_med', 'o'),
                     ('per-star error, all stars', 'star_err_med_all', 's'),
                     ('error of the global shift', 'gerr', '^'),
                     ('|global shift|', 'g', 'x')):
    med = ex.groupby('counts')[col].median()
    ax[0].plot(med.index.where(med.index > 0, 30), med.values, mk + '-', label=lab, ms=7)
ax[0].set(xscale='log', yscale='log', xlabel='LED counts (30 = off9)', ylabel='px',
          title='per-star centring is noise-dominated at high pedestal')
ax[0].legend(fontsize=8); ax[0].grid(alpha=.3, which='both')
for p in (1, 2, 3):
    g = ex[ex.p == p]
    ax[1].scatter(cc[g.index] * (1 + 0.08 * (p - 2)), g.z_rms_y, s=10, color=C[p], label=f'p{p} y')
    ax[1].scatter(cc[g.index] * (1 + 0.08 * (p - 2)), g.z_rms_x, s=10, color=C[p], marker='x')
ax[1].axhline(1, color='k', lw=.8)
ax[1].set(xscale='log', xlabel='LED counts', ylabel='robust rms of (δ_i − δ_global)/σ_i',
          title='bright stars: scatter about the global shift\n(o = y, x = x; 1 = pure noise)')
ax[1].legend(fontsize=8); ax[1].grid(alpha=.3)
for k, mk in (('peak', 'o'), ('global', 's'), ('star', '^')):
    med = M[M.tag != 'off2-off1'].groupby('counts')[f'{k}_chi_2'].median()
    ax[2].plot(np.where(med.index > 0, med.index, 30), med.values, mk + '-', label=k)
nul = M[M.tag == 'off2-off1']
for k, mk in (('peak', 'o'), ('global', 's'), ('star', '^')):
    ax[2].plot([20], [nul[f'{k}_chi_2'].median()], mk, mfc='none', ms=9, color='k')
ax[2].axhline(1, color='k', lw=.8)
ax[2].set(xscale='log', xlabel='LED counts (20 = off2−off1 null, open)', ylabel='rms(stack/noise), 9x9... core 7x7',
          title='how far the bright-star stack is from noise')
ax[2].legend(); ax[2].grid(alpha=.3)
fig.tight_layout(); fig.savefig(f'{fd}/centring_noise.png', dpi=110); plt.close(fig)

# ---- 4. aperture residual (flux change, the star-mode CRNL observable) per tercile
fig, ax = plt.subplots(1, 3, figsize=(16, 4.8), sharey=True)
for a, p in zip(ax, (1, 2, 3)):
    g = M[(M.p == p) & ~M.tag.isin(['off2-off1', 'off9'])]
    for b, mk in ((0, 'v'), (1, 's'), (2, '^')):
        for k, ls in (('peak', '-'), ('global', ':')):
            med = g.groupby('counts')[f'{k}_ap_{b}'].median() * 100
            q = g.groupby('counts')[f'{k}_ap_{b}'].agg(lambda v: 1.2533 * 1.4826 * np.median(np.abs(v - np.median(v))) / np.sqrt(len(v))) * 100
            a.errorbar(med.index * (1 + .05 * (b - 1)), med, q, fmt=mk + ls, color=f'C{b}',
                       label=f'{["faint", "mid", "bright"][b]} third, {k}' if p == 1 else None, alpha=1 if k == 'peak' else .6)
    for t, mk in (('off2-off1', '*'), ('off9', 'P')):
        gg = M[(M.p == p) & (M.tag == t)]
        if len(gg):
            for b in range(3):
                a.plot(30 if t == 'off9' else 20, 100 * gg[f'peak_ap_{b}'].median(), mk, color=f'C{b}', ms=9)
    a.axhline(0, color='k', lw=.8)
    a.set(xscale='log', xlabel='LED counts (20: off2−off1, 30: off9)', title=f'pointing {p}'); a.grid(alpha=.3)
ax[0].set_ylabel('median Σ_{r<3} R/F (%) = star flux change'); ax[0].legend(fontsize=7)
fig.suptitle('Star flux change on − off in the 3-px aperture, median over 18 SCAs (error = SCA scatter/√18)')
fig.tight_layout(); fig.savefig(f'{fd}/aperture_flux_change.png', dpi=110); plt.close(fig)

# ---- 5. global shift per exposure, all SCAs (common mode across the focal plane)
fig, ax = plt.subplots(2, 1, figsize=(12, 7), sharex=True)
for i, c in enumerate(('gdx', 'gdy')):
    for p in (1, 2, 3):
        tg = tags(p); g = M[M.p == p]
        for j, t in enumerate(tg):
            v = g[g.tag == t][c]
            ax[i].scatter(np.full(len(v), j) + (p - 2) * 0.22, v, s=8, color=C[p], alpha=.6,
                          label=f'p{p} (one dot per SCA)' if j == 0 and i == 0 else None)
    ax[i].axhline(0, color='k', lw=.8); ax[i].grid(alpha=.3); ax[i].set_ylabel(f'global {c[-1]} shift (px)')
ax[1].set_xticks(range(len(ORDER))); ax[1].set_xticklabels(ORDER, rotation=30)
ax[0].legend(fontsize=8)
ax[0].set_title('One shift per exposure (median of bright stars) — the same on all 18 SCAs: pointing')
fig.tight_layout(); fig.savefig(f'{fd}/global_shift_all_scas.png', dpi=110); plt.close(fig)

# printed summary
cols = ['gdx', 'gdy', 'gdx_err', 'star_err_med', 'star_err_med_all', 'z_rms_x', 'z_rms_y',
        'peak_chi_2', 'global_chi_2', 'star_chi_2']
print(M.groupby('tag')[cols].median().reindex(ORDER).round(4).to_string())
print('SCA-to-SCA rms of global shift per (p, tag):')
print(M.groupby(['p', 'tag'])[['gdx', 'gdy']].std().groupby('tag').median().reindex(ORDER).round(4).to_string())
for b in range(3):
    print('aperture R/F % tercile', b, M[~M.tag.isin(['off2-off1'])].groupby('counts')[[f'peak_ap_{b}', f'global_ap_{b}']].median().mul(100).round(3).to_string())
