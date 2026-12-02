"""Pass 27 F106 LOLO (one pointing) with its own polynomial pedestal vs the pass 34
3-dither lamp shape, and both vs pass 34 (reference run, 3 pointings combined).
Reads fit.json only (login node). Also draws the residual image delta - k*P
(delta_minus_pedestal_counts<N>.fits) of both pass 27 runs, binned 32x32.
usage: python scripts/lolo34/compare_pass27.py R27_POLY R27_PED34 R34_REF OUT_DIR [R27_HYBRID]"""
import json, glob, os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits

poly, ped, r34, out = sys.argv[1:5]
hyb = sys.argv[5] if len(sys.argv) > 5 else None
os.makedirs(out, exist_ok=True)
c44 = lambda a: 100 * (10 ** (4.4 * (a - 1)) - 1)


def load(run, tag):
    rows = []
    for f in sorted(glob.glob(f'{run}/*/sca_*/fit.json')):
        d = json.load(open(f))
        p = int(d['set'][-1]) if '_p' in d['set'] else 0
        ef = {e['exposure']: e for e in d.get('exposure_flux', [])}
        for m in ('star', 'pixel'):
            j = d['joint'][m]
            r = dict(run=tag, sca=d['sca'], p=p, mode=m, level='joint',
                     crnl=c44(j['alpha']), err=1013 * j['alpha_err'], chi2r=j['chi2r'],
                     off2=ef.get('off_2', {}).get('bright_pct', np.nan))
            for o in ('1', '2'):
                try:
                    r[f'crnl_off{o}'] = c44(d['off_exposure_fits'][o]['joint'][m]['alpha'])
                except (KeyError, TypeError):
                    r[f'crnl_off{o}'] = np.nan
            rows.append(r)
            for lv in d['levels']:
                rows.append(dict(run=tag, sca=d['sca'], p=p, mode=m, level=lv['counts'],
                                 P=lv['P_median'], crnl=c44(lv[m]['alpha']),
                                 err=1013 * lv[m]['alpha_err']))
    return pd.DataFrame(rows)


D = pd.concat([load(poly, 'p27 poly'), load(ped, 'p27 ped34'), load(r34, 'p34 ref')]
              + ([load(hyb, 'p27 hybrid')] if hyb else []))
D.to_csv(f'{out}/pass27_vs_34.csv', index=False)
J = D[D.level == 'joint']
# pass 34: combine the 3 pointings, error inflated by sqrt(chi2) of their disagreement
g = []
for (s, m), q in J[J.run == 'p34 ref'].groupby(['sca', 'mode']):
    w = 1 / q.err ** 2; mu = (w * q.crnl).sum() / w.sum()
    chi = ((q.crnl - mu) ** 2 * w).sum() / max(len(q) - 1, 1)
    g.append(dict(sca=s, mode=m, crnl34=mu, err34=np.sqrt(1 / w.sum() * max(chi, 1))))
G = pd.DataFrame(g)
W = J[J.run != 'p34 ref'].pivot_table(index=['sca', 'mode'], columns='run',
                                     values=['crnl', 'err']).reset_index()
W.columns = [' '.join(c).strip() for c in W.columns]
W = W.merge(G, on=['sca', 'mode'])
W.to_csv(f'{out}/per_sca.csv', index=False)

# --- money plot: per-SCA CRNL, three estimates
cols = {'p27 poly': '#d1495b', 'p27 ped34': '#00798c', 'p27 hybrid': '#edae49', 'p34': '#444444'}
fig, axes = plt.subplots(2, 1, figsize=(11, 8), sharex=True)
lines = []
for ax, m in zip(axes, ('star', 'pixel')):
    q = W[W['mode'] == m].sort_values('sca'); x = q.sca.values
    ax.errorbar(x - 0.2, q['crnl p27 poly'], q['err p27 poly'], fmt='o', c=cols['p27 poly'],
                label='pass 27, own polynomial pedestal')
    ax.errorbar(x, q['crnl p27 ped34'], q['err p27 ped34'], fmt='s', c=cols['p27 ped34'],
                label='pass 27, pass-34 3-dither lamp shape')
    if hyb:
        ax.errorbar(x + 0.1, q['crnl p27 hybrid'], q['err p27 hybrid'], fmt='^', c=cols['p27 hybrid'],
                    label='pass 27, pass-34 shape x own quadratic (hybrid)')
    ax.errorbar(x + 0.3, q.crnl34, q.err34, fmt='D', c=cols['p34'], mfc='none',
                label='pass 34 reference (3 pointings combined)')
    ax.axhline(0, c='k', lw=0.6)
    r1 = np.corrcoef(q['crnl p27 poly'], q.crnl34)[0, 1]
    r2 = np.corrcoef(q['crnl p27 ped34'], q.crnl34)[0, 1]
    r3 = np.corrcoef(q['crnl p27 hybrid'], q.crnl34)[0, 1] if hyb else np.nan
    ax.set_title(f'{m}: corr with pass 34 = {r1:.2f} poly / {r2:.2f} ped34 / {r3:.2f} hybrid; '
                 f'medians {q["crnl p27 poly"].median():+.2f} / {q["crnl p27 ped34"].median():+.2f} / '
                 f'{q["crnl p27 hybrid"].median() if hyb else np.nan:+.2f}, p34 {q.crnl34.median():+.2f}', fontsize=9)
    ax.set_ylabel('CRNL [% per 4.4 dex]')
    lines.append((m, r1, r2, q['crnl p27 poly'].median(), q['crnl p27 ped34'].median(),
                  q.crnl34.median(), np.std(q['crnl p27 ped34'] - q['crnl p27 poly']),
                  np.std(q['crnl p27 ped34'] - q.crnl34), np.std(q['crnl p27 poly'] - q.crnl34),
                  r3, q['crnl p27 hybrid'].median() if hyb else np.nan,
                  np.std(q['crnl p27 hybrid'] - q.crnl34) if hyb else np.nan))
axes[0].legend(fontsize=8); axes[1].set_xlabel('SCA'); axes[1].set_xticks(range(1, 19))
fig.suptitle('F106 count-rate non-linearity per SCA, LED 300-1200 (pass 27) / 300-3000 (pass 34)')
fig.tight_layout(); fig.savefig(f'{out}/crnl_per_sca.png', dpi=130)
pd.DataFrame(lines, columns=['mode', 'corr_poly_34', 'corr_ped_34', 'med_poly', 'med_ped',
                             'med_34', 'rms_ped-poly', 'rms_ped-34', 'rms_poly-34', 'corr_hyb_34', 'med_hyb', 'rms_hyb-34']
             ).to_csv(f'{out}/summary.csv', index=False)

# --- scatter pass 27 vs pass 34
fig, axes = plt.subplots(1, 2, figsize=(11, 5))
for ax, m in zip(axes, ('star', 'pixel')):
    q = W[W['mode'] == m]
    for t, mk in (('p27 poly', 'o'), ('p27 ped34', 's')) + ((('p27 hybrid', '^'),) if hyb else ()):
        ax.errorbar(q.crnl34, q[f'crnl {t}'], q[f'err {t}'], xerr=q.err34, fmt=mk, c=cols[t], label=t)
    lim = np.nanmax(np.abs(np.r_[q.crnl34, q['crnl p27 poly'], q['crnl p27 ped34']])) * 1.1
    ax.plot([-lim, lim], [-lim, lim], 'k:', lw=0.8); ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
    for _, r in q.iterrows():
        ax.annotate(int(r.sca), (r.crnl34, r['crnl p27 ped34']), fontsize=6)
    ax.set_xlabel('pass 34 CRNL [%/4.4 dex]'); ax.set_ylabel('pass 27 CRNL'); ax.set_title(m)
    ax.legend(fontsize=8)
fig.tight_layout(); fig.savefig(f'{out}/pass27_vs_pass34_scatter.png', dpi=130)

# --- per-level CRNL (median over SCAs)
L = D[(D.level != 'joint')].copy(); L['level'] = L.level.astype(int)
fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
for ax, m in zip(axes, ('star', 'pixel')):
    for t, c in (('p27 poly', cols['p27 poly']), ('p27 ped34', cols['p27 ped34']), ('p34 ref', '#444444'))\
            + ((('p27 hybrid', cols['p27 hybrid']),) if hyb else ()):
        q = L[(L.run == t) & (L['mode'] == m)].groupby('level').crnl
        ax.plot(q.median().index, q.median().values, 'o-', c=c, label=t)
        ax.fill_between(q.median().index, q.quantile(0.25), q.quantile(0.75), color=c, alpha=0.15)
    ax.set_xscale('log'); ax.axhline(0, c='k', lw=0.6)
    ax.set_xlabel('LED counts'); ax.set_ylabel('per-level CRNL [%/4.4 dex] (median, IQR)'); ax.set_title(m)
    ax.legend(fontsize=8)
fig.tight_layout(); fig.savefig(f'{out}/crnl_per_level.png', dpi=130)
L.groupby(['run', 'mode', 'level']).crnl.median().unstack().round(2).to_csv(f'{out}/per_level_median.csv')

# --- residual images delta - k*P, LED 1200, binned 32 px, all SCAs, both runs
def binimg(f):
    a = fits.getdata(f).astype(float)
    n = a.shape[0] // 32
    a = a[:n * 32, :n * 32].reshape(n, 32, n, 32)
    return np.nanmedian(a, axis=(1, 3))

RUNS = ((poly, 'poly'), (ped, 'ped34')) + (((hyb, 'hybrid'),) if hyb else ())
nr = len(RUNS)
fig, axes = plt.subplots(3 * nr, 6, figsize=(15, 7.5 * nr))
for i, s in enumerate(range(1, 19)):
    for j, (run, t) in enumerate(RUNS):
        ax = axes[(i // 6) * nr + j, i % 6]; ax.set_xticks([]); ax.set_yticks([])
        fs = glob.glob(f'{run}/*/sca_{s:02d}/delta_minus_pedestal_counts1200.fits')
        if not fs:
            continue
        im = ax.imshow(binimg(fs[0]), origin='lower', cmap='RdBu_r', vmin=-0.3, vmax=0.3)
        ax.set_title(f'SCA {s} {t}', fontsize=8)
fig.colorbar(im, ax=axes, shrink=0.5, label='Δ − k·P [DN/s], LED 1200 (P ≈ 120 DN/s), 32-px medians')
fig.suptitle('pass 27: residual after removing the pedestal (rows cycle: ' + ' / '.join(t for _, t in RUNS) + ')')
fig.savefig(f'{out}/residual_maps_1200.png', dpi=100)
print(pd.read_csv(f'{out}/summary.csv').round(3).to_string())
print(pd.read_csv(f'{out}/per_level_median.csv').to_string())
