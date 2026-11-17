# v1 vs v2 DIA comparison on SCA 02 (program 1055): same robust per-star rms as dia_compare.py
# (1.4826 MAD of F/median - 1 over the 720 exposures, per-pointing dither correction), for
#   v1 DIA (sca02/dia_test), v2 option A (sca02_v2/dia/dia_A_test), v2 option B (dia_B_test).
# Stars are matched v1 <-> v2 by detector position (x_nat, y_nat), 1 px.
#   python v1v2_compare.py <outdir>      -> <outdir>/v1v2_*.png, v1v2_summary.csv
import sys
from pathlib import Path
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.spatial import cKDTree

W = Path('/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work')
OUT = Path(sys.argv[1]); OUT.mkdir(parents=True, exist_ok=True)
m1 = pd.read_csv(W / 'sca02/master_sca02.csv')
m2 = pd.read_csv(W / 'sca02_v2/dia/master_sca02_v2.csv')
z1 = np.load(W / 'sca02/dia_test/lc/lightcurves.npz', allow_pickle=True)
zA = np.load(W / 'sca02_v2/dia/dia_A_test/lc/lightcurves.npz', allow_pickle=True)
zB = np.load(W / 'sca02_v2/dia/dia_B_test/lc/lightcurves.npz', allow_pickle=True)
assert list(z1['exps']) == list(zA['exps']) == list(zB['exps'])
point = np.array([e[16:19] + e[19:] for e in z1['exps']])

# --- match v1 measured stars to v2 stars measured in both A and B
i1 = z1['measured']; i2 = zA['measured']; assert set(i2) == set(zB['measured'])
t2 = cKDTree(np.c_[m2.x_nat.values[i2], m2.y_nat.values[i2]])
d, j = t2.query(np.c_[m1.x_nat.values[i1], m1.y_nat.values[i1]])
ok = d < 1.0
a1, a2 = i1[ok], i2[j[ok]]
# keep unique one-to-one pairs
_, u = np.unique(a2, return_index=True); a1, a2 = a1[u], a2[u]
print(f'v1 measured {len(i1)}, v2 measured {len(i2)}, matched (<1 px, unique) {len(a1)}')
fr = m1.flux_nat.values[a1] / m2.flux_nat.values[a2]
print(f'flux_nat v1/v2 (matched): median {np.median(fr):.3f}  rms-robust {1.4826*np.median(abs(fr-np.median(fr))):.3f}')
fn = m2.flux_nat.values[a2]
tile = (np.clip(m2.y_nat.values[a2] // 512, 0, 7) * 8 + np.clip(m2.x_nat.values[a2] // 512, 0, 7)).astype(int)
tn = {27: 'core 3_3', 29: 'intermediate 3_5', 54: 'outskirts 6_6'}

def rms(F, dither=True):
    F = F.astype(np.float64)
    R = F / np.nanmedian(F, 1)[:, None]
    if dither:
        for p in np.unique(point):
            k = point == p
            R[:, k] /= np.nanmedian(R[:, k], 1)[:, None]
    d = R - np.nanmedian(R, 1)[:, None]
    return 1.4826 * np.nanmedian(np.abs(d), 1), np.isfinite(F).mean(1)

def errmed(E, F):  # median reported fractional error per star
    return np.nanmedian(E.astype(np.float64) / np.abs(np.nanmedian(F.astype(np.float64), 1))[:, None], 1)

res = {}
for name, z, ids in (('v1', z1, a1), ('v2-A', zA, a2), ('v2-B', zB, a2)):
    F = z['F'][ids]; E = z['E'][ids]
    r, c = rms(F); res[name] = dict(rms=r, cov=c, err=errmed(E, F))
good = (res['v1']['cov'] > .8) & (res['v2-A']['cov'] > .8) & (res['v2-B']['cov'] > .8) & (fn > 30) & (fn < 5000)
print('stars with >80% coverage in all three, 30-5000 DN/s:', good.sum())
print('coverage mean (all matched):', {k: round(float(v['cov'].mean()), 3) for k, v in res.items()})

bins = [(30, 100), (100, 300), (300, 700), (700, 1500), (1500, 3000), (3000, 5000)]
rows = []
for t in [None] + list(np.unique(tile)):
    for lo, hi in bins:
        k = good & (fn >= lo) & (fn < hi) & ((tile == t) if t is not None else True)
        if k.sum() < 10: continue
        row = dict(tile='all' if t is None else tn.get(t, t), flux=f'{lo}-{hi}', n=int(k.sum()))
        for nme, v in res.items():
            row[f'rms_{nme}'] = float(np.median(v['rms'][k])); row[f'err_{nme}'] = float(np.median(v['err'][k]))
            row[f'n<1%_{nme}'] = int((v['rms'][k] < .01).sum()); row[f'n<2%_{nme}'] = int((v['rms'][k] < .02).sum())
        rows.append(row)
S = pd.DataFrame(rows); S.to_csv(OUT / 'v1v2_summary.csv', index=False)
pd.set_option('display.width', 250); print(S.to_string(index=False, float_format=lambda v: f'{v:.4f}'))

col = {'v1': '#2a6fdb', 'v2-A': '#d95926', 'v2-B': '#1f9d55'}
# money plot 1: rms vs flux per tile
tiles = [t for t in (27, 29, 54) if (good & (tile == t)).sum() > 20]
fig, axs = plt.subplots(1, len(tiles), figsize=(4.3 * len(tiles), 4.2), dpi=150, sharey=True, squeeze=False)
b = np.geomspace(30, 5000, 20); mid = np.sqrt(b[1:] * b[:-1])
for ax, t in zip(axs[0], tiles):
    k = good & (tile == t)
    for nme, v in res.items():
        ax.scatter(fn[k], 100 * v['rms'][k], s=1, color=col[nme], alpha=.15, lw=0, rasterized=True)
        med = [np.median(100 * v['rms'][k & (fn >= a) & (fn < c)]) if (k & (fn >= a) & (fn < c)).sum() > 10 else np.nan for a, c in zip(b[:-1], b[1:])]
        ax.plot(mid, med, color=col[nme], lw=2.2, label=nme)
    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_ylim(.2, 50); ax.grid(color='#ddd', lw=.5)
    ax.set_title(f'{tn.get(t, t)}  (n={k.sum()})', fontsize=9); ax.set_xlabel('flux_nat (DN/s)')
axs[0, 0].set_ylabel('rms per exposure (%), dither-corrected'); axs[0, 0].legend(frameon=False, fontsize=8)
fig.tight_layout(); fig.savefig(OUT / 'v1v2_rms_vs_flux.png')

# money plot 2: ratio of per-star rms, v2 / v1, vs flux
fig, ax = plt.subplots(1, 2, figsize=(9, 4), dpi=150, sharey=True)
for a_, nme in zip(ax, ('v2-A', 'v2-B')):
    q = res[nme]['rms'][good] / res['v1']['rms'][good]
    a_.scatter(fn[good], q, s=1, alpha=.1, color=col[nme], lw=0, rasterized=True)
    med = [np.median(q[(fn[good] >= a) & (fn[good] < c)]) if ((fn[good] >= a) & (fn[good] < c)).sum() > 10 else np.nan for a, c in zip(b[:-1], b[1:])]
    a_.plot(mid, med, 'k', lw=2); a_.axhline(1, color='#888', ls='--')
    a_.set_xscale('log'); a_.set_yscale('log'); a_.set_ylim(.2, 5); a_.set_xlabel('flux_nat (DN/s)'); a_.set_title(f'{nme} rms / v1 rms', fontsize=9)
    a_.grid(color='#ddd', lw=.5)
fig.tight_layout(); fig.savefig(OUT / 'v1v2_rms_ratio.png')

# plot 3: A vs B per-star rms, and reported-error / rms
fig, ax = plt.subplots(1, 2, figsize=(9, 4), dpi=150)
ax[0].scatter(100 * res['v2-A']['rms'][good], 100 * res['v2-B']['rms'][good], s=1, alpha=.1, color='k', lw=0, rasterized=True)
ax[0].plot([.1, 50], [.1, 50], color='#d95926'); ax[0].set_xscale('log'); ax[0].set_yscale('log'); ax[0].set_xlim(.2, 50); ax[0].set_ylim(.2, 50)
ax[0].set_xlabel('v2-A rms (%)'); ax[0].set_ylabel('v2-B rms (%)'); ax[0].grid(color='#ddd', lw=.5)
for nme, v in res.items():
    q = v['err'][good] / v['rms'][good]
    ax[1].hist(np.log10(q[np.isfinite(q) & (q > 0)]), bins=60, range=(-1.5, 1.5), histtype='step', color=col[nme], lw=1.8, label=f'{nme} (median {np.nanmedian(q):.2f})')
ax[1].set_xlabel('log10( median reported error / measured rms )'); ax[1].legend(frameon=False, fontsize=8)
fig.tight_layout(); fig.savefig(OUT / 'v1v2_A_vs_B_errors.png')

# usable stars (30-5000 DN/s, > 80 % coverage in every method): fraction below 1 % and 2 % rms
print('\nfraction of good stars with rms < 1% / < 2%:')
for nme, v in res.items():
    print(f'  {nme}: {(v["rms"][good] < .01).mean():.3f} / {(v["rms"][good] < .02).mean():.3f}')
