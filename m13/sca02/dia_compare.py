# DIA vs aperture light curves on the DIA test tiles: robust rms per exposure (1.4826 MAD of F/median - 1) per tile
# and flux bin, for all stars (> 80 % coverage in both) and the search selection (clean, iso, star/aperture light > 0.3);
# number of stars below 1 % / 2 % rms. Optional dither correction as m13_lc_tools (divide by the per-pointing median).
#   M13_DIA=dia_test python dia_compare.py -> <dia>/compare_tiles.csv, compare_rms.png
import os
from pathlib import Path
import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
S = Path(__file__).resolve().parent
DIA = S / os.environ.get('M13_DIA', 'dia')
APER = S / os.environ.get('M13_APER', 'phot/lc_r2.5_decontam')
m = pd.read_csv(S / 'master_sca02.csv')
fn = m.flux_nat.values
tile = (np.clip(m.y_nat // 512, 0, 7) * 8 + np.clip(m.x_nat // 512, 0, 7)).astype(int).values
clean = ~(m.saturated.astype(str) == 'True').values & ~(m.near_saturated.astype(str) == 'True').values
iso = (m.iso.astype(str) == 'True').values
zd = np.load(DIA / 'lc' / 'lightcurves.npz', allow_pickle=True); ids = zd['measured']
za = np.load(APER / 'lightcurves.npz', allow_pickle=True)
assert list(zd['exps']) == list(za['exps'])
exps = zd['exps']; point = np.array([e[16:19] + e[19:] for e in exps])
own = za['star_light'][ids] / za['aperture_light'][ids]

def rms(F, dither):
    F = F.astype(np.float64)
    R = F / np.nanmedian(F, 1)[:, None]
    if dither:
        for p in np.unique(point):
            k = point == p
            R[:, k] /= np.nanmedian(R[:, k], 1)[:, None]
    d = R - np.nanmedian(R, 1)[:, None]
    return 1.4826 * np.nanmedian(np.abs(d), 1), np.isfinite(F).mean(1)

rows = []
out = {}
for dither in (False, True):
    rd, cd = rms(zd['F'][ids], dither); ra, ca = rms(za['F'][ids], dither)
    out[dither] = (rd, ra)
    ok = (cd > 0.8) & (ca > 0.8) & (fn[ids] > 30) & (fn[ids] < 5000)
    for t in np.unique(tile[ids]):
        for sel_name, sel in (('all', ok), ('search_sel', ok & clean[ids] & iso[ids] & (own > 0.3))):
            for lo, hi in ((30, 100), (100, 300), (300, 700), (700, 1500), (1500, 3000), (3000, 5000)):
                k = sel & (tile[ids] == t) & (fn[ids] >= lo) & (fn[ids] < hi)
                if k.sum() < 10:
                    continue
                rows.append(dict(tile=f'{t // 8}_{t % 8}', dither=dither, stars=sel_name, flux=f'{lo}-{hi}', n=int(k.sum()),
                                 rms_dia=np.median(rd[k]), rms_aper=np.median(ra[k]),
                                 n_below1_dia=int((rd[k] < 0.01).sum()), n_below1_aper=int((ra[k] < 0.01).sum())))
t = pd.DataFrame(rows); t.to_csv(DIA / 'compare_tiles.csv', index=False)
pd.set_option('display.width', 200)
print(t[t.dither].to_string(index=False, float_format=lambda v: f'{v:.4f}'))
# usable stars per tile: rms < 1 % / 2 %, 30-5000 DN/s, unsaturated, > 80 % coverage (any isolation)
rd, ra = out[True]
for tt in np.unique(tile[ids]):
    k = (tile[ids] == tt) & (fn[ids] > 30) & (fn[ids] < 5000) & ~(m.saturated.astype(str) == 'True').values[ids]
    print(f'tile {tt // 8}_{tt % 8}: unsaturated 30-5000 DN/s {k.sum()}; rms < 1 %: DIA {(k & (rd < .01)).sum()} aper {(k & (ra < .01)).sum()}; '
          f'< 2 %: DIA {(k & (rd < .02)).sum()} aper {(k & (ra < .02)).sum()}; search selection {(k & clean[ids] & iso[ids] & (own > .3)).sum()}')
fig, axs = plt.subplots(1, 3, figsize=(12, 4), dpi=150, sharey=True)
for ax, tt in zip(axs, np.unique(tile[ids])):
    k = (tile[ids] == tt) & (fn[ids] > 10) & (fn[ids] < 5000)
    ax.scatter(fn[ids][k], 100 * ra[k], s=1, color='#9ec5f4', alpha=0.4, lw=0, label='aperture r 2.5 (decontam)', rasterized=True)
    ax.scatter(fn[ids][k], 100 * rd[k], s=1, color='#d95926', alpha=0.4, lw=0, label='difference imaging', rasterized=True)
    b = np.geomspace(10, 5000, 25); mid = np.sqrt(b[1:] * b[:-1])
    for v, col in ((ra, '#184f95'), (rd, '#8a2f0b')):
        med = [np.median(100 * v[k & (fn[ids] >= a) & (fn[ids] < c)]) if (k & (fn[ids] >= a) & (fn[ids] < c)).sum() > 10 else np.nan
               for a, c in zip(b[:-1], b[1:])]
        ax.plot(mid, med, color=col, lw=2)
    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_ylim(0.1, 100); ax.grid(color='#dddddd', lw=0.5)
    ax.set_title(f'tile {tt // 8}_{tt % 8} ({ {27: "core", 29: "intermediate", 54: "outskirts"}.get(tt, "") })', fontsize=9)
    ax.set_xlabel('flux_nat (DN/s)')
axs[0].set_ylabel('rms per exposure (%), dither-corrected'); axs[0].legend(fontsize=7, markerscale=8, frameon=False)
fig.tight_layout(); fig.savefig(DIA / 'compare_rms.png')
