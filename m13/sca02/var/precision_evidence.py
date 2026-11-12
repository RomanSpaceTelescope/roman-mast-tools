# Evidence for the quoted precision per 66 s exposure (search report, lc_r2.5_decontam): rms of the search selection
# (clean, iso, 200-5000 DN/s, > 80 % coverage, star/aperture light > 0.3), robust (1.4826 MAD of F/median - 1),
# raw and dither-corrected (each exposure divided by the star's median over the 10 exposures of its pointing,
# as m13_lc_tools.LC), with the median ERR-predicted noise. Right: the 64 per-tile medians per flux bin.
#   python precision_evidence.py [LCDIR] -> var/precision_evidence.png + .csv
import sys
from pathlib import Path
import numpy as np, pandas as pd, matplotlib, matplotlib.ticker; matplotlib.use('Agg'); import matplotlib.pyplot as plt
S = Path(__file__).resolve().parent.parent
LCD = Path(sys.argv[1]) if len(sys.argv) > 1 else S / 'phot/lc_r2.5_decontam'
m = pd.read_csv(S / 'master_sca02.csv'); fn = m.flux_nat.values
tile = (np.clip(m.y_nat // 512, 0, 7) * 8 + np.clip(m.x_nat // 512, 0, 7)).astype(int).values
z = np.load(LCD / 'lightcurves.npz', allow_pickle=True)
own = z['star_light'] / z['aperture_light']
pre = ((m.saturated.astype(str) != 'True') & (m.near_saturated.astype(str) != 'True') & (m.iso.astype(str) == 'True')).values \
      & (fn > 200) & (fn < 5000) & (own > 0.3)
idx = np.flatnonzero(pre)
F = z['F'][idx].astype(np.float64); E = z['E'][idx].astype(np.float64)
cov = np.isfinite(F).mean(1); keep = cov > 0.8
idx, F, E = idx[keep], F[keep], E[keep]
point = np.array([e[16:19] + e[19:] for e in z['exps']])
med = np.nanmedian(F, 1)
R = F / med[:, None]
Rd = R.copy()
for p in np.unique(point):
    k = point == p
    Rd[:, k] /= np.nanmedian(R[:, k], 1)[:, None]
rob = lambda X: 1.4826 * np.nanmedian(np.abs(X - np.nanmedian(X, 1)[:, None]), 1)
r_raw, r_dc = rob(R), rob(Rd)
err = np.nanmedian(E / med[:, None], 1)
f, t = fn[idx], tile[idx]
import asdf
with asdf.open('/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/l2_mast/F146_wfi02/r0105501001001004001_0001_wfi02_f146_cal.asdf', lazy_load=True) as af:
    ph = af['roman']['meta']['photometry']
ZP = -2.5 * np.log10(float(ph['conversion_megajanskys']) * float(ph['pixel_area']) * 1e6 / 3631)   # AB of 1 DN/s
AB = lambda v: ZP - 2.5 * np.log10(v)
mmag = lambda pct: 2.5 / np.log(10) * 10 * pct   # % -> mmag
BINS = ((300, 700), (700, 1500), (1500, 3000), (3000, 5000))
rows = []
for lo, hi in BINS:
    k = (f >= lo) & (f < hi)
    per_tile = [np.median(r_dc[k & (t == tt)]) for tt in range(64) if (k & (t == tt)).sum() >= 10]
    rows.append(dict(flux=f'{lo}-{hi}', ab=f'{AB(hi):.2f}-{AB(lo):.2f}', n=int(k.sum()), tiles=len(per_tile), rms_dc_tile_median=np.median(per_tile),
                     rms_dc_tile_min=np.min(per_tile), rms_dc_tile_max=np.max(per_tile), rms_dc_all=np.median(r_dc[k]),
                     rms_raw_all=np.median(r_raw[k]), err_all=np.median(err[k]), per_tile=per_tile))
T = pd.DataFrame(rows); T.drop(columns='per_tile').to_csv(S / 'var' / 'precision_evidence.csv', index=False)
print(T.drop(columns='per_tile').to_string(index=False, float_format=lambda v: f'{100*v:.3f} %' if v < 1 else f'{v:.0f}'))

fig, (a, b) = plt.subplots(1, 2, figsize=(12, 4.8), dpi=150, gridspec_kw=dict(width_ratios=[1.6, 1]))
a.scatter(AB(f), 100 * r_dc, s=0.6, color='#86b6ef', alpha=0.25, lw=0, rasterized=True, label=f'each star, dither-corrected ({len(f)} stars)')
bins = np.geomspace(200, 5000, 22); mid = np.sqrt(bins[1:] * bins[:-1])
binmed = lambda v: [np.median(100 * v[(f >= x) & (f < y)]) for x, y in zip(bins[:-1], bins[1:])]
a.plot(AB(mid), binmed(r_raw), color='#555555', lw=2, label='median, no dither correction')
a.plot(AB(mid), binmed(r_dc), color='#0d366b', lw=2, label='median, dither-corrected')
a.plot(AB(mid), binmed(err), color='#0d366b', lw=1.5, ls='--', label='median expected noise (pipeline ERR)')
for r, (lo, hi) in zip(rows, BINS):
    x = np.sqrt(lo * hi)
    a.plot([AB(lo), AB(hi)], [100 * r['rms_dc_tile_median']] * 2, color='#d95926', lw=3, solid_capstyle='butt')
    a.annotate(f"{100 * r['rms_dc_tile_median']:.2f} % ({mmag(100 * r['rms_dc_tile_median']):.1f} mmag)", (AB(x), 100 * r['rms_dc_tile_median']), xytext=(0, -14),
               textcoords='offset points', ha='center', fontsize=8, color='#8a2f0b')
a.plot([], [], color='#d95926', lw=3, label='quoted value: median of the 64 tile medians')
a.set(yscale='log', xlim=(AB(5000), AB(200)), ylim=(0.08, 5), xlabel=f'F146 AB magnitude (= {ZP:.2f} - 2.5 log10 DN/s)',
      ylabel='robust rms per 66 s exposure (%)')
a.set_yticks([0.1, 0.2, 0.5, 1, 2, 5]); a.set_yticklabels(['0.1', '0.2', '0.5', '1', '2', '5']); a.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
a.text(0.02, 0.03, 'Dither-corrected rms falls below ERR because each point is divided by a median of 10 that\nincludes itself (removes ~8 % of its own noise). Without the correction, static per-pointing\nterms add a floor of ~0.3 % (grey).', transform=a.transAxes, fontsize=6.5, color='#555555')
a.grid(color='#dddddd', lw=0.5, which='both'); a.legend(fontsize=7, frameon=False, loc='upper right', markerscale=10)
sa = a.secondary_yaxis('right', functions=(mmag, lambda v: v / mmag(1))); sa.set_ylabel('mmag'); sa.set_yticks([1, 2, 5, 10, 20, 50]); sa.set_yticklabels(['1', '2', '5', '10', '20', '50']); sa.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
a.set_title('Search selection: clean, isolated, own light > 0.3, > 80 % coverage', fontsize=9)
rng = np.random.default_rng(0)
for i, r in enumerate(rows):
    v = 100 * np.array(r['per_tile'])
    b.scatter(i + rng.uniform(-0.15, 0.15, len(v)), v, s=10, color='#2a78d6', alpha=0.7, lw=0)
    b.plot([i - 0.3, i + 0.3], [100 * r['rms_dc_tile_median']] * 2, color='#d95926', lw=3)
    b.text(i, 100 * r['rms_dc_tile_max'] * 1.08, f"{100 * r['rms_dc_tile_median']:.2f} % = {mmag(100 * r['rms_dc_tile_median']):.1f} mmag\n{r['n']} stars", ha='center', fontsize=6.5)
b.set(xticks=range(len(rows)), xticklabels=[f'{AB(hi):.2f}-{AB(lo):.2f}' for lo, hi in BINS], yscale='log', ylim=(0.1, 1.5),
      xlabel='F146 AB magnitude', ylabel='median rms of a 512-px tile (%)')
b.set_yticks([0.1, 0.2, 0.5, 1]); b.set_yticklabels(['0.1', '0.2', '0.5', '1']); b.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
b.grid(color='#dddddd', lw=0.5, axis='y'); b.set_title('One dot per tile (64 tiles; core tiles highest)', fontsize=9)
fig.suptitle(f'M13 SCA02 F146, 720 exposures, aperture r 2.5 px, {LCD.name}', fontsize=10)
fig.tight_layout(); fig.savefig(S / 'var' / 'precision_evidence.png')
