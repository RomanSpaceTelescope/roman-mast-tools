"""rms_robust vs flux_ref for the --fmin 50 exports (STARS HDU only)."""
import sys
from pathlib import Path
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.table import Table
plt.rcParams['font.family'] = 'serif'
D = Path('/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/export_lc')
fig, ax = plt.subplots(1, 3, figsize=(13, 4.2), sharey=True)
bins = np.geomspace(50, 5000, 21); xc = np.sqrt(bins[1:] * bins[:-1])
for a, k in zip(ax, ['ep1_v2A', 'ep1_v2B', 'ep2_v3B']):
    t = Table.read(D / f'm13_{k}_f146_lightcurves_fmin50.fits', hdu='STARS')
    f, r, s = np.asarray(t['flux_ref']), np.asarray(t['rms_robust']), np.asarray(t['in_search'])
    a.scatter(f[~s], r[~s], s=0.3, c='tab:orange', alpha=0.15, rasterized=True, label='new (50–200 DN/s)')
    a.scatter(f[s], r[s], s=0.3, c='tab:blue', alpha=0.15, rasterized=True, label='already exported (>200)')
    med = [np.nanmedian(r[(f > lo) & (f <= hi)]) for lo, hi in zip(bins[:-1], bins[1:])]
    a.plot(xc, med, 'k-', lw=2, label='median')
    a.axvline(200, color='k', ls='--', lw=1)
    a.set_xscale('log'); a.set_yscale('log'); a.set_ylim(2e-3, 0.3)
    a.set_title(f'{k}: {s.sum()} + {(~s).sum()} new'); a.set_xlabel('flux_ref (DN/s)')
    for lo in (50, 100, 200):
        m = (f > lo) & (f <= 2 * lo); print(k, lo, 2 * lo, m.sum(), f'{np.nanmedian(r[m]):.4f}')
ax[0].set_ylabel('robust rms of relative light curve'); ax[0].legend(markerscale=20, fontsize=8, loc='upper right')
fig.tight_layout(); fig.savefig('notes/figures/m13_export/rms_vs_flux_fmin50.png', dpi=130)
