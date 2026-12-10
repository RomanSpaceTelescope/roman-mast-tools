"""Money plot: 1084 filter-coverage map + overlapping datasets found so far."""
import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'serif'
D = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/analysis/overlap/'
c = pd.read_csv(D + 'filter_coverage_cells.csv'); dc = pd.read_csv(D + 'direct_checks.csv')
fig, ax = plt.subplots(figsize=(8, 6))
sc = ax.scatter(c.ra, c.dec, c=c.n, s=14, marker='s', cmap='Greys', vmin=0, vmax=5.5)
cb = plt.colorbar(sc, label='number of Roman filters (1084)')
ax.plot(264.15, 72.53, marker='*', ms=20, mfc='gold', mec='k', ls='', label='PSZ1 G103.50+31.36 (11 Swift pointings)')
ax.plot([263.939, 261.989, 265.998], [72.559, 72.560, 72.562], 'c^', mec='k', ms=8, ls='', label='Swift slew pointings')
sd = pd.to_numeric(dc.SDSS_dr18, errors='coerce')
ax.scatter(dc.ra[sd > 0], dc.dec[sd > 0], s=90, facecolors='none', edgecolors='tab:blue', lw=2, label='SDSS: yes')
ax.scatter(dc.ra[sd == 0], dc.dec[sd == 0], s=90, marker='x', c='tab:red', lw=2, label='SDSS: no')
ax.scatter(dc.ra[sd.isna()], dc.dec[sd.isna()], s=90, marker='o', facecolors='none', edgecolors='0.6', lw=1.5, ls='--', label='SDSS: timed out')
ax.plot(dc.ra, dc.dec, '.', c='tab:green', ms=5, label='PS1 + Legacy DR10 + 2MASS: all 9 yes')
ax.invert_xaxis(); ax.set_xlabel('RA [deg]'); ax.set_ylabel('Dec [deg]')
ax.annotate('NEP (6.9°) and Euclid DFN,\nAKARI, H20, JWST TDF (7.4°) →', xy=(0.98, 0.03), xycoords='axes fraction', ha='right', fontsize=9)
ax.set_title('PID 1084 PFAC deep field: what else covers the multi-filter area')
ax.legend(fontsize=8, loc='upper left'); fig.savefig('/home/mrizzo/roman-mast-tools/notes/figures/overlap1084/overlap_money_plot.png', dpi=150, bbox_inches='tight')
