"""Grid the sampled 1084 sources; find cells covered by >=2 filters; plot."""
import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'serif'
D = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/analysis/overlap/'
t = pd.read_csv(D + 'radec_filter_sample.csv', names=['f', 'ra', 'dec']).dropna()
t = t[t.f.str.match(r'f\d{3}$')]
dec0 = 73.1; s = 0.04
t['i'] = ((t.ra - 264) * np.cos(np.radians(dec0)) / s).round().astype(int); t['j'] = ((t.dec - dec0) / s).round().astype(int)
g = t.groupby(['i', 'j']).f.agg(lambda x: tuple(sorted(set(x))))
n = g.map(len)
cells = pd.DataFrame({'n': n, 'fs': g.map(','.join)}).reset_index()
cells['ra'] = 264 + cells.i * s / np.cos(np.radians(dec0)); cells['dec'] = dec0 + cells.j * s
cells.to_csv(D + 'filter_coverage_cells.csv', index=False)
m = cells[cells.n >= 2]
print('filters:', sorted(t.f.unique()))
print('area >=1 filt %.2f deg2, >=2 %.2f, >=3 %.2f' % tuple((cells.n >= k).sum() * s**2 for k in (1, 2, 3)))
print('>=2 bbox RA %.2f-%.2f Dec %.2f-%.2f, centre %.3f %.3f' % (m.ra.min(), m.ra.max(), m.dec.min(), m.dec.max(), m.ra.mean(), m.dec.mean()))
print(m.fs.value_counts().head(8))
fig, ax = plt.subplots(figsize=(7, 6))
sc = ax.scatter(cells.ra, cells.dec, c=cells.n, s=18, marker='s', cmap='viridis', vmin=1, vmax=cells.n.max())
plt.colorbar(sc, label='number of filters'); ax.invert_xaxis(); ax.set_xlabel('RA [deg]'); ax.set_ylabel('Dec [deg]')
ax.set_title('PID 1084: imaging filter coverage (0.04° cells)'); fig.savefig(D + 'filter_coverage_map.png', dpi=150, bbox_inches='tight')
