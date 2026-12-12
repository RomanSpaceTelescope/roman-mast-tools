"""Overlap of Roman WFI imaging with the 1084 footprint, using each SCA as a 0.125 deg square (not just its centre).
Writes roman_epochs_1084.csv, the epoch timeline plot and the per-program overlap maps."""
import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'serif'
D = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/analysis/overlap/'; F = 'notes/figures/epochs1084/'
import os; os.makedirs(F, exist_ok=True)
c = pd.read_csv(D + 'filter_coverage_cells.csv'); s, dec0, h = 0.04, 73.1, 0.0625
cells = set(zip(c.i, c.j)); multi = set(zip(c.i[c.n >= 2], c.j[c.n >= 2]))
d = pd.read_csv(D + 'roman_epochs_raw.csv'); d = d[d.obs_id.str.match(r'r\d{13}')].copy()
d['pid'] = d.obs_id.str[1:6].astype(int); d['filt'] = d.filters.str.upper(); d = d[d.filt.str.match(r'F\d{3}$')]
d = d.sort_values('calib_level').drop_duplicates('obs_id', keep='last')
cd = np.cos(np.radians(dec0)); off = np.arange(-1, 2)   # 0.125 deg SCA ~ 3x3 cells of 0.04 deg
def foot(ra, de):
    i0 = round((ra - 264) * cd / s); j0 = round((de - dec0) / s)
    return {(i0 + a, j0 + b) for a in off for b in off}
d['cells'] = [foot(r, q) & cells for r, q in zip(d.s_ra, d.s_dec)]
d = d[d.cells.map(len) > 0]
rows = []
for (p, f), g in d.groupby(['pid', 'filt']):
    g = g.sort_values('t_min'); g = g.assign(ep=np.cumsum(np.r_[0, np.diff(g.t_min.values) > 2]))
    for e, x in g.groupby('ep'):
        u = set().union(*x.cells)
        rows.append(dict(pid=p, filt=f, epoch=e + 1, mjd=round(x.t_min.min(), 2), mjd_end=round(x.t_max.max(), 2),
                         date=(pd.Timestamp('1858-11-17') + pd.Timedelta(days=x.t_min.min())).strftime('%Y-%m-%d'),
                         n_exp=x.obs_id.str[:20].nunique(), texp=round(x.t_exptime.median(), 1),
                         overlap_deg2=round(len(u) * s**2, 3), overlap_multi_deg2=round(len(u & multi) * s**2, 3)))
e = pd.DataFrame(rows); e.to_csv(D + 'roman_epochs_1084.csv', index=False)
pd.set_option('display.width', 200); print(e.to_string(index=False))
# per-program totals
t = d.groupby('pid').apply(lambda g: pd.Series(dict(filters=','.join(sorted(g.filt.unique())),
      overlap_deg2=len(set().union(*g.cells)) * s**2, first=g.t_min.min(), last=g.t_max.max(),
      n_epochs=e[e.pid == g.name].groupby('filt').size().sum())))
print(t.to_string())
# money plot 1: timeline
cols = dict(F062='#7b3294', F087='#2c7bb6', F106='#00a6ca', F129='#00ccbc', F146='#90eb9d', F158='#f9d057', F184='#f29e2e', F213='#d7191c')
pids = sorted(e.pid.unique(), key=lambda p: (p != 1084, p)); fig, ax = plt.subplots(figsize=(10, 4.5))
fl = sorted(cols); dy = np.linspace(-0.35, 0.35, len(fl))
for k, p in enumerate(pids):
    for _, r in e[e.pid == p].iterrows():
        y = k + dy[fl.index(r.filt)]
        ax.scatter(pd.Timestamp(r.date), y, s=20 + 300 * r.overlap_deg2, c=cols[r.filt], edgecolor='k', lw=0.4, zorder=3)
ax.set_yticks(range(len(pids))); ax.set_yticklabels([f'PID {p}' for p in pids]); ax.invert_yaxis(); ax.grid(alpha=0.3)
for f in fl: ax.scatter([], [], c=cols[f], label=f, edgecolor='k', lw=0.4)
ax.legend(ncol=8, fontsize=8, loc='upper center', bbox_to_anchor=(0.5, -0.12)); ax.set_title('Roman WFI imaging epochs overlapping the PID 1084 footprint (marker size ∝ overlap area)')
fig.savefig(F + 'epochs_timeline.png', dpi=150, bbox_inches='tight')
# money plot 2: footprints per program on the 1084 map
others = [p for p in pids if p != 1084]; n = len(others); fig, axs = plt.subplots(2, (n + 1) // 2, figsize=(4 * ((n + 1) // 2), 7.5), sharex=True, sharey=True)
for ax, p in zip(axs.flat, others):
    ax.scatter(c.ra, c.dec, c=c.n, s=6, marker='s', cmap='Greys', vmin=0, vmax=6)
    g = d[d.pid == p]
    for f in fl:
        u = set().union(*g.cells[g.filt == f]) if (g.filt == f).any() else set()
        if u:
            i, j = np.array(list(u)).T; ax.scatter(264 + i * s / cd, dec0 + j * s, s=6, marker='s', c=cols[f], alpha=0.5, label=f)
    ax.set_title(f'PID {p}: ' + ','.join(sorted(g.filt.unique())), fontsize=9); ax.legend(fontsize=6, markerscale=2)
for ax in axs.flat[n:]: ax.axis('off')
axs.flat[0].invert_xaxis(); fig.supxlabel('RA [deg]'); fig.supylabel('Dec [deg]')
fig.suptitle('Other Roman programs on the PID 1084 footprint (grey = number of 1084 filters)'); fig.savefig(F + 'overlap_maps.png', dpi=140, bbox_inches='tight')
