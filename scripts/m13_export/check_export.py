"""Read the exported FITS back (no other inputs) and make the check / money plots.

    python -I scripts/m13_export/check_export.py OUTDIR
Panels: (top) rms vs flux of the three versions from STARS; (bottom) light curves of stars seen in both epochs
(EP1 v2-A, EP1 v2-B, EP2 v3-B, joined through m13_xmatch_ep1_ep2.fits).
"""
import sys
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.table import Table

plt.rcParams.update({'font.family': 'serif', 'font.size': 10})
D = Path('/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/export_lc')
OUT = Path(sys.argv[1]); OUT.mkdir(parents=True, exist_ok=True)
VER = [('ep1_v2A', 'EP1 v2-A', '#4C72B0'), ('ep1_v2B', 'EP1 v2-B', '#DD8452'), ('ep2_v3B', 'EP2 v3-B', '#55A868')]
# EP1 id -> notes (m13_sca14_ep2_v2 join section)
TARGETS = [(78336, 'EB, eclipses in both epochs'), (219210, '3-5 % flat dip in both epochs'),
           (391329, 'probable EB')]

H = {k: fits.open(D / f'm13_{k}_f146_lightcurves.fits', memmap=True) for k, _, _ in VER}
S = {k: Table(H[k]['STARS'].data) for k in H}
T = {k: Table(H[k]['TIMES'].data) for k in H}
X = Table.read(D / 'm13_xmatch_ep1_ep2.fits')

fig = plt.figure(figsize=(11, 3.4 + 2.2 * len(TARGETS)))
gs = fig.add_gridspec(1 + len(TARGETS), 2, height_ratios=[1.5] + [1] * len(TARGETS), width_ratios=[1, 1])
ax = fig.add_subplot(gs[0, :])
bins = np.geomspace(200, 5000, 14); xc = np.sqrt(bins[1:] * bins[:-1])
lines = []
for k, lab, col in VER:
    s = S[k]; ib = np.digitize(s['flux_ref'], bins)
    med = [np.nanmedian(s['rms_robust'][ib == b]) * 100 for b in range(1, len(bins))]
    ax.plot(xc, med, 'o-', color=col, label=f'{lab} ({len(s):,} stars, {len(T[k])} exp)')
    lines.append(f'{lab}: ' + ', '.join(f'{x:.0f}:{m:.2f}' for x, m in zip(xc, med)))
ax.set(xscale='log', yscale='log', xlabel='reference flux (F146 DN/s)', ylabel='median robust rms per exposure (%)',
       title='Exported M13 light curves, clean set (read back from the FITS files)')
ax.legend(); ax.grid(alpha=.3, which='both')

for r, (e1, note) in enumerate(TARGETS, start=1):
    row = X[X['ep1_star_id'] == e1]
    e2 = int(row['ep2_star_id'][0]) if len(row) else None
    for c, keys in enumerate([('ep1_v2A', 'ep1_v2B'), ('ep2_v3B',)]):
        a = fig.add_subplot(gs[r, c])
        for k in keys:
            sid = e1 if k.startswith('ep1') else e2
            lab, col = [(l, cc) for kk, l, cc in VER if kk == k][0]
            w = np.flatnonzero(S[k]['star_id'] == sid) if sid is not None else []
            if len(w) == 0:
                a.text(.5, .5, f'{lab}: #{sid} not in export', transform=a.transAxes, ha='center'); continue
            i = int(w[0]); f = H[k]['FLUX'].section[i, :] / S[k]['flux_median'][i]
            t = T[k]['t_hours']
            a.plot(t, f, '.', ms=1.5, color=col, alpha=.35)
            nb = 6; n = len(t) // nb * nb
            a.plot(t[:n].reshape(-1, nb).mean(1), np.nanmean(f[:n].reshape(-1, nb), 1), '-', color=col, lw=1.2,
                   label=f'{lab} #{sid}')
        a.set(ylim=(0.6, 1.15), xlabel='hours since first exposure' if r == len(TARGETS) else None, ylabel='F / median')
        a.legend(loc='lower left', fontsize=8); a.grid(alpha=.3)
        if c == 0:
            a.set_title(f'EP1 #{e1}: {note}', fontsize=9, loc='left')
fig.tight_layout()
fig.savefig(OUT / 'export_check.png', dpi=150)
print('\n'.join(lines))
for k in H:
    print(k, H[k][0].header['NSTAR'], H[k][0].header['NEXP'], 'candidates', int((S[k]['cand_rank'] > 0).sum()))
print('xmatch rows', len(X))
