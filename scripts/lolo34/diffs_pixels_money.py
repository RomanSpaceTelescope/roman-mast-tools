"""Money plot: panel (a) of P1_eps_vs_Q.png on its own.

usage: python scripts/lolo34/diffs_pixels_money.py FIGDIR/eps_summary.json OUT.png

Rate error vs charge already in the pixel, eps(Q), for lamp-only pixels and star peak / side / corner
pixels (pass 27 F106, 18 SCAs, all exposures). Bins below Q_MIN are left out: there each curve's
lowest bin holds only the first differences of its faintest pixels, where the median estimator is biased.
"""
import sys, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

Q_MIN = 100
src, out = sys.argv[1:3]
s = json.load(open(src))
q = np.array(s['Q_centres'])
m = q >= Q_MIN

fig, ax = plt.subplots(figsize=(8.5, 5.2))
ax.axvspan(1.5e4, 8e4, color='0.93', zorder=0)
ax.plot(q[m], np.array(s['sky_all'], float)[m], '-', color='k', lw=4, alpha=.35,
        label='lamp-only pixels (8–12 px annulus, LED 300–1200)')
for key, c, lab in (('peak_all', 'C3', 'star peak pixel'),
                    ('side_all', 'C0', 'star side neighbours (4)'),
                    ('corner_all', 'C2', 'star corner neighbours (4)')):
    ax.plot(q[m], np.array(s[key], float)[m], 'o-', ms=4, lw=1.5, color=c, label=lab)
ax.axhline(0, color='k', lw=.5)
ax.set_xscale('log'); ax.set_xlim(90, 8e4); ax.set_ylim(-10.5, 2.5)
ax.grid(alpha=.3, which='both', lw=.4)
ax.set_xlabel('charge already in the pixel, Q (DN)')
ax.set_ylabel('rate error ε(Q) in each difference (%)')
ax.set_title('Linearity-corrected ramps still have a charge-dependent rate error\n'
             'Pass 27 F106, 18 SCAs, 56 k isolated stars, all lamp levels and exposures', fontsize=11)
ax.text(1.6e4, 1.6, 'beyond the lamp-only range:\nroll-off towards full well', fontsize=8.5, va='top')
ax.text(130, -2.0, '±1 % wiggle, same for lamp-only\nand star pixels (up to 1.5×10⁴ DN)', fontsize=8.5)
ax.legend(fontsize=8.5, loc='lower left')
fig.text(0.99, 0.01, 'rate_i = r_pixel × (1 + ε(Q_i)); each curve shifted to match the lamp-only one where they overlap',
         ha='right', fontsize=7, color='0.4')
fig.tight_layout(); fig.savefig(out, dpi=150)
print('wrote', out)
