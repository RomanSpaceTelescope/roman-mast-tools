"""Summary plot of the 1006 L4 L-flat: star scatter before/after per filter (from the fit log)."""
import re, sys
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
log, out = sys.argv[1], sys.argv[2]
rows = {}
for l in open(log):
    m = re.search(r'(F\d+): star scatter \(robust\) ([\d.]+) -> ([\d.]+) mmag', l)
    if m: rows.setdefault(m[1], {})['all'] = (float(m[2]), float(m[3]))
    m = re.search(r'(F\d+): held_out_([AB]): ([\d.]+) -> ([\d.]+) mmag', l)
    if m: rows.setdefault(m[1], {})['ho' + m[2]] = (float(m[3]), float(m[4]))
fs = sorted(rows)
fig, ax = plt.subplots(figsize=(8, 4.5))
x = range(len(fs))
ax.bar([i - .2 for i in x], [rows[f]['all'][0] for f in fs], .4, label='no L-flat', color='0.7')
ax.bar([i + .2 for i in x], [rows[f]['all'][1] for f in fs], .4, label='with L-flat (deg 4)', color='C0')
ax.plot(list(x), [(rows[f]['hoA'][1] + rows[f]['hoB'][1]) / 2 for f in fs], 'k_', ms=18, mew=2, label='held-out half, with L-flat')
for i, f in enumerate(fs):
    a, b = rows[f]['all']; ax.text(i + .2, b + .5, f'{100 * (a - b) / a:.0f}%', ha='center', fontsize=8)
ax.set_xticks(list(x)); ax.set_xticklabels(fs); ax.set_ylabel('robust star scatter (mmag)')
ax.set_title('Program 1006, MAST L4 PSF fluxes: scatter of repeat star measurements')
ax.legend(frameon=False); fig.tight_layout(); fig.savefig(out, dpi=130)
