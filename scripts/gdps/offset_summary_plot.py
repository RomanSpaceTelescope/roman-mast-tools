#!/usr/bin/env python
"""Summary of order-0 / order-1 stacked x offsets (data - GDPS model) per 1088 grism exposure and SCA.
Numbers are the printed output of scripts/gdps/offset_2d.py (2026-12-16); n = stamps stacked."""
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
rows = [  # exp, sca, o0 dx, o0 dy, n0, o1 dx, n1
    ('0001', 2, 13, -3, 16, 10, 23), ('0001', 10, 12, -3, 17, 9, 23), ('0001', 16, 11, -1, 27, 9, 28),
    ('0005', 2, 13, -2, 16, 10, 23), ('0005', 10, 12, -2, 17, 9, 23),
    ('0020', 2, 1, 9, 22, -1, 34), ('0020', 10, 1, 10, 20, -1, 25),
    ('0040', 2, -3, -37, 15, 3, 20), ('0040', 10, 6, -24, 1, 4, 10)]
plt.rcParams['font.family'] = 'serif'
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
ex = sorted({r[0] for r in rows}); col = dict(zip(ex, ['C0', 'C1', 'C2', 'C3']))
for r in rows:
    i = ex.index(r[0]) + (r[1] - 9) * 0.015
    ax[0].plot(i, r[2], 'o', c=col[r[0]], ms=4 + r[4] / 4); ax[0].plot(i, r[5], 's', mfc='none', c=col[r[0]], ms=8)
    if r[4] > 5: ax[1].plot(r[2], r[3], 'o', c=col[r[0]], ms=4 + r[4] / 4); ax[1].annotate(f'{r[0]}/SCA{r[1]}', (r[2], r[3]), fontsize=7)
ax[0].set_xticks(range(len(ex))); ax[0].set_xticklabels(ex); ax[0].axhline(0, c='k', lw=.5)
ax[0].set_xlabel('1088 grism exposure (0001 and 0005 = same pointing)'); ax[0].set_ylabel('data - model x offset [px]')
ax[0].set_title('filled: order 0 (compact), open: order 1 trace')
ax[1].axhline(0, c='k', lw=.5); ax[1].axvline(0, c='k', lw=.5)
ax[1].set_xlabel('order-0 dx [px]'); ax[1].set_ylabel('order-0 dy [px]'); ax[1].set_title('order-0 2-D offset (n>5 stamps)')
fig.tight_layout(); fig.savefig('notes/figures/gdps/offset_vs_exposure_1088.png', dpi=130)
