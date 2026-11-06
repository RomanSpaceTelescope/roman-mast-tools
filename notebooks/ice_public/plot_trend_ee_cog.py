"""Photometry change vs epoch, field median per filter, EE + curve-of-growth corrected.

Reads one roman-trend table (per filter x epoch rows; field = sca 0, cell_x -1) and
draws one panel per filter: % change vs the reference epoch against days since
EP3 P1, error bars = pct_err, segment 2 in a second colour. Decon 3 (solid grey) and
the PA change (dotted) are marked as in roman_ice_public_plots.py.

    python -I notebooks/ice_public/plot_trend_ee_cog.py TREND.csv OUT.png
"""
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

FILTERS = ('f062', 'f087', 'f106', 'f129', 'f146', 'f158', 'f184', 'f213')
DECON3_UTC = '2026-10-20T00:00'
PA_CHANGE_UTC = '2026-10-18T09:00'
MJD0 = np.datetime64('1858-11-17T00:00:00')


def mjd_of(utc):
    return (np.datetime64(utc[:16]) - MJD0) / np.timedelta64(1, 'D')


def main(csv, out):
    t = pd.read_csv(csv)
    t0 = t.mjd.min()
    field = t[(t.sca == 0) & (t.cell_x == -1)]
    fig, axes = plt.subplots(2, 4, figsize=(16, 7), sharex=True, sharey=True)
    for ax, f in zip(axes.flat, FILTERS):
        g = field[field['filter'] == f]
        for seg, s in g.groupby('segment'):
            s = s.sort_values('mjd')
            ax.errorbar(s.mjd - t0, s.pct, s.pct_err, fmt='o-', ms=4, lw=0.8,
                        color='C0' if seg == 1 else 'C9', label=f'segment {seg}')
        ax.axvline(mjd_of(DECON3_UTC) - t0, color='0.55', lw=0.9)
        ax.axvline(mjd_of(PA_CHANGE_UTC) - t0, color='0.55', lw=0.9, ls=':')
        ax.axhline(0, color='k', lw=0.5)
        ax.grid(alpha=0.3)
        ax.set_title(f.upper())
    for ax in axes[-1]:
        ax.set_xlabel('days since EP3 P1')
    for ax in axes[:, 0]:
        ax.set_ylabel('flux change (%)')
    axes[0, 0].legend(fontsize=8)
    fig.suptitle('1043 field median photometry change vs epoch, EE + curve-of-growth corrected '
                 '(aper_dumo, segments auto). Solid grey = decon 3, dotted = PA change')
    fig.tight_layout()
    fig.savefig(out, dpi=110)
    print(f'wrote {out}')


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
