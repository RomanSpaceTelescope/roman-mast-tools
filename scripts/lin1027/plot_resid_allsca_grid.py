"""One figure, all 18 SCAs: count-rate change per read difference, raw vs linearity-corrected (no LaTeX).

usage: [NOTITLE=1] python scripts/lin1027/plot_resid_allsca_grid.py NPZ_DIR OUT.png [LABEL]
Per SCA: median over good superpixels of 100*(r_i / mean(r_3..r_N) - 1), raw (red) and corrected (blue, + central 95 % band).
"""
import sys, os, glob
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'text.usetex': False})
src, out = sys.argv[1], sys.argv[2]
LAB = sys.argv[3] if len(sys.argv) > 3 else 'PID 1027 RCS LED 6 flat'
NOTITLE = os.environ.get('NOTITLE', '0') == '1'

fig, axs = plt.subplots(3, 6, figsize=(20, 9.5), sharex=True, sharey=True)
for f in sorted(glob.glob(f'{src}/sca??.npz')):
    z = np.load(f); s = int(z['sca']); a = axs.flat[s - 1]; nd = z['rate_raw'].shape[0]
    g = (z['good_frac'] >= .5).ravel()
    R = z['rate_raw'].reshape(nd, -1)[:, g]; E = z['eps_corr'].reshape(nd, -1)[:, g]
    Er = R / np.nanmean(R[2:], 0) - 1
    Q = np.nanmedian(z['Q'].reshape(nd, -1)[:, g], 1)
    k = np.isfinite(E).mean(1) >= .8
    a.axvspan(0, Q[1] + .5 * (Q[2] - Q[1]), color='0.88')
    a.axhline(0, color='k', lw=.5)
    a.plot(Q[k], 100 * np.nanmedian(Er[k], 1), 'o-', ms=2.5, color='C3', label='raw (no linearity correction)')
    a.fill_between(Q[k], 100 * np.nanpercentile(E[k], 2.5, 1), 100 * np.nanpercentile(E[k], 97.5, 1), color='C0', alpha=.25,
                   label='after correction: central 95 % of superpixels')
    a.plot(Q[k], 100 * np.nanmedian(E[k], 1), 'o-', ms=2.5, color='C0', label='after correction: median superpixel')
    mx = np.nanmax(np.abs(100 * np.nanmedian(E[k][2:], 1)))
    a.text(.97, .95, f'SCA {s}\n{os.path.basename(str(z["lin_ref"])).replace("roman_wfi_linearity_", "lin ")}\n'
           f'max |median| = {mx:.2f} %', transform=a.transAxes, ha='right', va='top', fontsize=8.5,
           bbox=dict(fc='w', ec='0.7', alpha=.85))
    a.grid(alpha=.3)
axs[0, 0].set_ylim(-4, 5)
for a in axs[-1]: a.set_xlabel('accumulated signal (DN)')
for a in axs[:, 0]: a.set_ylabel('count-rate change (%)')
h, l = axs[0, 0].get_legend_handles_labels()
h.append(plt.Rectangle((0, 0), 1, 1, color='0.88')); l.append('read differences 1-2 (not in the reference mean)')
fig.legend(h, l, loc='lower center', ncol=4, fontsize=10, bbox_to_anchor=(.5, .035))
fig.text(.5, .01, f'Count-rate change = rate of a read difference / (mean rate of read differences 3-{nd}) - 1, '
         f'median over 128x128-pixel superpixels. A linear detector gives 0. Box: max |median| over differences 3-{nd}.',
         ha='center', fontsize=9.5, style='italic')
if not NOTITLE:
    fig.suptitle(f'{LAB}: all 18 WFI SCAs, raw vs linearity-corrected count rate along the ramp', fontsize=13)
fig.tight_layout(rect=(0, .08, 1, 1 if NOTITLE else .97)); fig.savefig(out, dpi=130); print(out)
