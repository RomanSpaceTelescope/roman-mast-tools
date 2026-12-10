"""Standalone version of the linearity-residual example figure (one SCA, one superpixel).

usage: [NOTITLE=1] python scripts/lin1027/plot_resid_example_standalone.py NPZ_DIR OUT.png [SCA=1|all] [LABEL]
SCA=all: one figure per SCA, OUT.png -> OUT_scaNN.png. NOTITLE=1: drop the two-line suptitle.
Reads NPZ_DIR/sca??.npz from superpix_resid.py. No repo imports, no LaTeX; the figure explains itself.

Definitions used in the figure:
  read difference i = (read i+1) - (read i); its count rate r_i = difference / frame time.
  reference rate    = mean of r_i over differences 3..N (the first two are left out: first-read effect).
  rate change (%)   = 100 * (r_i / reference rate - 1).  A perfectly linear detector gives 0 everywhere.
"""
import sys, os
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif', 'text.usetex': False})

src, out = sys.argv[1], sys.argv[2]
ARG = sys.argv[3] if len(sys.argv) > 3 else '1'
LAB = sys.argv[4] if len(sys.argv) > 4 else 'PID 1027 RCS LED 6 flat'
NOTITLE = os.environ.get('NOTITLE', '0') == '1'
import glob


def plot(EX, out):
    z = dict(np.load(f'{src}/sca{EX:02d}.npz'))
    lin = os.path.basename(str(z['lin_ref']))
    nd = z['rate_raw'].shape[0]
    good = z['good_frac'] >= 0.5

    # typical superpixel: max residual (diffs 3..N) closest to the SCA median
    mc = 100 * np.nanmax(np.abs(z['eps_corr'][2:]), 0); mc[~good] = np.nan
    k = np.unravel_index(np.nanargmin(np.abs(mc - np.nanmedian(mc))), mc.shape)
    rr, rc, Q = (z[n][:, k[0], k[1]] for n in ('rate_raw', 'rate_corr', 'Q'))
    ok = np.isfinite(rc); rr, rc, Q = rr[ok], rc[ok], Q[ok]
    tm = z['tm'][:ok.sum() + 1]; dt = np.diff(tm); t = tm - tm[0]
    Sr = np.concatenate([[0], np.cumsum(rr * dt)]); Sc = np.concatenate([[0], np.cumsum(rc * dt)])
    ref = f'mean rate of read differences 3-{nd}'
    excl = Q[1] + 0.5 * (Q[2] - Q[1])

    fig, axs = plt.subplots(1, 3, figsize=(18, 5.8))
    a = axs[0]
    for S, r, lab, c in [(Sr, rr, 'raw (no linearity correction)', 'C3'), (Sc, rc, 'after linearity correction', 'C0')]:
        a.plot(t, S, 'o', color=c, ms=4, label=lab)
        a.plot(t, r[2:5].mean() * t, '--', color=c, lw=1, label='straight line at early count rate')
    a.set(xlabel='time since first read (s)', ylabel='accumulated signal (DN)',
          title=f'(a) up-the-ramp signal, one {int(z["spx"])}x{int(z["spx"])}-pixel superpixel')
    a.legend(fontsize=8)

    a = axs[1]
    a.plot(Q, 100 * (rr / np.nanmean(rr[2:]) - 1), 'o-', color='C3', label='raw')
    a.plot(Q, 100 * (rc / np.nanmean(rc[2:]) - 1), 'o-', color='C0', label='after linearity correction')
    a.axhline(0, color='k', lw=.5)
    a.axvspan(0, excl, color='0.85', label='read differences 1-2 (not in the reference mean)')
    a.set(xlabel='accumulated signal at this read difference (DN)',
          ylabel='count-rate change vs. reference (%)', title='(b) same superpixel: count rate per read difference')
    a.legend(fontsize=8)

    a = axs[2]
    E = z['eps_corr'].reshape(nd, -1)[:, good.ravel()]
    Qa = np.nanmedian(z['Q'].reshape(nd, -1), 1)
    kc = np.isfinite(E).mean(1) >= .8; E, Qa = E[kc], Qa[kc]
    a.fill_between(Qa, 100 * np.nanpercentile(E, 2.5, 1), 100 * np.nanpercentile(E, 97.5, 1), color='C0', alpha=.25,
                   label='central 95 % of superpixels')
    a.plot(Qa, 100 * np.nanmedian(E, 1), 'o-', color='C0', label=f'median of {E.shape[1]} superpixels')
    a.plot(Q, 100 * z['eps_corr'][:, k[0], k[1]][ok], 'k.--', lw=.7, label='superpixel shown in (a) and (b)')
    a.axhline(0, color='k', lw=.5); a.axvspan(0, excl, color='0.85')
    a.set(xlabel='accumulated signal at this read difference (DN)', ylabel='count-rate change vs. reference (%)',
          title=f'(c) after correction: all superpixels of SCA {EX}', ylim=(-1.5, 1.5))
    a.legend(fontsize=8)
    for a in axs: a.grid(alpha=.3)

    raw_c = 100 * (rr[-1] / np.nanmean(rr[2:]) - 1)
    res = np.nanmax(np.abs(100 * z['eps_corr'][2:, k[0], k[1]]))
    if not NOTITLE:
        fig.suptitle(f'{LAB}: WFI SCA {EX}, superpixel (row, col) = ({k[0]}, {k[1]}), linearity file {lin}\n'
                     f'Raw count rate falls {abs(raw_c):.1f} % by the end of the ramp; after correction it stays within '
                     f'+/-{res:.2f} % (read differences 3-{nd})', fontsize=12)
    fig.text(0.5, 0.01, f'Read difference = signal(read i+1) - signal(read i), frame time {dt[0]:.2f} s. '
             f'Count-rate change = rate of that difference / ({ref}) - 1. A linear detector gives 0.',
             ha='center', fontsize=9.5, style='italic')
    fig.tight_layout(rect=(0, 0.04, 1, 1 if NOTITLE else 0.97)); fig.savefig(out, dpi=130)
    print(out)
    plt.close(fig)


if ARG == 'all':
    root, ext = os.path.splitext(out)
    for f in sorted(glob.glob(f'{src}/sca??.npz')):
        s_ = int(os.path.basename(f)[3:5]); plot(s_, f'{root}_sca{s_:02d}{ext}')
else:
    plot(int(ARG), out)
