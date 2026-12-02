"""Focal-plane summary maps of PID 1011 persistence fits (A * t**-B).

Reads tpal's per-SCA fitA_wfiNN.fits / fitB_wfiNN.fits (64x64 box fits,
already flipped by CAR143_fit_superpixel_powerlaw_readpairs.py), undoes
that flip so each tile is the raw detector array, and draws:

  1. excess rate at t = 600 s            P = A * 600**-B           [DN/s]
  2. excess charge in a following exposure, t = 600 .. 600 + T_EXP
     Q = A/(1-B) * (t2**(1-B) - t1**(1-B))                         [DN]
  3. time for the excess to fall below THRESH  t = (A/THRESH)**(1/B) [s]
  4. decay index B
  5. per-SCA percentiles of P(600 s) + per-SCA median decay curves

Usage: python -I persistence_fpa.py FIT_DIR OUT_DIR [--t 600] [--texp 139]
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, Normalize
from matplotlib.patches import Rectangle
from astropy.io import fits

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from roman_phot import _WFI_SCA_LAYOUT  # noqa: E402

plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif'})
BOX = 64
LOWER_ROW = [3, 6, 9, 12, 15, 18]   # same list as the fit script
HALF = 4088 * 0.010 / 2             # SCA half-width in mm (10 um pixels)


def load(fit_dir, sca):
    out = {}
    for p in 'AB':
        d = fits.getdata(fit_dir / f'WFI{sca:02d}' / f'fit{p}_wfi{sca:02d}.fits')
        # undo fit-script flip -> raw detector orientation
        d = d[:, ::-1] if sca in LOWER_ROW else d[::-1, :]
        out[p] = d[BOX // 2::BOX, BOX // 2::BOX].astype(float)  # one value/box
        # the flip makes the partial edge box land on either side; sampling
        # box centres from the start is fine to < 1 box
    a, b = out['A'], out['B']
    bad = ~np.isfinite(a) | ~np.isfinite(b) | (a <= 0) | (b <= 0) | (b > 5)
    a[bad] = np.nan
    b[bad] = np.nan
    return a, b


def fpa(ax, tiles, norm, cmap, label):
    for sca, img in tiles.items():
        cx, cy, _ = _WFI_SCA_LAYOUT[sca]
        u = -cx   # column grows toward -X, as roman_color / roman_phot
        im = ax.imshow(img, origin='lower', norm=norm, cmap=cmap,
                       extent=[u - HALF, u + HALF, cy - HALF, cy + HALF],
                       interpolation='nearest')
        ax.add_patch(Rectangle((u - HALF, cy - HALF), 2 * HALF, 2 * HALF,
                               fill=False, lw=0.6, color='k'))
        ax.text(u, cy + HALF + 1.5, f'{sca}', ha='center', va='bottom', fontsize=8)
    ax.set_xlim(-140, 140)
    ax.set_ylim(-108, 70)
    ax.set_aspect('equal')
    ax.set_xlabel('$-X_{\\rm FPA}$ [mm]')
    ax.set_ylabel('$Y_{\\rm FPA}$ [mm]')
    cb = plt.colorbar(im, ax=ax, shrink=0.8, pad=0.02)
    cb.set_label(label)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('fit_dir', type=Path)
    ap.add_argument('out_dir', type=Path)
    ap.add_argument('--t', type=float, default=600.0)
    ap.add_argument('--texp', type=float, default=139.0)
    ap.add_argument('--thresh', type=float, default=0.01)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    t, t2 = args.t, args.t + args.texp

    A, B, P, Q, T = {}, {}, {}, {}, {}
    for sca in range(1, 19):
        a, b = load(args.fit_dir, sca)
        A[sca], B[sca] = a, b
        P[sca] = a * t ** -b
        with np.errstate(divide='ignore', invalid='ignore'):
            Q[sca] = np.where(np.abs(1 - b) > 1e-6,
                              a / (1 - b) * (t2 ** (1 - b) - t ** (1 - b)),
                              a * np.log(t2 / t))
            T[sca] = (a / args.thresh) ** (1 / b)

    def rng(d, lo=1, hi=99.5):
        v = np.concatenate([x[np.isfinite(x) & (x > 0)] for x in d.values()])
        return np.percentile(v, lo), np.percentile(v, hi)

    tag = f't{int(t)}'
    panels = [
        (P, LogNorm(*rng(P)), 'magma', f'excess rate at t = {t:.0f} s  [DN/s]',
         f'fpa_excess_rate_{tag}.png'),
        (Q, LogNorm(*rng(Q)), 'magma',
         f'excess charge in a {args.texp:.0f} s exposure starting at {t:.0f} s  [DN]',
         f'fpa_excess_charge_{tag}_texp{int(args.texp)}.png'),
        (T, LogNorm(*rng(T)), 'viridis',
         f'time until excess < {args.thresh:g} DN/s  [s]',
         f'fpa_time_to_{args.thresh:g}.png'),
        (B, Normalize(*rng(B, 1, 99)), 'coolwarm', 'decay index B',
         'fpa_decay_index_B.png'),
    ]
    for data, norm, cmap, label, name in panels:
        fig, ax = plt.subplots(figsize=(10, 6.2))
        fpa(ax, data, norm, cmap, label)
        ax.set_title(f'PID 1011 persistence, model $A\\,t^{{-B}}$ (64 px boxes)')
        fig.tight_layout()
        fig.savefig(args.out_dir / name, dpi=150)
        plt.close(fig)

    # money plot: 4-panel
    fig, axes = plt.subplots(2, 2, figsize=(17, 11))
    for ax, (data, norm, cmap, label, _) in zip(axes.flat, panels):
        fpa(ax, data, norm, cmap, label)
    fig.suptitle(f'PID 1011 persistence summary (r0101101001001013001), '
                 f'evaluated at t = {t:.0f} s after illumination', fontsize=14)
    fig.tight_layout()
    fig.savefig(args.out_dir / f'fpa_persistence_summary_{tag}.png', dpi=130)
    plt.close(fig)

    # per-SCA stats + decay curves
    stats = {}
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(15, 5.5))
    tt = np.logspace(1, np.log10(4000), 200)
    cm = plt.get_cmap('tab20')
    for sca in range(1, 19):
        p = P[sca][np.isfinite(P[sca])]
        q = Q[sca][np.isfinite(Q[sca])]
        stats[sca] = dict(n_box=int(p.size),
                          P_p16=float(np.percentile(p, 16)),
                          P_median=float(np.median(p)),
                          P_p84=float(np.percentile(p, 84)),
                          P_p99=float(np.percentile(p, 99)),
                          Q_median=float(np.median(q)),
                          B_median=float(np.nanmedian(B[sca])))
        s = stats[sca]
        a1.errorbar(sca, s['P_median'], yerr=[[s['P_median'] - s['P_p16']],
                                              [s['P_p84'] - s['P_median']]],
                    fmt='o', color='k', capsize=3)
        a1.plot(sca, s['P_p99'], 'v', color='C3')
        am, bm = np.nanmedian(A[sca]), s['B_median']
        a2.loglog(tt, am * tt ** -bm, color=cm(sca - 1), label=f'{sca}')
    a1.plot([], [], 'v', color='C3', label='99th percentile box')
    a1.errorbar([], [], yerr=[], fmt='o', color='k', label='median, 16–84 %')
    a1.set_yscale('log')
    a1.set_xticks(range(1, 19))
    a1.set_xlabel('SCA')
    a1.set_ylabel(f'excess rate at {t:.0f} s [DN/s]')
    a1.legend()
    a2.axvline(t, color='k', ls='--', lw=1)
    a2.axvspan(12.96, 1861.6, color='0.9', zorder=0, label='sampled times')
    a2.set_xlabel('time since illumination [s]')
    a2.set_ylabel('excess rate [DN/s] (median A, median B)')
    a2.legend(ncol=3, fontsize=7, title='SCA')
    fig.tight_layout()
    fig.savefig(args.out_dir / f'per_sca_excess_{tag}.png', dpi=150)
    plt.close(fig)

    (args.out_dir / f'per_sca_stats_{tag}.json').write_text(json.dumps(stats, indent=1))
    for sca, s in stats.items():
        print(sca, {k: round(v, 4) for k, v in s.items()})


if __name__ == '__main__':
    main()
