"""PID 1011 excess persistence rate at t (default 600 s) in e-/pix/s.

P = A * t**-B (DN/s, per 64 px box) times the CRDS gain (e/DN), taken as
the median gain over the same 64x64 box. SCA numbers of the bottom row
are written under their tiles (the top labels collide with the row above).

Usage: python persistence_fpa_electrons.py FIT_DIR OUT_DIR [--t 600]
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.patches import Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from roman_phot import _WFI_SCA_LAYOUT  # noqa: E402
from roman_flat import gain_map  # noqa: E402
from persistence_fpa import load, BOX, HALF  # noqa: E402

plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif'})
START = '2026-09-20T12:43:33'          # exposure 1 start (CRDS lookup date)
BOTTOM_ROW = {3, 6, 9, 12, 15, 18}


def box_median(g):
    n = int(np.ceil(g.shape[0] / BOX))
    pad = np.full((n * BOX, n * BOX), np.nan, np.float32)
    pad[:g.shape[0], :g.shape[1]] = g
    return np.nanmedian(pad.reshape(n, BOX, n, BOX), axis=(1, 3))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('fit_dir', type=Path)
    ap.add_argument('out_dir', type=Path)
    ap.add_argument('--t', type=float, default=600.0)
    args = ap.parse_args()
    t = args.t

    tiles, stats, Ag, Bg = {}, {}, {}, {}
    for sca in range(1, 19):
        a, b = load(args.fit_dir, sca)          # raw detector orientation
        g, ref = gain_map(sca, START)           # raw detector orientation
        gb = box_median(g)[:a.shape[0], :a.shape[1]]
        e = a * t ** -b * gb
        tiles[sca] = e
        Ag[sca] = (a * gb)[np.isfinite(e)]
        Bg[sca] = b[np.isfinite(e)]
        v = e[np.isfinite(e)]
        stats[sca] = dict(gain_ref=ref, gain_median=float(np.nanmedian(g)),
                          e_median=float(np.median(v)),
                          e_p16=float(np.percentile(v, 16)),
                          e_p84=float(np.percentile(v, 84)),
                          e_p99=float(np.percentile(v, 99)))
        print(sca, stats[sca], flush=True)

    allv = np.concatenate([x[np.isfinite(x) & (x > 0)] for x in tiles.values()])
    norm = LogNorm(*np.percentile(allv, [1, 99.5]))

    fig, ax = plt.subplots(figsize=(11, 7))
    for sca, img in tiles.items():
        cx, cy, _ = _WFI_SCA_LAYOUT[sca]
        u = -cx
        im = ax.imshow(img, origin='lower', norm=norm, cmap='magma',
                       extent=[u - HALF, u + HALF, cy - HALF, cy + HALF],
                       interpolation='nearest')
        ax.add_patch(Rectangle((u - HALF, cy - HALF), 2 * HALF, 2 * HALF,
                               fill=False, lw=0.6, color='k'))
        s = stats[sca]
        if sca in BOTTOM_ROW:
            ax.text(u, cy - HALF - 1.5, f'{sca}', ha='center', va='top', fontsize=10)
        else:
            ax.text(u, cy + HALF + 1.5, f'{sca}', ha='center', va='bottom', fontsize=10)
    ax.set_xlim(-140, 140)
    ax.set_ylim(-112, 70)
    ax.set_aspect('equal')
    ax.set_xlabel('$-X_{\\rm FPA}$ [mm]')
    ax.set_ylabel('$Y_{\\rm FPA}$ [mm]')
    cb = plt.colorbar(im, ax=ax, shrink=0.8, pad=0.02)
    cb.set_label(f'excess rate at t = {t:.0f} s  [e$^-$ pix$^{{-1}}$ s$^{{-1}}$]')
    med = np.median(allv)
    ax.set_title(f'PID 1011 persistence at {t:.0f} s, CRDS gain applied '
                 f'(64 px boxes; focal-plane median {med:.3f} e$^-$/pix/s)')
    fig.tight_layout()
    out = args.out_dir / f'fpa_excess_rate_t{int(t)}_electrons.png'
    fig.savefig(out, dpi=150)
    (args.out_dir / f'per_sca_stats_t{int(t)}_electrons.json').write_text(
        json.dumps(stats, indent=1))
    print('wrote', out)
    decay_plot(Ag, Bg, t, args.out_dir)
    combined_plot(tiles, norm, Ag, Bg, t, args.out_dir)


def decay_plot(Ag, Bg, t0, out_dir):
    """Median over boxes of A*g*t**-B vs t: per SCA (left), focal plane (right)."""
    tt = np.logspace(1, np.log10(1e4), 150)
    cm = plt.get_cmap('tab20')
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(15, 6), sharey=True)
    for ax in (a1, a2):
        ax.axvspan(12.96, 1861.6, color='0.92', zorder=0,
                   label='sampled (13–1862 s)')
        ax.axvline(t0, color='k', ls='--', lw=1, label=f't = {t0:.0f} s')
        ax.set_xscale('log'); ax.set_yscale('log')
        ax.set_xlabel('time since illumination [s]')
        ax.grid(alpha=0.3, which='both', lw=0.4)
    curves = {}
    for sca in range(1, 19):
        c = np.median(Ag[sca][None, :] * tt[:, None] ** -Bg[sca][None, :], axis=1)
        curves[sca] = c
        a1.plot(tt, c, color=cm(sca - 1), lw=1.3, label=f'{sca}')
    a1.set_ylabel('excess rate, median box [e$^-$ pix$^{-1}$ s$^{-1}$]')
    a1.set_title('per SCA (median over 64 px boxes)')
    a1.legend(ncol=4, fontsize=7, title='SCA', loc='lower left')
    A = np.concatenate(list(Ag.values())); B = np.concatenate(list(Bg.values()))
    r = A[None, :] * tt[:, None] ** -B[None, :]
    q = np.percentile(r, [1, 16, 50, 84, 99], axis=1)
    a2.fill_between(tt, q[0], q[4], color='C0', alpha=0.15, label='1–99 % of boxes')
    a2.fill_between(tt, q[1], q[3], color='C0', alpha=0.35, label='16–84 %')
    a2.plot(tt, q[2], color='C0', lw=2, label='median')
    i = np.argmin(abs(tt - t0))
    m600 = np.median(A * t0 ** -B)
    a2.plot(t0, m600, 'ko')
    a2.annotate(f'{m600:.3f} e$^-$/pix/s', (t0, m600), xytext=(8, 8),
                textcoords='offset points')
    a2.set_title('whole focal plane (all 18 SCAs, all boxes)')
    a2.legend(loc='lower left', fontsize=8)
    fig.suptitle('PID 1011 persistence decay, $A\\,t^{-B}$ × CRDS gain; '
                 'beyond 1862 s is extrapolated', fontsize=13)
    fig.tight_layout()
    out = out_dir / 'decay_curves_electrons.png'
    fig.savefig(out, dpi=150)
    print('wrote', out)


def combined_plot(tiles, norm, Ag, Bg, t0, out_dir):
    """Publication figure: (a) e-/pix/s mosaic at t0, (b) focal-plane decay."""
    plt.rcParams.update({'font.family': 'serif', 'font.serif': ['DejaVu Serif'],
                         'mathtext.fontset': 'dejavuserif', 'font.size': 10,
                         'axes.linewidth': 0.8, 'xtick.direction': 'in',
                         'ytick.direction': 'in', 'xtick.top': True,
                         'ytick.right': True})
    fig = plt.figure(figsize=(12, 5.0))
    ax = fig.add_axes([0.005, 0.20, 0.57, 0.79])
    cax = fig.add_axes([0.08, 0.13, 0.42, 0.03])
    for sca, img in tiles.items():
        cx, cy, _ = _WFI_SCA_LAYOUT[sca]
        u = -cx
        im = ax.imshow(img, origin='lower', norm=norm, cmap='magma',
                       extent=[u - HALF, u + HALF, cy - HALF, cy + HALF],
                       interpolation='nearest')
        ax.add_patch(Rectangle((u - HALF, cy - HALF), 2 * HALF, 2 * HALF,
                               fill=False, lw=0.5, color='k'))
        if sca in BOTTOM_ROW:
            ax.text(u, cy - HALF - 1.5, f'{sca}', ha='center', va='top', fontsize=9)
        else:
            ax.text(u, cy + HALF + 1.5, f'{sca}', ha='center', va='bottom', fontsize=9)
    ax.set_xlim(-138, 138); ax.set_ylim(-110, 69)
    ax.set_aspect('equal')
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.text(0.5, 0.98, '(a)', transform=ax.transAxes, ha='center', va='top', fontsize=11)
    from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
    cb = fig.colorbar(im, cax=cax, orientation='horizontal')
    cb.ax.xaxis.set_major_locator(FixedLocator([0.02, 0.03, 0.05, 0.1, 0.2, 0.3]))
    cb.ax.xaxis.set_minor_locator(NullLocator())
    cb.ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:g}'))
    cb.set_label(f'excess rate at $t$ = {t0:.0f} s  [e$^-$ pix$^{{-1}}$ s$^{{-1}}$]')

    a2 = fig.add_axes([0.655, 0.13, 0.335, 0.85])
    tt = np.logspace(1, 4, 150)
    A = np.concatenate(list(Ag.values())); B = np.concatenate(list(Bg.values()))
    q = np.percentile(A[None, :] * tt[:, None] ** -B[None, :],
                      [1, 16, 50, 84, 99], axis=1)
    a2.axvspan(1861.6, 1e4, color='0.93', zorder=0, lw=0)
    a2.text(4300, 1.2, 'extrapolated', ha='center', fontsize=8, color='0.4')
    a2.fill_between(tt, q[0], q[4], color='C0', alpha=0.18, lw=0,
                    label='1–99 % of regions')
    a2.fill_between(tt, q[1], q[3], color='C0', alpha=0.4, lw=0, label='16–84 %')
    a2.plot(tt, q[2], color='C0', lw=1.8, label='median')
    m = np.median(A * t0 ** -B)
    a2.axvline(t0, color='k', ls=':', lw=0.9)
    a2.plot(t0, m, 'o', color='k', ms=4)
    a2.annotate(f'{m:.3f}', (t0, m), xytext=(6, 6), textcoords='offset points',
                fontsize=9)
    a2.set_xscale('log'); a2.set_yscale('log')
    a2.set_xlim(10, 1e4); a2.set_ylim(8e-4, 8)
    a2.set_xlabel('time since illumination [s]')
    a2.set_ylabel('excess rate [e$^-$ pix$^{-1}$ s$^{-1}$]')
    a2.legend(loc='lower left', frameon=False, fontsize=9)
    a2.text(0.04, 0.96, '(b)', transform=a2.transAxes, ha='left', va='top',
            fontsize=11)
    for ext in ('pdf', 'png'):
        fig.savefig(out_dir / f'persistence_t{int(t0)}_mosaic_decay.{ext}', dpi=300)
    print('wrote combined')


if __name__ == '__main__':
    main()
