"""All 18 SCAs overlaid on one panel: count-rate change per read difference, raw vs linearity-corrected (no LaTeX).

usage: [NOTITLE=1] [STACK=1] [BAND=1] python scripts/lin1027/plot_resid_allsca_overlay.py NPZ_DIR OUT.png [LABEL]
Thin lines: one per SCA (median over its good superpixels). Thick lines: median of the 18 SCA curves.
Inset: corrected curves zoomed in. BAND=1: instead of one line per SCA, shade the central 95 % (2.5-97.5 percentile)
of all superpixels of all SCAs pooled, each superpixel interpolated onto a common signal grid.
"""
import sys, os, glob
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'text.usetex': False})
src, out = sys.argv[1], sys.argv[2]
LAB = sys.argv[3] if len(sys.argv) > 3 else 'PID 1027 RCS LED 6 flat'
NOTITLE = os.environ.get('NOTITLE', '0') == '1'
BAND = os.environ.get('BAND', '0') == '1'
PAPER = os.environ.get('PAPER', '0') == '1'   # one journal column (3.4 in wide), all text 9 pt, short labels, + PDF
FS = float(os.environ.get('FS', 9))   # PAPER font size in pt at the printed size
if PAPER: plt.rcParams.update({'font.size': FS, 'axes.labelsize': FS, 'xtick.labelsize': FS, 'ytick.labelsize': FS, 'legend.fontsize': FS,
                               'axes.linewidth': .6, 'xtick.major.width': .6, 'ytick.major.width': .6})
REF = os.environ.get('REF', 'mean')   # 'mean' = mean rate of differences 3..N; 'early' = mean rate of differences 3-5;
# 'mixed' = early for panel (a), mean for the residual panel (BAND only)
RS = slice(2, 5) if REF in ('early', 'mixed') else slice(2, None)
WIDE = os.environ.get('WIDE', '0') == '1'   # with STACK: the two panels side by side; with PAPER: full page width (7.1 in)
STACK = os.environ.get('STACK', '0') == '1'   # residual in its own lower panel (shared x) instead of an inset

curves = []; nd = 0; pix = []   # pix: (Q, raw %, corrected %) per superpixel, for BAND
for f in sorted(glob.glob(f'{src}/sca??.npz')):
    z = np.load(f); nd = z['rate_raw'].shape[0]; g = (z['good_frac'] >= .5).ravel()
    R = z['rate_raw'].reshape(nd, -1)[:, g]; RC = z['rate_corr'].reshape(nd, -1)[:, g]
    E = RC / np.nanmean(RC[RS], 0) - 1 if REF in ('early', 'mixed') else z['eps_corr'].reshape(nd, -1)[:, g]
    k = np.isfinite(E).mean(1) >= .8
    Q = np.nanmedian(z['Q'].reshape(nd, -1)[:, g], 1)
    Qp = z['Q'].reshape(nd, -1)[:, g]
    if BAND: pix.append((Qp, 100 * (R / np.nanmean(R[RS], 0) - 1), 100 * E, 100 * z['eps_corr'].reshape(nd, -1)[:, g]))
    curves.append((int(z['sca']), Q[k], 100 * np.nanmedian((R / np.nanmean(R[RS], 0) - 1)[k], 1), 100 * np.nanmedian(E[k], 1)))

if STACK:
    if WIDE:
        fig, (ax, ins) = plt.subplots(1, 2, figsize=(7.1, 2.9) if PAPER else (16, 6))
    else:
        fig, (ax, ins) = plt.subplots(2, 1, figsize=(3.4, 4.6) if PAPER else (10, 8.5), sharex=True, gridspec_kw=dict(height_ratios=(1.3, 1)))
else:
    fig, ax = plt.subplots(figsize=(10, 6.5))
ax.axhline(0, color='k', lw=.6)
if not STACK:
    ins = ax.inset_axes([.47, .55, .5, .4])
for i, (s, Q, er, ec) in enumerate([] if BAND else curves):
    ax.plot(Q, er, '-', color='C3', lw=.7, alpha=.45, label='Raw, one line per SCA' if i == 0 else None)
    ax.plot(Q, ec, '-', color='C0', lw=.7, alpha=.45, label='After linearity correction, one line per SCA' if i == 0 else None)
    ins.plot(Q, ec, '-', color='C0', lw=.7, alpha=.5)
# median of SCAs on a common signal grid
qg = np.linspace(max(c[1][0] for c in curves), min(c[1][-1] for c in curves), 40)
mr = np.median([np.interp(qg, c[1], c[2]) for c in curves], 0)
mc = np.median([np.interp(qg, c[1], c[3]) for c in curves], 0)
if not BAND:
    ax.plot(qg, mr, '-', color='darkred', lw=2.5, label=f'Raw, median of {len(curves)} SCAs')
    ax.plot(qg, mc, '-', color='navy', lw=2.5, label=f'Corrected, median of {len(curves)} SCAs')
    ins.plot(qg, mc, '-', color='navy', lw=2.2)
if BAND:
    qb = np.linspace(min(c[1][0] for c in curves), max(c[1][-1] for c in curves), 60)
    def interp_all(col):
        out_ = []
        for P in pix:
            Qp, V = P[0], P[col]
            for j in range(Qp.shape[1]):
                ok = np.isfinite(Qp[:, j]) & np.isfinite(V[:, j])
                if ok.sum() > 3:
                    out_.append(np.interp(qb, Qp[ok, j], V[ok, j], left=np.nan, right=np.nan))
        return np.array(out_)
    for col, a_, c_, lab in [(1, ax, 'C3', 'Raw'), (2, ax, 'C0', 'Corrected'), (3 if REF == 'mixed' else 2, ins, 'C0', None)]:
        A = interp_all(col); n = np.isfinite(A).sum(0); A[:, n < .5 * A.shape[0]] = np.nan
        a_.fill_between(qb, np.nanpercentile(A, 2.5, 0), np.nanpercentile(A, 97.5, 0), color=c_, alpha=.25, lw=0,
                        label=(f'{lab}, 95 % range' if PAPER else f'{lab}: central 95 % of all {A.shape[0]} superpixels') if lab else None)
        a_.plot(qb, np.nanmedian(A, 0), '-', color={'C3': 'darkred', 'C0': 'navy'}[c_], lw=(1.3 if PAPER else 2.5) if a_ is ax else (1.2 if PAPER else 2.2),
                label=(f'{lab}, median' if PAPER else f'{lab}: median of all superpixels') if lab else None)
    BANDN = A.shape[0]
ins.axhline(0, color='k', lw=.5)
lo, hi = np.nanpercentile(np.concatenate([c[3] for c in curves]), [0.5, 99.5]); pad = (.5 if BAND else .15) * (hi - lo)
ins.set_ylim(lo - pad, hi + pad)
ins.grid(alpha=.3)
if not STACK: ins.set_xlim(ax.get_xlim()); ins.tick_params(labelsize=8)
if STACK:
    ins.set_ylabel('Residual (%)' if PAPER else 'Residual after correction (%)'); ins.set_xlabel('Accumulated signal (DN)' if PAPER else 'Accumulated signal at this read difference (DN)')
    ins.tick_params(labelsize=FS if PAPER else 10); ins.text(.02, .95, '(b)' if WIDE and PAPER else ('(b) ' if WIDE else '') + ('After linearity correction' if PAPER else 'After linearity correction (zoomed y-axis)'), transform=ins.transAxes, va='top', fontsize=FS if PAPER else 9)
else:
    ins.set_title('After correction, zoomed', fontsize=9); ins.set_ylabel('Change (%)', fontsize=8)
ax.set(xlabel='' if STACK and not WIDE else 'Accumulated signal at this read difference (DN)', ylabel=('Rate vs. early rate (%)' if REF in ('early', 'mixed') else 'Count-rate change (%)') if PAPER else 'Count-rate change vs. reference (%)')
lo, hi = np.nanpercentile(np.concatenate([c[2] for c in curves]), [0.5, 99.5]); ax.set_ylim(lo - .1 * (hi - lo), hi + (((.2 if PAPER else .25) if WIDE else .1) if STACK else .45) * (hi - lo))
if STACK and WIDE: ax.text(.02, .95, '(a)' if PAPER else '(a) Raw and corrected', transform=ax.transAxes, va='top', fontsize=FS if PAPER else 11)
ax.grid(alpha=.3); ax.legend(loc='lower left', fontsize=FS if PAPER else 9, **(dict(handlelength=1.4, borderpad=.3, labelspacing=.25, handletextpad=.5, frameon=False) if PAPER else {}))
if not NOTITLE and not PAPER:
  fig.text(.5, .01, f'Count-rate change = rate of a read difference / (mean rate of read differences 3-{nd}) - 1 (differences 1-2 are left out of that mean),\n' +
         ('128x128-pixel superpixels; line = median and band = 2.5-97.5 percentile of all superpixels of all SCAs pooled. ' if BAND else 'median over 128x128-pixel superpixels of each SCA. ') + 'A linear detector gives 0.', ha='center', fontsize=8.5, style='italic')
if not NOTITLE:
    ax.set_title(f'{LAB}\nall {len(curves)} WFI SCAs, raw vs linearity-corrected count rate along the ramp', fontsize=11)
if PAPER:
    from matplotlib.ticker import FuncFormatter, MaxNLocator
    for a_ in ([ax, ins] if STACK and WIDE else [ins] if STACK else [ax]): a_.set_xlabel('Accumulated signal (thousand DN)')
    for a_ in ([ax, ins] if STACK else [ax]):
        a_.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v / 1e3:g}')); a_.yaxis.set_major_locator(MaxNLocator(5))
    if STACK and not WIDE: fig.align_ylabels([ax, ins])
fig.tight_layout(rect=(0, 0 if NOTITLE else .05, 1, 1), **(dict(pad=.2, h_pad=.4) if PAPER else {}))
fig.savefig(out, dpi=300 if PAPER else 150); print(out)
if PAPER: fig.savefig(os.path.splitext(out)[0] + '.pdf'); print(os.path.splitext(out)[0] + '.pdf')
