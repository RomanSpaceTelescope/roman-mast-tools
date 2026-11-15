"""Shareable figure set for the SED-blind ice-correction study (sed_blind_pipeline.py outputs).

Reads what sed_blind_pipeline.py already wrote in OUT_DIR (parts/*.parquet, colour_term_filter_day_sca.csv,
model_colour_summary_*.csv, model_colour_worst_*.csv) and writes OUT_DIR/figures/:
  1_headline.png                    how much error is left, per filter (no colour / colour term / v3 floor)
  2a_error_by_colour_vs_time.png     the problem: the error depends on the star's colour
  2b_error_vs_colour_worst_pass.png  the same, one star per dot, worst pass
  3_error_vs_ice_thickness.png       the error grows with the ice change since the zeropoint date
  4_colour_term_size.png             the colour correction one would publish, per detector and pass
  5_correction_vs_time_{car201,allsnr10}.png   after the colour correction, over time
  README.md                          one paragraph per figure + flow diagram
notes/sed_blind_figures_2026-11-10.md

  python -I sed_blind_figures.py --out-dir D [--t-cal 2026-10-27T05:40:00]
"""
import argparse
import glob
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sed_blind_pipeline as sb  # noqa: E402

import matplotlib  # noqa: E402
matplotlib.use('Agg')
import matplotlib.dates as mdates  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

FILTS = list(sb.PIVOT_UM)
NONE = 'flat F_nu (no colour)'
BEST = '+ model colour term, quadratic + offset (per SCA)'
WIDE = '+ model F062 − F158 term, quadratic (per SCA)'
CELL = '+ model colour term, quadratic (per 1024 px cell)'
C_NONE, C_BEST, C_WIDE, C_V3 = '#c8402a', '#2a6fdb', '#e69f00', '0.35'
THIRDS = [('bluest third of the stars', '#2a6fdb', '-'), ('middle third', '#6e6e6e', '--'),
          ('reddest third', '#c8402a', ':')]
YLAB = 'error left in the star\'s magnitude [mmag]\n(> 0: star looks too faint)'
DDLAB = 'change in ice thickness since the zeropoint date [nm]'
COLLAB = 'star colour F062 − F158 [AB mag]  (0 = flat spectrum)'
V3_TXT = 'dashed grey lines = ± typical error of the full-spectrum v3 correction on real photometry'


def v3_mmag(f):
    return 2.5e3 * np.log10(1 + sb.V3_ERR_PCT[f] / 100)


def style(axi):
    axi.grid(color='0.93', lw=0.6)
    axi.set_axisbelow(True)
    for sp in ('top', 'right'):
        axi.spines[sp].set_visible(False)


def v3_lines(axi, f):
    e = v3_mmag(f)
    for y in (-e, e):
        axi.axhline(y, color=C_V3, lw=1, ls=(0, (4, 3)), zorder=1)


def dates(axi, a, label=True):
    axi.axvline(pd.Timestamp(a.t_cal), color='k', lw=1.2)
    axi.axvline(sb.DECON, color='0.45', lw=1.2, ls='--')
    axi.xaxis.set_major_locator(mdates.WeekdayLocator(byweekday=mdates.MO))
    axi.xaxis.set_major_formatter(mdates.DateFormatter('%b %d'))
    axi.tick_params(axis='x', rotation=45, labelsize=8)
    if label:
        lo, hi = axi.get_ylim()
        axi.text(pd.Timestamp(a.t_cal), hi, ' zeropoint\n date', va='top', fontsize=7.5)
        axi.text(sb.DECON, hi, 'decon-\ntamination ', va='top', ha='right', fontsize=7.5, color='0.35')


def ptitle(axi, f, worst):
    tag = 'above' if worst > v3_mmag(f) else 'below'
    col = '#a02c1c' if tag == 'above' else '0.35'
    axi.set_title(f'{f}', loc='left', fontweight='bold')
    axi.set_title(f'error up to {worst:.2g} mmag\n({tag} the v3 floor of {v3_mmag(f):.2g})',
                  loc='right', fontsize=8.5, color=col)


def footer(fig, txt, y=-0.02):
    fig.text(0.5, y, txt, ha='center', va='top', fontsize=9.5, color='0.2', wrap=True)


def grid(n=(2, 4), size=(18, 8.5)):
    fig, ax = plt.subplots(*n, figsize=size, constrained_layout=True)
    for axi in np.ravel(ax):
        style(axi)
    return fig, ax


def save(fig, a, name):
    fig.savefig(f'{a.fig_dir}/{name}', dpi=130, bbox_inches='tight')
    plt.close(fig)
    print('wrote', name)


# ---------------------------------------------------------------- data
def load_parts(a):
    cols = ['roman_source_id', 'filter', 'sca', 't_mid', 'dm_mmag', 'd_nm', 'd_cal_nm', 'reportable']
    t = pd.concat([pd.read_parquet(p, columns=cols)
                   for p in sorted(glob.glob(f'{a.out_dir}/parts/sca*.parquet'))], ignore_index=True)
    t = t[t.reportable].drop(columns='reportable')
    t['filter'] = t['filter'].str.upper()
    t['day'] = t.t_mid.str[:10]
    t['dd_nm'] = (t.d_nm - t.d_cal_nm).astype('float32')
    c = sb.colours()
    t = t.merge(c[['roman_source_id', 'c_062_158']], on='roman_source_id', how='left')
    edges = np.nanpercentile(c.c_062_158, [100 / 3, 200 / 3])
    t['third'] = np.digitize(t.c_062_158, edges)
    print(f'{len(t):,} reportable detections; colour-third edges {edges.round(2)}')
    return t, edges


# ---------------------------------------------------------------- 1 headline
YFLOOR = 0.003   # bottom of the log axis in figure 1; smaller values are drawn here, hatched


def total_worst(s):
    """worst pass of the total error sqrt(median^2 + rstd^2) per (filter, variant). The median alone
    can hide a colour trend whose two ends cancel (F158 without a colour correction)."""
    s = s.assign(tot=np.hypot(s.median_mmag, s.rstd_mmag), absmed=s.median_mmag.abs())
    i = s.groupby(['filter', 'variant']).tot.idxmax()
    return s.loc[i].set_index(['filter', 'variant'])[['tot', 'absmed', 'rstd_mmag', 'day']]


SCORE = ('s3-nexus/01043/analysis/ice_public/money/paterson_car201recipe_p7_aper_dumo_cog10/scorecard_3way')


def pct2mmag(p):
    return 2.5e3 * np.log10(1 + np.asarray(p, float) / 100)


def best_real():
    """Real-photometry residuals (roman-trend + COG, 3-way scorecard, notes/car201_recipe_correction_
    2026-11-10.md): per filter the full-spectrum correction with the smallest worst-pass field bias."""
    sm = pd.read_csv(f'{SCORE}/scorecard_summary.csv')
    sc = pd.read_csv(f'{SCORE}/scorecard.csv')
    rows = []
    for f in FILTS:
        q = sm[(sm['filter'] == f.lower()) & (sm.run != 'raw')].sort_values('bias_max').iloc[0]
        raw = sm[(sm['filter'] == f.lower()) & (sm.run == 'raw')].iloc[0]
        e = sc[(sc['filter'] == f.lower()) & (sc.run == q.run)].sca_err_med_pct.median()
        rows.append(dict(filter=f, run=q.run, raw_bias_max=pct2mmag(raw.bias_max), bias_max=pct2mmag(q.bias_max),
                         sca_rms_med=pct2mmag(q.sca_rms_med), noise=pct2mmag(e)))
    return pd.DataFrame(rows).set_index('filter')


def fig1(a, summ):
    fig = plt.figure(figsize=(16, 10.2), constrained_layout=True)
    gs = fig.add_gridspec(2, 1, height_ratios=[1, 0.85])
    ax = [fig.add_subplot(gs[0, 0])]
    axb = fig.add_subplot(gs[1, 0])
    bars = [(NONE, 'no colour correction', C_NONE), (BEST, 'with the colour correction (best)', C_BEST)]
    x = np.arange(len(FILTS))
    w = 0.38
    for axi, (k, label) in zip(ax, (('allsnr10', 'all stars with S/N ≥ 10; program 1043, passes EP3 P2 – EP4 P7, 2026-09-28 to 2026-11-06'),)):
        style(axi)
        ws = total_worst(summ[k])
        for i, (v, nm, col) in enumerate(bars):
            y = np.array([ws.loc[(f, v), 'tot'] for f in FILTS])
            yb = np.maximum(y, YFLOOR * 1.6)      # never let a bar vanish on the log axis
            r = axi.bar(x + (i - 0.5) * w, yb, w, color=col, label=nm,
                        hatch=None, edgecolor=col)
            for bar, yy in zip(r, y):
                if yy < YFLOOR * 1.6:
                    bar.set_hatch('///'); bar.set_facecolor('white')
            axi.bar_label(r, labels=[f'{yy:.2g}' if yy >= 0.005 else '<0.005' for yy in y],
                          fontsize=7.5, padding=1)
            md = [max(ws.loc[(f, v), 'absmed'], YFLOOR * 1.2) for f in FILTS]
            axi.plot(x + (i - 0.5) * w, md, ls='', marker='_', ms=14, mew=2.5, color='k', zorder=6,
                     label='median part only (the bias)' if i == 0 else None)
        for j, f in enumerate(FILTS):
            axi.plot([j - w, j + w], [v3_mmag(f)] * 2, color='k', lw=2.2,
                     label='v3 full-spectrum correction: typical error (the floor)' if j == 0 else None)
        axi.set_yscale('log')
        axi.set_ylim(YFLOOR, 30)
        axi.set_xticks(x, FILTS)
        axi.set_title(label, fontweight='bold')
        axi.axhline(1, color='0.6', lw=0.6)
    ax[0].set_ylabel('largest total error on any observing pass [mmag]\n'
                     '√(median² + star-to-star scatter²); log scale')
    ax[0].legend(loc='upper right', frameon=False, fontsize=9.5)
    # ---- bottom: what the ice model achieves on real photometry so far
    style(axb)
    br = best_real()
    br.to_csv(f'{a.fig_dir}/1_headline_real_residuals.csv', float_format='%.3f')
    blind = total_worst(summ['allsnr10'])
    w3 = 0.27
    r0 = axb.bar(x - w3, br.raw_bias_max, w3, color='0.75', label='real data, no ice correction: worst-pass bias')
    r1 = axb.bar(x, br.bias_max, w3, color='#5a3d8a',
                 label='real data, best full-spectrum ice correction to date: worst-pass bias')
    r2 = axb.bar(x + w3, br.sca_rms_med, w3, color='#a48fc9',
                 label='same, detector-to-detector scatter (median over passes)')
    for r in (r0, r1, r2):
        axb.bar_label(r, fmt='%.2g', fontsize=7.5, padding=1)
    axb.plot(x, br.noise, ls='', marker='_', ms=30, mew=2, color='k', zorder=6,
             label='photometric noise of one detector average (expected scatter if the model were perfect)')
    axb.plot(x + w3 * 0.0, [blind.loc[(f, BEST), 'tot'] for f in FILTS], ls='', marker='o', ms=7, mfc=C_BEST,
             mec='k', zorder=7, label='top panel, all stars: error with the colour correction (model only)')
    axb.set_yscale('log')
    axb.set_ylim(0.03, 2000)
    axb.set_xticks(x, FILTS)
    axb.axhline(1, color='0.6', lw=0.6)
    axb.set_ylabel('residual on real photometry [mmag]\n(log scale)')
    axb.set_title('But the ice model does not yet fit the real data: the best correction still leaves '
                  '1–5 mmag, 3–10× the noise,\nand (except F062) 1.3× (F087) to ~100× (F213) the SED-blind errors (blue dots)',
                  fontweight='bold', fontsize=11)
    axb.legend(loc='upper center', frameon=False, fontsize=8.5, ncol=2)
    fig.suptitle('Correcting Roman WFI photometry for the ice without knowing each star\'s spectrum:\n'
                 'a colour correction from the ice model alone cuts the total error in every filter (2× in F062, up to 12× elsewhere)',
                 fontsize=13, fontweight='bold')
    footer(fig, 'Program 1043, v3 ice model, ice state of 2026-10-27.  Top: total error (bias and star-to-star scatter) '
           'on the worst pass, with a flat-spectrum correction (red) and after adding a colour correction from 80 model '
           'spectra (blue).\nBlack ticks: bias part alone. Black bar: v3 full-spectrum floor. Hatched: below axis. 1 mmag = 0.1 %.  '
           'Top panel compares two model corrections (v3 with fitted spectra is the "truth"): they do not test v3 itself.\n'
           'Bottom: real photometry, roman-trend + aperture-ratio correction, all passes; best full-spectrum correction per filter. '
           'Dots are per-star errors, bars field biases: compare orders of magnitude only.', y=-0.04)
    save(fig, a, '1_headline.png')


# ---------------------------------------------------------------- 2a / 2b / 3 from the parts
def order(worstnone):
    return sorted(FILTS, key=lambda f: -worstnone[f])


def fig2a(a, t, fo):
    fig, ax = grid()
    for axi, f in zip(ax.flat, fo):
        g = t[t['filter'] == f]
        worst = 0
        for k, (nm, col, ls) in enumerate(THIRDS):
            q = g[g.third == k].groupby('day').dm_mmag
            d = pd.to_datetime(q.median().index)
            axi.fill_between(d, q.quantile(0.16), q.quantile(0.84), color=col, alpha=0.10, lw=0)
            axi.plot(d, q.median(), ls=ls, marker='o', ms=4, lw=2, color=col, label=nm)
            worst = max(worst, q.median().abs().max())
        axi.axhline(0, color='0.4', lw=0.6)
        v3_lines(axi, f)
        ptitle(axi, f, worst)
        dates(axi, a, axi is ax.flat[0])
    for axi in ax[:, 0]:
        axi.set_ylabel(YLAB)
    h = [Line2D([], [], color=c, ls=ls, marker='o', lw=2, label=n) for n, c, ls in THIRDS]
    h += [Line2D([], [], color=C_V3, ls=(0, (4, 3)), label='± v3 floor (full-spectrum correction)')]
    fig.legend(handles=h, loc='lower center', ncol=4, frameon=False, bbox_to_anchor=(0.5, -0.06))
    fig.suptitle('The problem: a correction that assumes a flat spectrum leaves an error that depends on '
                 'the star\'s colour', fontsize=13, fontweight='bold')
    footer(fig, 'No colour correction.  Stars split into thirds by their F062 − F158 colour.  Lines = median '
           'over the stars of one observing pass; shaded = middle 68 % of the stars.\nThe error is zero on the '
           'zeropoint date (2026-10-27) by construction.  Filters are ordered from the largest error to the '
           'smallest; each has its own y scale (range in the title).', y=-0.075)
    save(fig, a, '2a_error_by_colour_vs_time.png')


def fig2b(a, t, fo):
    fig, ax = grid()
    for axi, f in zip(ax.flat, fo):
        g = t[t['filter'] == f]
        day = g.groupby('day').dm_mmag.median().abs().idxmax()
        g = g[g.day == day]
        s = g.sample(min(len(g), 25000), random_state=1)
        axi.scatter(s.c_062_158, s.dm_mmag, s=2, alpha=0.25, lw=0, rasterized=True,
                    color=[THIRDS[k][1] for k in s.third])
        b = pd.cut(g.c_062_158, np.arange(-1, 7.1, 0.25))
        m = g.groupby(b, observed=True).dm_mmag.agg(['median', 'size'])
        m = m[m['size'] >= 30]
        axi.plot([iv.mid for iv in m.index], m['median'], color='k', lw=2, label='median in 0.25 mag bins')
        lo, hi = np.nanpercentile(g.dm_mmag, [0.5, 99.5])
        axi.set_ylim(min(lo, -v3_mmag(f)) * 1.1, max(hi, v3_mmag(f)) * 1.1)
        axi.set_xlim(-1, 7)
        axi.axhline(0, color='0.4', lw=0.6)
        v3_lines(axi, f)
        axi.set_title(f, loc='left', fontweight='bold')
        axi.set_title(f'worst pass: {pd.Timestamp(day):%b %d}', loc='right', fontsize=9)
        axi.set_xlabel(COLLAB, fontsize=9)
    for axi in ax[:, 0]:
        axi.set_ylabel(YLAB)
    h = [Line2D([], [], color=c, marker='o', ls='', label=n) for n, c, _ in THIRDS]
    h += [Line2D([], [], color='k', lw=2, label='median in 0.25 mag colour bins'),
          Line2D([], [], color=C_V3, ls=(0, (4, 3)), label='± v3 floor')]
    fig.legend(handles=h, loc='lower center', ncol=5, frameon=False, bbox_to_anchor=(0.5, -0.06))
    fig.suptitle('Same thing, one star per dot: on the worst pass, the error is a smooth function of '
                 'the star\'s colour', fontsize=13, fontweight='bold')
    footer(fig, 'No colour correction.  Each panel = the observing pass with the largest median error in that '
           'filter; up to 25,000 random detections shown.  A smooth trend with colour\nis what makes a colour '
           'correction possible; the spread around it (from the spectrum details and the position on the '
           'detector) is what a colour correction cannot remove.', y=-0.075)
    save(fig, a, '2b_error_vs_colour_worst_pass.png')


def fig3(a, t, fo):
    fig, ax = grid()
    bins = np.arange(-80, 151, 10)
    for axi, f in zip(ax.flat, fo):
        full = t[t['filter'] == f]
        g = full.sample(min(len(full), 30000), random_state=1)
        axi.scatter(g.dd_nm, g.dm_mmag, s=2, alpha=0.18, lw=0, rasterized=True,
                    color=[THIRDS[k][1] for k in g.third])
        for k, (nm, col, ls) in enumerate(THIRDS):
            q = full[full.third == k]
            m = q.groupby(pd.cut(q.dd_nm, bins), observed=True).dm_mmag.median()
            axi.plot([iv.mid for iv in m.index], m.values, ls=ls, lw=2.2, color=col, marker='o', ms=3.5)
        lo, hi = np.nanpercentile(full.dm_mmag, [0.5, 99.5])
        pad = 0.1 * (hi - lo)
        axi.set_ylim(lo - pad, hi + pad)
        axi.set_xlim(-85, 150)
        axi.axhline(0, color='0.4', lw=0.6)
        axi.axvline(0, color='0.4', lw=0.6)
        v3_lines(axi, f)
        axi.set_title(f, loc='left', fontweight='bold')
        axi.set_xlabel(DDLAB, fontsize=9)
    ax.flat[0].text(-80, ax.flat[0].get_ylim()[1], 'thinner ice\nthan on Oct 27', va='top', fontsize=8, color='0.3')
    ax.flat[0].text(145, ax.flat[0].get_ylim()[1], 'thicker ice', va='top', ha='right', fontsize=8, color='0.3')
    for axi in ax[:, 0]:
        axi.set_ylabel(YLAB)
    h = [Line2D([], [], color=c, ls=ls, marker='o', lw=2, label=n) for n, c, ls in THIRDS]
    h += [Line2D([], [], color=C_V3, ls=(0, (4, 3)), label='± v3 floor')]
    fig.legend(handles=h, loc='lower center', ncol=4, frameon=False, bbox_to_anchor=(0.5, -0.06))
    fig.suptitle('Why: the error grows with how much the ice has changed since the zeropoint date',
                 fontsize=13, fontweight='bold')
    footer(fig, 'No colour correction.  x = ice thickness at the star\'s position minus the thickness on '
           '2026-10-27 (from the v3 ice map).  Dots = 30,000 random detections; lines = median per colour '
           'third in 10 nm bins.\nNo ice change = no error.  The sign and shape differ by filter because the '
           'thin-film interference pattern moves through each band differently.', y=-0.075)
    save(fig, a, '3_error_vs_ice_thickness.png')


# ---------------------------------------------------------------- 4 colour term
def fig4(a, fo):
    b = pd.read_csv(f'{a.out_dir}/colour_term_filter_day_sca.csv')
    b['date'] = pd.to_datetime(b.day)
    days = sorted(b.date.unique())
    cmap = plt.get_cmap('viridis')
    cols = {d: cmap(i / max(1, len(days) - 1)) for i, d in enumerate(days)}
    fig, ax = grid()
    for axi, f in zip(ax.flat, fo):
        q = b[b['filter'] == f]
        pre = q.date < sb.DECON
        axi.scatter(q.dd_nm[~pre], q.beta[~pre], s=16, marker='o', lw=0, alpha=0.8,
                    color=[cols[d] for d in q.date[~pre]])
        axi.scatter(q.dd_nm[pre], q.beta[pre], s=20, marker='^', lw=0, alpha=0.8,
                    color=[cols[d] for d in q.date[pre]])
        axi.axhline(0, color='0.4', lw=0.6)
        axi.axvline(0, color='0.4', lw=0.6)
        axi.set_title(f, loc='left', fontweight='bold')
        axi.set_xlabel(DDLAB + '\n(median over the detector)', fontsize=9)
    for axi in ax[:, 0]:
        axi.set_ylabel('colour correction [mmag per mag of\nF062 − F158 colour]')
    h = [Line2D([], [], color=cols[d], marker='^' if d < sb.DECON else 'o', ls='',
                label=f'{pd.Timestamp(d):%b %d}') for d in days]
    fig.legend(handles=h, loc='lower center', ncol=len(days), frameon=False, bbox_to_anchor=(0.5, -0.06),
               title='observing pass  (triangles = before the decontamination, circles = after)')
    fig.suptitle('Size of the colour correction: how many mmag the error changes per magnitude of colour',
                 fontsize=13, fontweight='bold')
    footer(fig, 'One point per detector and observing pass: the straight-line slope of the error against the '
           'star\'s F062 − F158 colour (no colour correction applied).  It is near zero for small ice changes\n'
           'and grows with them.  Large ice changes (> 70 nm) come from the thick-ice passes before the '
           'decontamination (Oct 14, Oct 18) and from Nov 06, when the ice had grown back;\nthere the points '
           'spread most and a single straight line in colour is a poor description, which is why the correction '
           'in figures 1 and 5 is curved and computed per detector and pass.', y=-0.09)
    save(fig, a, '4_colour_term_size.png')


# ---------------------------------------------------------------- 5 correction over time
def fig5(a, k, label, s, nst, fo):
    curves = [(NONE, 'no colour correction', C_NONE, ':', False),
              (BEST, 'with the colour correction (best: curved in colour + free offset, one per detector)', C_BEST, '-', True),
              (WIDE, 'colour correction from the F062 − F158 colour only', C_WIDE, '-.', False)]
    fig, ax = grid()
    for axi, f in zip(ax.flat, fo):
        worst = 0
        for v, nm, col, ls, band in curves:
            q = s[(s['filter'] == f) & (s.variant == v)].sort_values('day')
            d = pd.to_datetime(q.day)
            if band:
                axi.fill_between(d, q.p16, q.p84, color=col, alpha=0.18, lw=0)
            axi.plot(d, q.median_mmag, ls=ls, marker='o', ms=4, lw=2, color=col)
            if v == BEST:
                worst = q.median_mmag.abs().max()
        axi.axhline(0, color='0.4', lw=0.6)
        v3_lines(axi, f)
        n = nst.loc[f]
        axi.set_title(f'{f}', loc='left', fontweight='bold')
        tag = 'below' if worst < v3_mmag(f) else 'above'
        axi.set_title(f'{int(n["total"]):,} stars; after correction\nup to {worst:.2g} mmag ({tag} v3 floor)',
                      loc='right', fontsize=8.5)
        dates(axi, a, axi is ax.flat[0])
    for axi in ax[:, 0]:
        axi.set_ylabel(YLAB)
    h = [Line2D([], [], color=c, ls=ls, marker='o', lw=2, label=n) for _, n, c, ls, _ in curves]
    h += [Line2D([], [], color=C_V3, ls=(0, (4, 3)), label='± v3 floor (full-spectrum correction)')]
    fig.legend(handles=h, loc='lower center', ncol=2, frameon=False, bbox_to_anchor=(0.5, -0.085))
    fig.suptitle(f'The fix: with a colour correction computed from the ice model, the typical error left is '
                 f'below the v3 floor in every filter\nSample: {label}', fontsize=13, fontweight='bold')
    cr = s[(s.variant == CELL)].groupby('filter').median_mmag.apply(lambda v: v.abs().max())
    footer(fig, 'Lines = median over the stars of one observing pass; blue shading = middle 68 % of the stars '
           'after the best colour correction.  The colour correction is computed from the ice model alone\n'
           '(80 synthetic spectra), not fitted to the photometry, and uses each star\'s colour in the two '
           'filters next to the one being corrected.  A finer version (one per 1024 × 1024 px region)\n'
           'gives about the same median (worst: ' + ', '.join(f'{f} {cr[f]:.2g}' for f in fo[:3]) +
           ' mmag) but a narrower spread; see model_colour_worst_*.csv.', y=-0.11)
    save(fig, a, f'5_correction_vs_time_{k}.png')


README = """# Ice correction without each star's spectrum: figures

Program 1043, v3 ice model, every exposure corrected back to the ice state of **{tcal}** (the zeropoint date).
Made by `notebooks/ice_public/sed_blind_figures.py`; the method is in
`notes/ice_sed_blind_formalism_2026-11-10.md`. Older versions of these plots are in `old/`.

## The question

The ice on the WFI changes thickness with time and across the focal plane. How much it dims a star
depends on the star's spectrum. An automatic pipeline that corrects each exposure doesn't know the spectrum,
so it has to assume one (here: flat in F_nu). **How large is the error that's left, and can a colour
correction remove it?**

```mermaid
flowchart LR
  A[v3 ice map<br/>thickness per pixel and time] --> B[correction with the star's<br/>own spectrum = truth]
  A --> C[correction assuming a<br/>flat spectrum = pipeline]
  B --> D[error left = pipeline − truth<br/>per star, per exposure]
  C --> D
  A --> E[80 synthetic spectra<br/>through the same ice] --> F[colour correction table<br/>per detector and pass]
  F --> G[error left after<br/>the colour correction]
  D --> G
```

Units: mmag (1 mmag = 0.1 %); above zero means the star looks too faint. The "v3 floor" is the typical
error of the full-spectrum correction measured on real photometry. Anything below it is too small to matter.

## Figures, in reading order

1. **`1_headline.png`**: the answer. For each filter, the largest typical error on any pass, with and
   without the colour correction, next to the v3 floor (log scale). The bar is the *total* error,
   √(median² + scatter²); a black tick marks its median part. Without a colour correction F062
   (14 mmag) and F087 (2.1) are above the floor. With it (curved in colour, free offset, fitted to
   80 model spectra only) every filter improves (1.8× in F062 to 12× in F129): F062 7.4, F087 0.9, F146 1.2 → 0.15,
   F158 0.8 → 0.13 mmag (reference stars). F062 star-to-star scatter stays large (~7 mmag).
2. **`2a_error_by_colour_vs_time.png`**: the problem. Error over time for the bluest, middle and reddest
   third of the stars. The thirds separate, so the error depends on colour.
   **`2b_error_vs_colour_worst_pass.png`**: the same on the worst pass, one dot per star. The trend with
   colour is smooth, which is what makes a colour correction work.
3. **`3_error_vs_ice_thickness.png`**: why. The error grows with how much the ice has changed since the
   zeropoint date. No ice change means no error.
4. **`4_colour_term_size.png`**: how big the colour correction is (mmag per magnitude of colour), per
   detector and pass. The spread at large ice changes comes from the thick-ice passes (Oct 14, Oct 18, Nov 06).
5. **`5_correction_vs_time_car201.png`** (reference stars) and **`5_correction_vs_time_allsnr10.png`**
   (all stars with S/N ≥ 10): the fix over time, before and after the colour correction.

## Numbers behind the plots

`model_colour_worst_*.csv` (figures 1 and 5), `model_colour_summary_*.csv` (5), `summary_filter_day.csv`
(2–3), `colour_term_filter_day_sca.csv` (4).
"""


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--out-dir', required=True)
    p.add_argument('--t-cal', default='2026-10-27T05:40:00')
    p.add_argument('--skip-parts', action='store_true', help='only figures 1, 4, 5 (no parquet read)')
    a = p.parse_args()
    a.fig_dir = f'{a.out_dir}/figures'
    os.makedirs(a.fig_dir, exist_ok=True)
    worst = {k: pd.read_csv(f'{a.out_dir}/model_colour_worst_{k}.csv').set_index(['filter', 'variant'])
             for k in ('car201', 'allsnr10')}
    wn = {f: worst['car201'].loc[(f, NONE), 'worst_abs_median'] for f in FILTS}
    fo = order(wn)
    summ = {k: pd.read_csv(f'{a.out_dir}/model_colour_summary_{k}.csv') for k in ('car201', 'allsnr10')}
    for k in summ:
        total_worst(summ[k]).to_csv(f'{a.fig_dir}/1_headline_values_{k}.csv', float_format='%.3f')
    fig1(a, summ)
    fig4(a, fo)
    for k, label in (('car201', 'reference stars'), ('allsnr10', 'all stars with S/N ≥ 10')):
        s = pd.read_csv(f'{a.out_dir}/model_colour_summary_{k}.csv')
        nst = pd.read_csv(f'{a.out_dir}/model_colour_nstars_{k}.csv', index_col='filter')
        fig5(a, k, label, s, nst, fo)
    if not a.skip_parts:
        t, _ = load_parts(a)
        fig2a(a, t, fo)
        fig2b(a, t, fo)
        fig3(a, t, fo)
    with open(f'{a.fig_dir}/README.md', 'w') as fh:
        fh.write(README.format(tcal=a.t_cal[:10]))
    print('wrote README.md')


if __name__ == '__main__':
    main()
