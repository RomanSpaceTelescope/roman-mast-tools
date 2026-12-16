"""Step 2 of 2 (login node, a few seconds): draw the PID 1084 F158 depth figure from the prep .npz.

usage: python fig_depth_f158_plot.py LAYERS_NPZ OUT_STEM [STYLE_JSON]

Everything about the look is in STYLE below. To tweak, edit STYLE here or put overrides in a JSON file
(same keys, nested dicts merged), e.g.  {"stretch": {"a": 0.03}, "filters": {"F106": {"show": false}}}.
The layers come from fig_depth_f158_prep.py (SLURM, once):
  img (F158, north up), depth (smoothed m5 map), cov_<F158|F106|F129|F184> (coverage fractions);
and from fig_depth_f158_addfoot.py: cov_/n_/meta_<name> for each spectroscopic footprint layer (see STYLE['spec']).
"""
import sys, json, copy
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from astropy.io import fits
from astropy.wcs import WCS
from astropy.visualization import AsinhStretch, LogStretch, SqrtStretch, LinearStretch, ImageNormalize

STYLE = {
    'figsize_w': 7.2,                      # inches (AAS two-column figure* width); height follows the aspect
    'font': {'family': 'serif', 'size': 9, 'legend': 7.5},
    'cmap': 'Greys',                       # 'Greys' = dark sources on white; 'gray' = white on black
    'stretch': {'kind': 'asinh', 'a': 0.015, 'lo_pct': 5, 'med_k': 2.5, 'hi_pct': 99.8},  # vmin = med - k*(med - p_lo)
    'crop': None,                          # [x0, x1, y0, y1] in npz pixels, or None for all
    'f158_edge': {'show': True, 'color': '#2c7bb6', 'lw': 1.2},
    'depth': {'levels': [27.0, 27.5, 28.0], 'colors': ['#f9a825', '#f46d43', '#c51b1b'], 'lw': 1.2},
    'filters': {                           # drawn in this order (widest first, so nested lines all show)
        'F184': {'show': True, 'color': '0.55', 'ls': '-', 'lw': 4.0},
        'F129': {'show': True, 'color': '#1b7837', 'ls': '-', 'lw': 2.0},
        'F106': {'show': True, 'color': '#6a3d9a', 'ls': [0, [2, 1.5]], 'lw': 1.1},
    },
    'filter_fill': {'show': True, 'color': '#1b7837', 'alpha': 0.07},   # where all shown filters overlap
    # slitless spectroscopy footprints (layers added by fig_depth_f158_addfoot.py); drawn in this order.
    # 'hatch': None for outline only; 'label' may use {n_exposures} {n_visits} {area} {t} (exposure time, s).
    'spec': {
        'p1088_grism': {'show': True, 'color': '#c51b7d', 'ls': '-', 'lw': 1.8, 'hatch': '//', 'hatch_lw': 0.5,
                        'label': 'PID 1088 grism, {n_exposures}×{t} s  ({area:.2f} deg$^2$)'},
        'p1033_grism': {'show': True, 'color': '#c51b7d', 'ls': [0, [4, 2]], 'lw': 1.4, 'hatch': None,
                        'label': 'PID 1033 grism, {n_exposures}×{t} s  ({area:.2f} deg$^2$)'},
        'p1084_prism': {'show': True, 'color': '#8c510a', 'ls': '-', 'lw': 1.6, 'hatch': '\\\\', 'hatch_lw': 0.5,
                        'label': 'PID 1084 prism, {n_exposures}×{t} s  ({area:.2f} deg$^2$)'},
        'p1088_prism': {'show': True, 'color': '#8c510a', 'ls': [0, [4, 2]], 'lw': 1.3, 'hatch': None,
                        'label': 'PID 1088 prism, {n_exposures}×{t} s  ({area:.2f} deg$^2$)'},
        'p1033_prism': {'show': True, 'color': '#8c510a', 'ls': [0, [1, 1.5]], 'lw': 1.3, 'hatch': None,
                        'label': 'PID 1033 prism, {n_exposures}×{t} s  ({area:.2f} deg$^2$)'},
    },
    'legend_spec': {'loc': 'upper right', 'title': 'slitless spectroscopy (area inside F158)', 'separate': True},
    'legend_depth': {'loc': 'lower left', 'title': 'F158 5σ point-source depth (AB)'},
    'legend_other': {'loc': 'lower right', 'title': 'other filters overlapping F158'},
    'grid': {'show': True, 'color': '0.5', 'alpha': 0.3, 'lw': 0.5},
    'scalebar': {'show': True, 'arcmin': 10, 'x': 0.05, 'y': 0.86},     # axes fractions
    'compass': {'show': True, 'x': 0.10, 'y': 0.66, 'len': 0.06},
    'title': {'show': True, 'text': 'Roman WFI  PID 1084  F158'},
    'dpi_png': 250,
}


def merge(a, b):
    for k, v in b.items():
        a[k] = merge(a.get(k, {}), v) if isinstance(v, dict) and isinstance(a.get(k), dict) else v
    return a


def main(npz, out, style_json=None):
    S = copy.deepcopy(STYLE)
    if style_json:
        merge(S, json.load(open(style_json)))
    Z = np.load(npz)
    img, dep = Z['img'], Z['depth']
    w = WCS(fits.Header.fromstring(str(Z['wcs'])))
    A = json.loads(str(Z['areas'])); AD = json.loads(str(Z['depth_areas'])); AD = AD.get('area_deg2', AD)
    adep = lambda m: next((v for k, v in AD.items() if abs(float(k) - m) < 1e-3), None)
    ny, nx = img.shape
    plt.rcParams.update({'font.family': S['font']['family'], 'mathtext.fontset': 'dejavuserif', 'font.size': S['font']['size']})
    st = S['stretch']; v = img[np.isfinite(img)]
    lo, med, hi = np.percentile(v, [st['lo_pct'], 50, st['hi_pct']])
    stretch = {'asinh': lambda: AsinhStretch(st['a']), 'log': lambda: LogStretch(), 'sqrt': SqrtStretch,
               'linear': LinearStretch}[st['kind']]()
    norm = ImageNormalize(vmin=med - st['med_k'] * (med - lo), vmax=hi, stretch=stretch)
    x0, x1, y0, y1 = S['crop'] or [0, nx, 0, ny]
    fig = plt.figure(figsize=(S['figsize_w'], S['figsize_w'] * (y1 - y0) / (x1 - x0) + 0.6))
    ax = fig.add_subplot(projection=w)
    ax.imshow(img, origin='lower', cmap=S['cmap'], norm=norm, interpolation='antialiased')
    lsty = lambda ls: (ls[0], tuple(ls[1])) if isinstance(ls, list) else ls

    hd = []
    if S['f158_edge']['show']:
        e = S['f158_edge']; ax.contour(Z['cov_F158'], levels=[0.5], colors=[e['color']], linewidths=e['lw'])
        hd.append(Line2D([], [], color=e['color'], lw=1.6, label=f"F158 edge, $m_5 \\gtrsim 26$  ({adep(26.0):.2f} deg$^2$)"))
    D = S['depth']
    if D['levels']:
        ax.contour(dep, levels=D['levels'], colors=D['colors'], linewidths=D['lw'])
    for l, c in zip(D['levels'], D['colors']):
        a = adep(l); hd.append(Line2D([], [], color=c, lw=1.6, label=f'$m_5 = {l:.1f}$' + (f'  ({a:.2f} deg$^2$)' if a else '')))

    ho = []
    shown = [k for k, f in S['filters'].items() if f['show'] and f'cov_{k}' in Z]
    if shown and S['filter_fill']['show']:
        ff = S['filter_fill']
        ax.contourf(np.minimum.reduce([Z[f'cov_{k}'] for k in shown]), levels=[0.5, 2], colors=[ff['color']], alpha=ff['alpha'])
    for k in shown:
        f = S['filters'][k]
        ax.contour(Z[f'cov_{k}'], levels=[0.5], colors=[f['color']], linewidths=f['lw'], linestyles=[lsty(f['ls'])])
        ho.append(Line2D([], [], color=f['color'], ls=lsty(f['ls']), lw=f['lw'], label=f"{k}  ({A[k]:.2f} deg$^2$)"))
    hs = []
    for k, sp in S['spec'].items():
        if not sp['show'] or f'cov_{k}' not in Z:
            continue
        m = json.loads(str(Z[f'meta_{k}'])); t = m.get('t_exp', ['?']); t = f"{t[0]:.0f}" if len(t) == 1 else '/'.join(f'{x:.0f}' for x in t)
        if sp.get('hatch'):
            plt.rcParams['hatch.color'] = sp['color']; plt.rcParams['hatch.linewidth'] = sp.get('hatch_lw', 0.5)
            ax.contourf(Z[f'cov_{k}'], levels=[0.5, 2], colors='none', hatches=[sp['hatch']])
        ax.contour(Z[f'cov_{k}'], levels=[0.5], colors=[sp['color']], linewidths=sp['lw'], linestyles=[lsty(sp['ls'])])
        lab = sp['label'].format(n_exposures=m['n_exposures'], n_visits=m['n_visits'], area=m['area_f158'], t=t)
        hs.append(Patch(facecolor='none', edgecolor=sp['color'], hatch=sp['hatch'], lw=1.2, ls=lsty(sp['ls']), label=lab)
                  if sp.get('hatch') else Line2D([], [], color=sp['color'], lw=sp['lw'], ls=lsty(sp['ls']), label=lab))
    if not S['legend_spec'].get('separate', True):
        ho += hs; hs = []
    fs = S['font']['legend']
    leg = ax.legend(handles=hd, loc=S['legend_depth']['loc'], fontsize=fs, framealpha=0.9,
                    title=S['legend_depth']['title'], title_fontsize=fs)
    if ho:
        ax.add_artist(leg)
        l2 = ax.legend(handles=ho, loc=S['legend_other']['loc'], fontsize=fs, framealpha=0.9,
                       title=S['legend_other']['title'], title_fontsize=fs)
    if hs:
        ax.add_artist(l2) if ho else ax.add_artist(leg)
        ax.legend(handles=hs, loc=S['legend_spec']['loc'], fontsize=fs, framealpha=0.9,
                  title=S['legend_spec']['title'], title_fontsize=fs)
    ax.coords[0].set_axislabel('Right Ascension (ICRS)'); ax.coords[1].set_axislabel('Declination (ICRS)')
    ax.coords[0].set_major_formatter('hh:mm'); ax.coords[1].set_major_formatter('dd:mm')
    g = S['grid']
    if g['show']:
        ax.coords.grid(color=g['color'], alpha=g['alpha'], ls=':', lw=g['lw'])
    ax.set_xlim(x0 - 0.5, x1 - 0.5); ax.set_ylim(y0 - 0.5, y1 - 0.5)
    W, H = x1 - x0, y1 - y0
    if S['scalebar']['show']:
        sb = S['scalebar']; L = sb['arcmin'] * 60 / abs(w.proj_plane_pixel_scales()[0].to_value('arcsec'))
        bx, by = x0 + sb['x'] * W, y0 + sb['y'] * H
        ax.plot([bx, bx + L], [by, by], color='k', lw=2)
        ax.text(bx + L / 2, by + 0.012 * H, f"{sb['arcmin']}′", ha='center', va='bottom')
    if S['compass']['show']:
        c = S['compass']; cx, cy = x0 + c['x'] * W, y0 + c['y'] * H; ra, de = w.pixel_to_world_values(cx, cy)
        for dra, dde, t in ((0, 0.08, 'N'), (0.08 / np.cos(np.radians(de)), 0, 'E')):
            px, py = w.world_to_pixel_values(ra + dra, de + dde); u = np.array([px - cx, py - cy]); u = u / np.hypot(*u) * c['len'] * H
            ax.annotate('', (cx + u[0], cy + u[1]), (cx, cy), arrowprops=dict(arrowstyle='->', lw=1.2, color='k'))
            ax.text(cx + 1.3 * u[0], cy + 1.3 * u[1], t, ha='center', va='center')
    if S['title']['show']:
        ax.text(0.02, 0.985, S['title']['text'], transform=ax.transAxes, va='top', fontsize=S['font']['size'],
                bbox=dict(fc='w', ec='none', alpha=0.85))
    fig.tight_layout(); fig.savefig(out + '.pdf', dpi=300); fig.savefig(out + '.png', dpi=S['dpi_png']); print(out)


if __name__ == '__main__':
    main(*sys.argv[1:4])
