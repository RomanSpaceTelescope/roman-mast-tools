#!/usr/bin/env python
"""Standard diagnostic plots for a roman-catalog program catalog.

roman-catalog merges a program's exposures into one multi-filter source
catalog. This tool summarizes it in a few plots and one table:

    {prefix}_cmd.png        Hess diagrams: color-magnitude density, one column per
                            filter pair (adjacent filters by default), stars on top,
                            galaxies below
    {prefix}_ccd.png        color-color diagrams (consecutive filter triplets)
    {prefix}_counts.png     number counts per filter (per deg^2 per mag), stars and
                            galaxies, with the turnover magnitude
    {prefix}_depth.png      magnitude error vs magnitude per filter, with the 5 and
                            10 sigma limits of stars and galaxies
    {prefix}_repeat.png     repeatability: each detection minus the source's mean,
                            observed scatter vs the scatter the errors predict
                            (needs {prefix}_detections.csv)
    {prefix}_gaia.png       Roman minus Gaia RP vs Gaia G-RP for matched stars: a
                            tight sequence means consistent zeropoints across SCAs
    {prefix}_sky.png        sky coverage: source density and number of filters
    {prefix}_summary.csv    per filter: counts, area, turnover, 5/10 sigma depths,
                            repeatability floor, error scaling, Gaia offset
    {prefix}_repeat_exposures.csv
                            per exposure: median offset of its bright stars from
                            their mean (exposure-to-exposure zeropoint check)

Magnitudes are AB from the catalog's microjansky fluxes, so they are only as
good as the zeropoints roman-phot used (`zp_ab` in each exposure's summary).
roman-phot's fallback zp_ab = 27.5 shifts every magnitude by the same amount;
the Gaia plot shows such an offset.

Usage
-----
    roman-catalog-plots /data/phot/01062                  # -> 01062/analysis/catalog_plots/
    roman-catalog-plots /data/phot/01062/catalog/01062_catalog.csv --out-dir plots
    roman-catalog-plots /data/phot/01062 --filter F087,F106,F158
    roman-catalog-plots /data/phot/01062 --cmd F087-F158,F106-F184 --ccd F087-F106:F106-F158
    roman-catalog-plots /data/phot/01062 --only cmd,ccd
"""

import argparse
import contextlib
import functools
import glob
import os
import re
import sys

import numpy as np

import roman_cmdlog

AB_UJY_ZP = 23.9
SIGMA_TO_MAGERR = 2.5 / np.log(10)        # mag error of a 1-sigma flux error, per 1/SNR

# Pivot wavelengths (micron) set the filter order (blue to red).
PIVOT_UM = {'f062': 0.620, 'f087': 0.869, 'f106': 1.060, 'f129': 1.293, 'f146': 1.464,
            'f158': 1.577, 'f184': 1.842, 'f213': 2.115}

PLOTS = ('cmd', 'ccd', 'counts', 'depth', 'repeat', 'gaia', 'sky')

# Colors: the repo's dark chart surface; stars and galaxies are categorical
# slots 1 and 2 (validated as a pair for scatter on this surface). theme('light')
# swaps in the white-background set (roman-trend, roman-ice): the same slots'
# light-mode steps, validated as a pair on white, dark ink.
_SURFACE = '#1a1a19'
_TEXT = '#c3c2b7'
_INK = '#ffffff'
_GRID = '#3a3a37'
_STAR = '#3987e5'
_GALAXY = '#d95926'
_ALL = '#c3c2b7'
_ACCENT = '#e5a039'         # model curves next to the data (roman-ice)
_THEME = 'dark'

_THEMES = {
    'dark': dict(_SURFACE='#1a1a19', _TEXT='#c3c2b7', _INK='#ffffff', _GRID='#3a3a37',
                 _STAR='#3987e5', _GALAXY='#d95926', _ALL='#c3c2b7', _ACCENT='#e5a039'),
    'light': dict(_SURFACE='#ffffff', _TEXT='#52514e', _INK='#0b0b0b', _GRID='#e1e0d9',
                  _STAR='#2a78d6', _GALAXY='#eb6834', _ALL='#52514e', _ACCENT='#b56a00'),
}

# One line colour per SCA on the light surface: 9 OKLCH hues 40 deg apart at
# two lightnesses (SCAs 1-9 lighter, 10-18 darker and 20 deg off), neighbouring
# SCAs 160 deg apart in hue and SCA n vs n + 9 too; every colour >= 3:1 on white
# (tab20's pale half is not).
_SCA_COLORS_LIGHT = ('#ca5551', '#009b8c', '#bc5694', '#3a9742', '#9565c7', '#8f8300',
                     '#537bd9', '#bb6900', '#0090c3', '#006675', '#89334c', '#006944',
                     '#753a79', '#466000', '#504994', '#734e00', '#005993', '#893a0e')

_MAG_RE = re.compile(r'^(f\d{3})_mag$')
_CAT_RE = re.compile(r'^(?P<prefix>.+)_catalog\.(?P<ext>csv|parquet|fits)$')


def _log(msg):
    print(f'[roman_catalog_plots] {msg}', file=sys.stderr)


# ---------------------------------------------------------------------------
# Reading
# ---------------------------------------------------------------------------

def find_catalog(path):
    """(catalog path, detections path or None, default output dir) for PATH.

    PATH is a roman-catalog file, the catalog/ folder, or the program folder
    holding catalog/.
    """
    if os.path.isfile(path):
        cat = path
        out = os.path.dirname(os.path.abspath(path))
        prog = os.path.dirname(out)
        if os.path.basename(out) == 'catalog' and os.path.isdir(os.path.join(prog, 'exposures')):
            out = os.path.join(prog, 'analysis', 'catalog_plots')
    else:
        d = os.path.join(path, 'catalog') if os.path.isdir(os.path.join(path, 'catalog')) else path
        hits = sorted(f for f in glob.glob(os.path.join(d, '*_catalog.*'))
                      if _CAT_RE.match(os.path.basename(f)))
        if not hits:
            raise SystemExit(f'[roman_catalog_plots] no *_catalog.(csv|parquet|fits) in {d}')
        cat = hits[0]
        prog = os.path.dirname(os.path.abspath(d))
        out = (os.path.join(prog, 'analysis', 'catalog_plots')
               if os.path.isdir(os.path.join(prog, 'exposures')) else d)
    m = _CAT_RE.match(os.path.basename(cat))
    det = None
    if m:
        det = os.path.join(os.path.dirname(cat), f'{m["prefix"]}_detections.{m["ext"]}')
        det = det if os.path.exists(det) else None
    return cat, det, out


def _read(path, want=None):
    """Table with only the columns in `want` (a callable on the name), if given."""
    from astropy.table import Table
    if path.endswith('.csv'):
        with open(path) as f:
            line = f.readline()
            while line.startswith('#'):
                line = f.readline()
            header = line.strip().split(',')
        keep = [n for n in header if want(n)] if want else None
        return Table.read(path, format='ascii.csv', include_names=keep, fast_reader=True)
    t = Table.read(path)
    return t[[n for n in t.colnames if want(n)]] if want else t


def _arr(t, name, dtype=float, fill=np.nan):
    if name not in t.colnames:
        return np.full(len(t), fill, dtype=dtype)
    c = t[name]
    return np.asarray(c.filled(fill) if hasattr(c, 'filled') else c, dtype=dtype)


def _bool(t, name):
    c = t[name]
    if c.dtype.kind == 'b':
        return np.asarray(c.filled(False) if hasattr(c, 'filled') else c, bool)
    return np.char.lower(np.asarray(c, str)) == 'true'


def filter_order(names):
    return sorted(names, key=lambda f: (PIVOT_UM.get(f, int(f[1:]) / 100.0), f))


def load_catalog(path, filters=None):
    """Catalog columns as arrays: dict with 'class', 'ra', ..., and per filter
    {f: {'mag', 'err', 'nobs', 'flux', 'flux_err'}}; plus the ordered filter list."""
    base = {'roman_source_id', 'ra', 'dec', 'class', 'n_det', 'n_filters', 'n_bright_star',
            'gaia_g_mag', 'gaia_rp_mag'}
    t = _read(path, lambda n: n in base or bool(re.match(
        r'^f\d{3}_(flux|flux_err|mag|mag_err|nobs)$', n)))
    have = filter_order([m[1] for m in map(_MAG_RE.match, t.colnames) if m])
    if filters:
        want = [f.lower() for f in filters]
        missing = [f for f in want if f not in have]
        if missing:
            raise SystemExit(f'[roman_catalog_plots] filter(s) {",".join(missing)} not in '
                             f'the catalog (it has {",".join(have)})')
        have = want
    cat = {'n': len(t), 'id': np.asarray(t['roman_source_id'], str),
           'class': np.asarray(t['class'], str)}
    for c in ('ra', 'dec', 'gaia_g_mag', 'gaia_rp_mag'):
        cat[c] = _arr(t, c)
    cat['n_bright_star'] = _arr(t, 'n_bright_star', int, 0)
    for f in have:
        cat[f] = {'mag': _arr(t, f'{f}_mag'), 'err': _arr(t, f'{f}_mag_err'),
                  'nobs': _arr(t, f'{f}_nobs', int, 0), 'flux': _arr(t, f'{f}_flux'),
                  'flux_err': _arr(t, f'{f}_flux_err')}
    return cat, have


def load_detections(path):
    t = _read(path, lambda n: n in {'roman_source_id', 'exp_label', 'filter', 'sca', 'kind',
                                    'flux', 'flux_err', 'in_mean'})
    return {'id': np.asarray(t['roman_source_id'], str),
            'exp_label': np.asarray(t['exp_label'], str),
            'filter': np.char.lower(np.asarray(t['filter'], str)),
            'sca': _arr(t, 'sca', int, 0), 'kind': np.asarray(t['kind'], str),
            'flux': _arr(t, 'flux'), 'flux_err': _arr(t, 'flux_err'),
            'in_mean': _bool(t, 'in_mean')}


# ---------------------------------------------------------------------------
# Statistics
# ---------------------------------------------------------------------------

def robust_sigma(x):
    x = x[np.isfinite(x)]
    if len(x) == 0:
        return np.nan
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def binned(x, y, edges, func=np.median, min_n=20):
    """(bin centers, func(y) per bin); NaN where a bin holds fewer than min_n."""
    idx = np.digitize(x, edges) - 1
    out = np.full(len(edges) - 1, np.nan)
    for i in range(len(edges) - 1):
        v = y[idx == i]
        v = v[np.isfinite(v)]
        if len(v) >= min_n:
            out[i] = func(v)
    return 0.5 * (edges[1:] + edges[:-1]), out


def crossing(centers, values, level, n_anchor=3):
    """Magnitude where the binned median mag error reaches `level`; (mag, extrapolated).

    If the catalog stops before the error gets there (the detection threshold
    cut it off), extend from the faintest `n_anchor` bins with the
    background-limited slope, error ~ 10**(0.4 m). Brighter sources have a
    shallower slope, so this errs on the shallow side.
    """
    ok = np.isfinite(values) & (values > 0)
    c, v = centers[ok], values[ok]
    above = np.flatnonzero(v >= level)
    if len(above) and above[0] > 0:
        i = above[0]
        return float(np.interp(level, [v[i - 1], v[i]], [c[i - 1], c[i]])), False
    if len(above) or len(c) < n_anchor:
        return np.nan, False
    m0 = np.mean(c[-n_anchor:])
    e0 = 10 ** np.mean(np.log10(v[-n_anchor:]))
    return float(m0 + 2.5 * np.log10(level / e0)), True


def sky_area_deg2(ra, dec, cell_arcsec=20.0):
    """Area covered by sources: occupied cells on a tangent-plane grid (approximate)."""
    ok = np.isfinite(ra) & np.isfinite(dec)
    if not ok.any():
        return np.nan
    ra, dec = ra[ok], dec[ok]
    ra0, dec0 = np.median(ra), np.median(dec)
    x = ((ra - ra0 + 180.0) % 360.0 - 180.0) * np.cos(np.radians(dec0)) * 3600.0
    y = (dec - dec0) * 3600.0
    cells = np.unique(np.floor(x / cell_arcsec).astype(np.int64) * 1_000_003
                      + np.floor(y / cell_arcsec).astype(np.int64))
    return len(cells) * (cell_arcsec / 3600.0) ** 2


def good_mag(cat, f, max_err):
    d = cat[f]
    return np.isfinite(d['mag']) & np.isfinite(d['err']) & (d['err'] < max_err)


def default_cmd_pairs(filters):
    return [(a, b) for a, b in zip(filters[:-1], filters[1:])]


def default_ccd_triplets(filters):
    return [((a, b), (b, c)) for a, b, c in zip(filters[:-2], filters[1:-1], filters[2:])]


def _color_range(c, lo=0.5, hi=99.5, pad=0.15, clip=(-3.0, 5.0)):
    c = c[np.isfinite(c)]
    if len(c) < 2:
        return -1.0, 2.0
    a, b = np.percentile(c, [lo, hi])
    a, b = max(a - pad, clip[0]), min(b + pad, clip[1])
    return (a, b) if b > a else (a - 0.5, a + 0.5)


# ---------------------------------------------------------------------------
# Plot helpers
# ---------------------------------------------------------------------------

@contextlib.contextmanager
def theme(name):
    """Draw with the 'dark' (default) or 'light' (white background) colours
    inside the block: swaps this module's colour constants, which every helper
    and caller reads at draw time. Not thread-safe."""
    global _THEME
    g = globals()
    saved = {k: g[k] for k in _THEMES['dark']}
    saved_theme = _THEME
    g.update(_THEMES[name])
    _THEME = name
    try:
        yield
    finally:
        g.update(saved)
        _THEME = saved_theme


def themed(name):
    """Decorator: run the plotting function inside theme(name)."""
    def deco(fn):
        @functools.wraps(fn)
        def wrapper(*args, **kwargs):
            with theme(name):
                return fn(*args, **kwargs)
        return wrapper
    return deco


def sca_colors():
    """{SCA: colour} for one line per SCA: tab20 on the dark surface, a set that
    stays legible on white in the light theme."""
    if _THEME == 'light':
        return {s: _SCA_COLORS_LIGHT[s - 1] for s in range(1, 19)}
    import matplotlib
    tab = matplotlib.colormaps['tab20']
    return {s: tab((s - 1) % 20) for s in range(1, 19)}


def group_cmap():
    """Blue-to-red colormap for stellar colour groups: coolwarm on the dark
    surface; on white, blue - violet - red (coolwarm's pale grey middle vanishes)."""
    if _THEME == 'light':
        from matplotlib.colors import LinearSegmentedColormap
        return LinearSegmentedColormap.from_list('bvr', ['#1f5fbf', '#7a3e9d', '#c8301e'])
    import matplotlib
    return matplotlib.colormaps['coolwarm']


def _plt():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    return plt


def _style(ax):
    ax.set_facecolor(_SURFACE)
    ax.tick_params(colors=_TEXT, labelsize=8)
    for sp in ax.spines.values():
        sp.set_color(_GRID)
    ax.xaxis.label.set_color(_TEXT)
    ax.yaxis.label.set_color(_TEXT)
    ax.title.set_color(_INK)
    ax.grid(True, color=_GRID, lw=0.5, alpha=0.6)
    ax.set_axisbelow(True)


def _grid(plt, n, panel=(3.6, 3.2), ncols=None):
    ncols = ncols or (n if n <= 3 else int(np.ceil(np.sqrt(n))))
    nrows = int(np.ceil(n / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(panel[0] * ncols, panel[1] * nrows + 0.6),
                             facecolor=_SURFACE, squeeze=False)
    axes = axes.ravel()
    for ax in axes[n:]:
        ax.set_visible(False)
    for ax in axes[:n]:
        _style(ax)
    return fig, axes[:n]


def _density_cmap(hue):
    from matplotlib.colors import LinearSegmentedColormap
    if _THEME == 'light':       # pale tint of the hue (few) -> hue -> near black (many)
        from matplotlib.colors import to_rgb
        pale = tuple(0.8 + 0.2 * c for c in to_rgb(hue))
        return LinearSegmentedColormap.from_list('d', [pale, hue, '#141413'])
    return LinearSegmentedColormap.from_list('d', ['#2b2b29', hue, '#f4f3ee'])


def _finish(fig, plt, path, title, legend=None, ncol=None):
    """ncol: legend entries per row (default all in one row)."""
    rows = 0
    if legend:
        ncol = ncol or len(legend)
        rows = -(-len(legend) // ncol)
        fig.legend(handles=legend, loc='lower center', ncol=ncol, frameon=False,
                   labelcolor=_TEXT, fontsize=9)
    if title:
        fig.suptitle(title, color=_INK, fontsize=11)
    fig.tight_layout(rect=(0, 0.05 * rows, 1, 0.95))
    fig.savefig(path, dpi=130, facecolor=_SURFACE)
    plt.close(fig)
    _log(f'wrote {path}')


def _legend(plt, items):
    return [plt.Line2D([], [], ls=ls, marker=mk, color=c, label=lab, markersize=6, lw=1.5)
            for c, lab, mk, ls in items]


def _note(ax, text, loc='upper left'):
    x, ha = (0.03, 'left') if 'left' in loc else (0.97, 'right')
    y, va = (0.97, 'top') if 'upper' in loc else (0.03, 'bottom')
    ax.text(x, y, text, transform=ax.transAxes, ha=ha, va=va, fontsize=7.5, color=_TEXT,
            family='monospace')


def _F(f):
    return f.upper()


# ---------------------------------------------------------------------------
# The plots
# ---------------------------------------------------------------------------

def plot_cmd(cat, pairs, path, *, max_err, title):
    """Hess diagrams: log density of (b - r, r), stars on top row, galaxies below."""
    from matplotlib.colors import LogNorm
    plt = _plt()
    n = len(pairs)
    fig, axes = plt.subplots(2, n, figsize=(3.4 * n + 0.6, 7.0), facecolor=_SURFACE,
                             squeeze=False)
    for j, (b, r) in enumerate(pairs):
        ok = good_mag(cat, b, max_err) & good_mag(cat, r, max_err)
        col = cat[b]['mag'] - cat[r]['mag']
        mag = cat[r]['mag']
        xlim = _color_range(col[ok])
        ylim = (np.nanpercentile(mag[ok], 99.8) + 0.3, np.nanpercentile(mag[ok], 0.1) - 0.3) \
            if ok.sum() > 10 else (28, 14)
        for i, (cls, hue) in enumerate((('star', _STAR), ('galaxy', _GALAXY))):
            ax = axes[i, j]
            _style(ax)
            m = ok & (cat['class'] == cls)
            if m.sum():
                h, xe, ye = np.histogram2d(col[m], mag[m], bins=(80, 80),
                                           range=(xlim, sorted(ylim)))
                h = np.ma.masked_equal(h.T, 0)
                if h.count():
                    ax.pcolormesh(xe, ye, h, cmap=_density_cmap(hue),
                                  norm=LogNorm(1, max(2, h.max())), rasterized=True)
            ax.set_xlim(xlim)
            ax.set_ylim(ylim)
            ax.set_xlabel(f'{_F(b)} - {_F(r)} (AB)', fontsize=9)
            ax.set_ylabel(f'{_F(r)} (AB)', fontsize=9)
            ax.set_title(f'{"stars" if cls == "star" else "galaxies"}  {_F(b)}-{_F(r)}',
                         fontsize=9)
            _note(ax, f'N={int(m.sum())}')
    _finish(fig, plt, path, f'{title}: Hess diagrams (both mag errors < {max_err})')


def plot_ccd(cat, triplets, path, *, max_err, title):
    plt = _plt()
    fig, axes = _grid(plt, len(triplets), panel=(4.0, 3.8))
    for ax, ((a, b), (c, d)) in zip(axes, triplets):
        fs = {a, b, c, d}
        ok = np.ones(cat['n'], bool)
        for f in fs:
            ok &= good_mag(cat, f, max_err)
        x = cat[a]['mag'] - cat[b]['mag']
        y = cat[c]['mag'] - cat[d]['mag']
        counts = {}
        for cls, hue, z in (('galaxy', _GALAXY, 2), ('star', _STAR, 3)):
            m = ok & (cat['class'] == cls)
            counts[cls] = int(m.sum())
            ax.scatter(x[m], y[m], s=1.5, color=hue, alpha=0.35, linewidths=0, zorder=z,
                       rasterized=True)
        ax.set_xlim(_color_range(x[ok]))
        ax.set_ylim(_color_range(y[ok]))
        ax.set_xlabel(f'{_F(a)} - {_F(b)} (AB)', fontsize=9)
        ax.set_ylabel(f'{_F(c)} - {_F(d)} (AB)', fontsize=9)
        _note(ax, f'stars {counts["star"]}\ngalaxies {counts["galaxy"]}')
    _finish(fig, plt, path, f'{title}: color-color (all mag errors < {max_err})',
            legend=_legend(plt, [(_STAR, 'star', 'o', ''), (_GALAXY, 'galaxy', 'o', '')]))


def number_counts(cat, filters, *, bin_mag=0.25):
    """Per filter: (bin edges, {class: dN/dm per deg^2}, area_deg2, turnover mag)."""
    out = {}
    for f in filters:
        d = cat[f]
        seen = (d['nobs'] > 0) & np.isfinite(d['mag'])
        area = sky_area_deg2(cat['ra'][seen], cat['dec'][seen])
        if not seen.any():
            out[f] = (None, {}, area, np.nan)
            continue
        lo = np.floor(np.nanpercentile(d['mag'][seen], 0.05))
        hi = np.ceil(np.nanmax(d['mag'][seen]))
        edges = np.arange(lo, hi + bin_mag, bin_mag)
        dens = {}
        for cls in ('all', 'star', 'galaxy'):
            m = seen if cls == 'all' else seen & (cat['class'] == cls)
            dens[cls] = np.histogram(d['mag'][m], edges)[0] / (area * bin_mag)
        peak = 0.5 * (edges[:-1] + edges[1:])[np.argmax(dens['all'])]
        out[f] = (edges, dens, area, float(peak))
    return out


def plot_counts(counts, filters, path, *, title):
    plt = _plt()
    fig, axes = _grid(plt, len(filters))
    for ax, f in zip(axes, filters):
        edges, dens, area, peak = counts[f]
        ax.set_title(_F(f), fontsize=10)
        if edges is None:
            continue
        for cls, hue in (('all', _ALL), ('star', _STAR), ('galaxy', _GALAXY)):
            y = np.where(dens[cls] > 0, dens[cls], np.nan)
            ax.step(edges[:-1], y, where='post', color=hue, lw=1.5)
        ax.set_yscale('log')
        ax.axvline(peak, color=_TEXT, ls='--', lw=0.8)
        ax.set_xlabel(f'{_F(f)} (AB)', fontsize=9)
        ax.set_ylabel('N / deg² / mag', fontsize=9)
        _note(ax, f'peak {peak:.2f}\narea {area * 3600:.0f} arcmin²')
    _finish(fig, plt, path, f'{title}: number counts',
            legend=_legend(plt, [(_ALL, 'all', '', '-'), (_STAR, 'star', '', '-'),
                                 (_GALAXY, 'galaxy', '', '-'),
                                 (_TEXT, 'turnover (peak bin)', '', '--')]))


def depth(cat, filters, *, bin_mag=0.25):
    """Per filter and class: (bin centers, median mag_err, {5: (mag, extrapolated), 10: ...})."""
    out = {}
    for f in filters:
        d = cat[f]
        ok = np.isfinite(d['mag']) & np.isfinite(d['err'])
        out[f] = {}
        if not ok.any():
            continue
        edges = np.arange(np.floor(d['mag'][ok].min()), np.ceil(d['mag'][ok].max()) + bin_mag,
                          bin_mag)
        for cls in ('star', 'galaxy'):
            m = ok & (cat['class'] == cls)
            c, med = binned(d['mag'][m], d['err'][m], edges, min_n=10)
            out[f][cls] = (c, med, {k: crossing(c, med, SIGMA_TO_MAGERR / k) for k in (5, 10)})
    return out


def plot_depth(cat, dep, filters, path, *, title):
    from matplotlib.colors import LogNorm
    plt = _plt()
    fig, axes = _grid(plt, len(filters))
    for ax, f in zip(axes, filters):
        d = cat[f]
        ok = np.isfinite(d['mag']) & np.isfinite(d['err']) & (d['err'] > 0)
        ax.set_title(_F(f), fontsize=10)
        if not ok.any():
            continue
        lo, hi = np.percentile(d['mag'][ok], [0.1, 99.9])
        h, xe, ye = np.histogram2d(d['mag'][ok], np.log10(d['err'][ok]), bins=(90, 90),
                                   range=((lo, hi), (-3.5, 0.0)))
        h = np.ma.masked_equal(h.T, 0)
        if h.count():
            ax.pcolormesh(xe, 10 ** ye, h, cmap=_density_cmap('#6b6a65'),
                          norm=LogNorm(1, max(2, h.max())), rasterized=True)
        ax.set_yscale('log')
        notes = []
        for cls, hue in (('star', _STAR), ('galaxy', _GALAXY)):
            if cls not in dep[f]:
                continue
            c, med, lim = dep[f][cls]
            ax.plot(c, med, color=hue, lw=1.8)
            txt = [f'{k}σ {m:5.2f}{"*" if ext else " "}' for k, (m, ext) in lim.items()]
            notes.append(f'{cls:<6} ' + '  '.join(txt))
            m5, ext = lim[5]
            if ext and np.isfinite(m5):
                last = np.flatnonzero(np.isfinite(med))[-1]
                ax.plot([c[last], m5], [med[last], SIGMA_TO_MAGERR / 5], color=hue, lw=1.0,
                        ls=(0, (2, 2)))
                hi = max(hi, m5 + 0.3)
        for k, ls in ((5, '--'), (10, ':')):
            ax.axhline(SIGMA_TO_MAGERR / k, color=_TEXT, ls=ls, lw=0.8)
        ax.set_xlim(lo, hi)
        ax.set_ylim(10 ** -3.5, 1.0)
        ax.set_xlabel(f'{_F(f)} (AB)', fontsize=9)
        ax.set_ylabel('mag error', fontsize=9)
        if any(ext for cls in dep[f] for _, ext in dep[f][cls][2].values()):
            notes.append('* extrapolated past the faintest bin')
        _note(ax, '\n'.join(notes))
    _finish(fig, plt, path, f'{title}: photometric depth (mean over exposures)',
            legend=_legend(plt, [(_STAR, 'star median', '', '-'),
                                 (_GALAXY, 'galaxy median', '', '-'),
                                 (_TEXT, 'SNR 5', '', '--'), (_TEXT, 'SNR 10', '', ':')]))


def repeatability(cat, det, filters):
    """Per-detection offsets from the source's inverse-variance mean flux.

    For a detection i of a source with mean F (error S) over n >= 2
    detections, f_i - F has variance sigma_i^2 - S^2 (F includes f_i), so
    pull = (f_i - F) / sqrt(sigma_i^2 - S^2) should have unit scatter if the
    errors are right. 'scale' = sigma_i / sqrt(sigma_i^2 - S^2) turns
    f_i - F into a per-detection scatter (sqrt(n / (n-1)) for equal errors).
    Returns {f: dict of arrays} with only stars' detections that went into
    the mean.
    """
    order = np.argsort(cat['id'])
    pos = np.searchsorted(cat['id'], det['id'], sorter=order)
    pos = order[np.clip(pos, 0, len(order) - 1)]
    found = cat['id'][pos] == det['id']
    out = {}
    for f in filters:
        m = found & det['in_mean'] & (det['filter'] == f)
        k = pos[m]
        F, S, nobs = cat[f]['flux'][k], cat[f]['flux_err'][k], cat[f]['nobs'][k]
        fi, si = det['flux'][m], det['flux_err'][m]
        star = cat['class'][k] == 'star'
        with np.errstate(invalid='ignore', divide='ignore'):
            var = si ** 2 - S ** 2
            keep = (nobs >= 2) & star & (F > 0) & (fi > 0) & (var > 0)
            dmag = -2.5 * np.log10(fi / F)
            pull = (fi - F) / np.sqrt(var)
            exp_err = SIGMA_TO_MAGERR * np.sqrt(var) / F
            scale = si / np.sqrt(var)
        out[f] = {'mag': cat[f]['mag'][k][keep], 'mag_err': cat[f]['err'][k][keep],
                  'dmag': dmag[keep], 'pull': pull[keep], 'exp_err': exp_err[keep],
                  'scale': scale[keep],
                  'exp_label': det['exp_label'][m][keep], 'sca': det['sca'][m][keep],
                  'bright': (cat['n_bright_star'][k] > 0)[keep]}
    return out


def repeat_stats(rep, *, floor_err=0.01, faint_err=(0.02, 0.2)):
    """Per filter: the floor (robust sigma of one detection about the mean, dmag x
    scale, in mmag, stars with mean mag_err < floor_err and no saturated
    detection) and the error scale (robust sigma of the
    pull for faint stars, faint_err[0] <= mean mag_err < faint_err[1], where the
    photon noise should dominate)."""
    stats = {}
    for f, r in rep.items():
        hi = (r['mag_err'] < floor_err) & ~r['bright']
        faint = (r['mag_err'] >= faint_err[0]) & (r['mag_err'] < faint_err[1])
        stats[f] = {'n_repeat': len(r['dmag']), 'n_floor': int(hi.sum()),
                    'floor_mmag': 1000 * robust_sigma((r['dmag'] * r['scale'])[hi]),
                    'pull_sigma': robust_sigma(r['pull'][faint])}
    return stats


def plot_repeat(rep, stats, filters, path, *, title):
    from matplotlib.colors import LogNorm
    plt = _plt()
    fig, axes = _grid(plt, len(filters))
    for ax, f in zip(axes, filters):
        r = rep[f]
        ax.set_title(_F(f), fontsize=10)
        lo, hi = np.percentile(r['mag'], [0.2, 99.8])
        h, xe, ye = np.histogram2d(r['mag'], r['dmag'], bins=(80, 80),
                                   range=((lo, hi), (-0.3, 0.3)))
        h = np.ma.masked_equal(h.T, 0)
        if h.count():
            ax.pcolormesh(xe, ye, h, cmap=_density_cmap(_STAR),
                          norm=LogNorm(1, max(2, h.max())), rasterized=True)
        edges = np.arange(np.floor(lo), np.ceil(hi) + 0.25, 0.25)
        c, obs = binned(r['mag'], r['dmag'], edges, robust_sigma)
        _, exp = binned(r['mag'], r['exp_err'], edges)
        for s in (1, -1):
            ax.plot(c, s * obs, color=_INK, lw=1.5)
            ax.plot(c, s * exp, color=_GALAXY, lw=1.5, ls='--')
        ax.axhline(0, color=_TEXT, lw=0.6)
        ax.set_xlim(lo, hi)
        ax.set_ylim(-0.3, 0.3)
        ax.set_xlabel(f'{_F(f)} mean (AB)', fontsize=9)
        ax.set_ylabel('detection - mean (mag)', fontsize=9)
        st = stats[f]
        _note(ax, f'floor {st["floor_mmag"]:.1f} mmag per detection (N={st["n_floor"]})\n'
                  f'faint pull σ {st["pull_sigma"]:.2f}')
    _finish(fig, plt, path, f'{title}: repeatability of stars (detections in the mean)',
            legend=_legend(plt, [(_INK, 'observed ±1σ (robust)', '', '-'),
                                 (_GALAXY, 'expected ±1σ from errors', '', '--')]))


def repeat_by_exposure(rep, *, max_err=0.02):
    """Rows (exp_label, filter, n, median dmag mmag, robust sigma mmag) per exposure."""
    rows = []
    for f, r in rep.items():
        good = (r['mag_err'] < max_err) & ~r['bright']
        for e in np.unique(r['exp_label']):
            m = good & (r['exp_label'] == e)
            rows.append((e, f, int(m.sum()),
                         1000 * np.median(r['dmag'][m]) if m.any() else np.nan,
                         1000 * robust_sigma(r['dmag'][m])))
    return rows


GAIA_REF_COLOR = 0.8        # G - RP where the Roman - RP offset is quoted (K stars)


def gaia_offsets(cat, filters, *, max_err=0.05, bin_color=0.1):
    """Per filter, for Gaia-matched stars: dict with G-RP, m-RP, the running
    median of m-RP vs G-RP, its value at G-RP = GAIA_REF_COLOR and the robust
    scatter about it. RP (0.63-1.05 um) is the Gaia band nearest the WFI filters."""
    g, rp = cat['gaia_g_mag'], cat['gaia_rp_mag']
    out = {}
    for f in filters:
        m = (np.isfinite(g) & np.isfinite(rp) & (cat['class'] == 'star')
             & good_mag(cat, f, max_err))
        x, y = g[m] - rp[m], cat[f]['mag'][m] - rp[m]
        r = {'x': x, 'y': y, 'c': np.array([]), 'med': np.array([]), 'ref': np.nan,
             'sigma': np.nan}
        if len(x) >= 5:
            lo, hi = np.percentile(x, [0.5, 99.5])
            c, med = binned(x, y, np.arange(lo, hi + bin_color, bin_color), min_n=8)
            ok = np.isfinite(med)
            r['c'], r['med'] = c[ok], med[ok]
            if ok.sum() > 1:
                r['sigma'] = robust_sigma(y - np.interp(x, c[ok], med[ok]))
                if c[ok][0] <= GAIA_REF_COLOR <= c[ok][-1]:
                    r['ref'] = float(np.interp(GAIA_REF_COLOR, c[ok], med[ok]))
        out[f] = r
    return out


def plot_gaia(gofs, filters, path, *, title):
    plt = _plt()
    fig, axes = _grid(plt, len(filters))
    for ax, f in zip(axes, filters):
        r = gofs[f]
        ax.set_title(_F(f), fontsize=10)
        if len(r['x']) < 5:
            _note(ax, 'fewer than 5 Gaia stars')
            continue
        ax.scatter(r['x'], r['y'], s=3, color=_STAR, alpha=0.5, linewidths=0, rasterized=True)
        ax.plot(r['c'], r['med'], color=_INK, lw=1.5)
        if np.isfinite(r['ref']):
            ax.plot([GAIA_REF_COLOR], [r['ref']], 'o', color=_INK, ms=5)
        lo, hi = np.percentile(r['x'], [0.5, 99.5])
        ax.set_xlim(lo - 0.1, hi + 0.1)
        if len(r['med']):
            ax.set_ylim(r['med'].min() - 0.6, r['med'].max() + 0.6)
        ax.set_xlabel('Gaia G - RP', fontsize=9)
        ax.set_ylabel(f'{_F(f)} - RP', fontsize=9)
        _note(ax, f'N={len(r["x"])}\nat G-RP={GAIA_REF_COLOR}: {r["ref"]:+.3f}\n'
                  f'σ about median {r["sigma"]:.3f}')
    _finish(fig, plt, path, f'{title}: Roman minus Gaia RP for matched stars',
            legend=_legend(plt, [(_STAR, 'star with a Gaia DR3 match', 'o', ''),
                                 (_INK, 'running median', '', '-')]))


def plot_sky(cat, filters, path, *, title):
    plt = _plt()
    fig, axes = _grid(plt, 2, panel=(5.2, 4.6))
    ra, dec = cat['ra'], cat['dec']
    ok = np.isfinite(ra) & np.isfinite(dec)
    ra0, dec0 = np.median(ra[ok]), np.median(dec[ok])
    x = ((ra - ra0 + 180.0) % 360.0 - 180.0) * np.cos(np.radians(dec0)) * 60.0
    y = (dec - dec0) * 60.0
    nf = np.zeros(cat['n'], int)
    for f in filters:
        nf += cat[f]['nobs'] > 0
    gs = 0.5        # arcmin
    xe = np.arange(np.floor(x[ok].min() / gs) * gs, x[ok].max() + gs, gs)
    ye = np.arange(np.floor(y[ok].min() / gs) * gs, y[ok].max() + gs, gs)
    h = np.histogram2d(x[ok], y[ok], (xe, ye))[0].T / gs ** 2
    ax = axes[0]
    im = ax.pcolormesh(xe, ye, np.ma.masked_equal(h, 0), cmap=_density_cmap(_STAR),
                       vmin=0, vmax=np.percentile(h[h > 0], 99) if (h > 0).any() else 1,
                       rasterized=True)
    cb = fig.colorbar(im, ax=ax)
    cb.set_label('sources / arcmin²', color=_TEXT, fontsize=9)
    ax.set_title('source density', fontsize=10)
    ax = axes[1]
    ix = np.clip(np.digitize(x[ok], xe) - 1, 0, len(xe) - 2)
    iy = np.clip(np.digitize(y[ok], ye) - 1, 0, len(ye) - 2)
    cov = np.zeros((len(ye) - 1, len(xe) - 1))
    np.maximum.at(cov, (iy, ix), nf[ok])
    import matplotlib.colors as mcolors
    # Skip the dark end of the ramp so one-filter cells stand out from empty ones.
    cmap = mcolors.ListedColormap(_density_cmap(_GALAXY)(np.linspace(0.3, 1.0, 256)))
    norm = mcolors.BoundaryNorm(np.arange(0.5, len(filters) + 1.5), cmap.N)
    im = ax.pcolormesh(xe, ye, np.ma.masked_equal(cov, 0), cmap=cmap, norm=norm,
                       rasterized=True)
    cb = fig.colorbar(im, ax=ax, ticks=np.arange(1, len(filters) + 1))
    cb.set_label('filters (most in the cell)', color=_TEXT, fontsize=9)
    ax.set_title('filter coverage', fontsize=10)
    for ax in axes:
        ax.set_aspect('equal')
        ax.invert_xaxis()           # east to the left
        ax.set_xlabel(f'ΔRA cos δ (arcmin) from {ra0:.4f}', fontsize=9)
        ax.set_ylabel(f'ΔDec (arcmin) from {dec0:+.4f}', fontsize=9)
    for cb_ax in fig.axes[2:]:
        cb_ax.tick_params(colors=_TEXT, labelsize=8)
    _finish(fig, plt, path, f'{title}: sky coverage ({cat["n"]} sources)')


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def _parse_pairs(spec, filters):
    """'F106-F158,F087-F129' -> [('f106','f158'), ...]"""
    out = []
    for item in spec.split(','):
        a, b = (s.strip().lower() for s in item.split('-'))
        for x in (a, b):
            if x not in filters:
                raise SystemExit(f'[roman_catalog_plots] {x.upper()} is not among the '
                                 f'filters {",".join(filters)}')
        out.append((a, b))
    return out


def build_parser():
    ap = argparse.ArgumentParser(
        prog='roman-catalog-plots',
        description='Diagnostic plots (Hess and color-color diagrams, number counts, depth, '
                    'repeatability, Gaia comparison, sky coverage) for a roman-catalog '
                    'program catalog.',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument('path', metavar='PATH',
                    help='roman-catalog output: the program folder, its catalog/ folder, or '
                         'a *_catalog.csv/.parquet/.fits file')
    ap.add_argument('--filter', default=None,
                    help='Filters to use, e.g. F087,F106,F158 (default: all in the catalog)')
    ap.add_argument('--cmd', default=None, metavar='B-R,...',
                    help='Color-magnitude pairs, magnitude of the second filter on the y axis '
                         '(default: adjacent filters)')
    ap.add_argument('--ccd', default=None, metavar='A-B:C-D,...',
                    help='Color-color panels, x color : y color (default: consecutive '
                         'filter triplets)')
    ap.add_argument('--max-mag-err', type=float, default=0.2,
                    help='Mag error cut for every filter in a color (0.2 = SNR 5)')
    ap.add_argument('--only', default=None, help=f'Plots to make, from {",".join(PLOTS)}')
    ap.add_argument('--out-dir', default=None,
                    help='Output folder (default: PROGRAM/analysis/catalog_plots for a '
                         'program, else the catalog folder)')
    ap.add_argument('--name', default=None, help='File prefix (default: the catalog prefix)')
    ap.add_argument('--title', default=None, help='Plot title prefix (default: the prefix)')
    return ap


@roman_cmdlog.logged('roman-catalog-plots')
def main(argv=None):
    from astropy.table import Table
    args = build_parser().parse_args(argv)
    cat_path, det_path, out_dir = find_catalog(args.path)
    out_dir = args.out_dir or out_dir
    m = _CAT_RE.match(os.path.basename(cat_path))
    name = args.name or (m['prefix'] if m else 'catalog')
    title = args.title or name
    only = set(args.only.split(',')) if args.only else set(PLOTS)
    bad = only - set(PLOTS)
    if bad:
        raise SystemExit(f'[roman_catalog_plots] unknown plot(s) {",".join(sorted(bad))}; '
                         f'choose from {",".join(PLOTS)}')

    filters = [f.strip() for f in args.filter.split(',')] if args.filter else None
    cat, filters = load_catalog(cat_path, filters)
    _log(f'{cat_path}: {cat["n"]} sources, filters {",".join(_F(f) for f in filters)}')
    if not filters:
        _log('no {filter}_mag columns in the catalog')
        return 1
    os.makedirs(out_dir, exist_ok=True)
    out = lambda s: os.path.join(out_dir, f'{name}_{s}')     # noqa: E731

    pairs = _parse_pairs(args.cmd, filters) if args.cmd else default_cmd_pairs(filters)
    if args.ccd:
        # "A-B:C-D,E-F:G-H" -> [((a, b), (c, d)), ...]
        triplets = [tuple(_parse_pairs(item.replace(':', ','), filters))
                    for item in args.ccd.split(',')]
    else:
        triplets = default_ccd_triplets(filters)

    if 'cmd' in only:
        if pairs:
            plot_cmd(cat, pairs, out('cmd.png'), max_err=args.max_mag_err, title=title)
        else:
            _log('one filter: no color-magnitude diagram')
    if 'ccd' in only:
        if triplets:
            plot_ccd(cat, triplets, out('ccd.png'), max_err=args.max_mag_err, title=title)
        else:
            _log('fewer than three filters: no color-color diagram')

    counts = number_counts(cat, filters)
    dep = depth(cat, filters)
    if 'counts' in only:
        plot_counts(counts, filters, out('counts.png'), title=title)
    if 'depth' in only:
        plot_depth(cat, dep, filters, out('depth.png'), title=title)

    stats = {}
    if 'repeat' in only:
        if det_path is None:
            _log('no *_detections table next to the catalog: skipping the repeatability plot')
        else:
            rep = repeatability(cat, load_detections(det_path), filters)
            stats = repeat_stats(rep)
            # Only filters with repeats: one exposure per pointing gives none.
            fr = [f for f in filters if len(rep[f]['dmag']) >= 20]
            if len(fr) < len(filters):
                _log(f'no repeat detections of stars in '
                     f'{",".join(_F(f) for f in filters if f not in fr)}')
            if fr:
                plot_repeat(rep, stats, fr, out('repeat.png'), title=title)
            rows = repeat_by_exposure(rep)
            if rows:
                t = Table(rows=rows, names=('exp_label', 'filter', 'n_stars', 'median_dmag_mmag',
                                            'sigma_dmag_mmag'))
                for c in ('median_dmag_mmag', 'sigma_dmag_mmag'):
                    t[c].info.format = '.2f'
                t.write(out('repeat_exposures.csv'), format='ascii.csv', overwrite=True)

    gofs = gaia_offsets(cat, filters)
    if 'gaia' in only:
        if any(len(v['x']) for v in gofs.values()):
            plot_gaia(gofs, filters, out('gaia.png'), title=title)
        else:
            _log('no Gaia-matched stars: skipping the Gaia plot')
    if 'sky' in only:
        plot_sky(cat, filters, out('sky.png'), title=title)

    # Per-filter summary.
    s = Table()
    s['filter'] = [_F(f) for f in filters]
    s['n_sources'] = [int((cat[f]['nobs'] > 0).sum()) for f in filters]
    s['n_star'] = [int(((cat[f]['nobs'] > 0) & (cat['class'] == 'star')).sum()) for f in filters]
    s['n_galaxy'] = [int(((cat[f]['nobs'] > 0) & (cat['class'] == 'galaxy')).sum())
                     for f in filters]
    s['area_arcmin2'] = [counts[f][2] * 3600.0 for f in filters]
    s['count_peak_mag'] = [counts[f][3] for f in filters]
    for cls in ('star', 'galaxy'):
        for k in (5, 10):
            s[f'mag_{k}sigma_{cls}'] = [dep[f][cls][2][k][0] if cls in dep[f] else np.nan
                                        for f in filters]
    s['depth_extrapolated'] = [any(ext for cls in dep[f] for _, ext in dep[f][cls][2].values())
                               for f in filters]
    s['repeat_floor_mmag'] = [stats.get(f, {}).get('floor_mmag', np.nan) for f in filters]
    s['err_scale_faint'] = [stats.get(f, {}).get('pull_sigma', np.nan) for f in filters]
    # Depth again with the star errors scaled up to the observed repeat scatter.
    for k in (5, 10):
        col = []
        for f in filters:
            k_err = stats.get(f, {}).get('pull_sigma', np.nan)
            if 'star' in dep[f] and np.isfinite(k_err):
                c, med, _ = dep[f]['star']
                col.append(crossing(c, med * k_err, SIGMA_TO_MAGERR / k)[0])
            else:
                col.append(np.nan)
        s[f'mag_{k}sigma_star_rescaled'] = col
    s['n_gaia'] = [len(gofs[f]['x']) for f in filters]
    s['gaia_rp_offset'] = [gofs[f]['ref'] for f in filters]
    s['gaia_rp_sigma'] = [gofs[f]['sigma'] for f in filters]
    for c in s.colnames[4:]:
        if s[c].dtype.kind == 'f':
            s[c].info.format = '.3f'
    s.write(out('summary.csv'), format='ascii.csv', overwrite=True)
    s.pprint(max_lines=-1, max_width=-1)
    _log(f'wrote {out("summary.csv")}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
