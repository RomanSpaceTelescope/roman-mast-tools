"""Compare ePSF models on held-out stars, and inspect the stars of a library
build (`roman-epsf-lib compare` / `roman-epsf-lib inspect`, issue #182).

compare: every model is fitted to the same star stamps (an ePSF library's
saved stars, usually from exposures left out of the builds with
`build --exclude`), the way roman-phot fits them (7x7 box, free position and
flux, roman_epsf._fit_box). A model is

  NAME=LIB        an ePSF library (LIB/epsf/FILTER/scaNN.fits; or a build --out DIR)
  NAME=FILE.fits  one ePSF for the whole SCA: a roman-phot {exp}_scaNN_epsf.fits,
                  or one library cube file
  NAME=own:ROOT   each star's own exposure's roman-phot ePSF, found under ROOT
                  ({exp}_scaNN_epsf.fits): what roman-phot does by default

Per model and zone (and the whole SCA): chi2r, resid_frac (summed |median
normalised residual| in the 7x7 box), core_resid, wing_resid (the same over
the rest of the 25x25 stamp, with the flux from the 7x7 fit: wings and
halo), and the photometric check: ePSF flux / 4 px aperture flux, whose
robust scatter over bright stars (flux_rstd_pct) is what a wrong model costs
star by star, and whose zone-to-zone spread (zone_offset_pct) is what a
model without position dependence costs. Shape per zone: EE50/EE80/FWHM of
the model at the zone centre, and its rms difference from the --ref model on
the native pixel grid (diff_rms_pct of the peak).

inspect: every star of one (filter, SCA) build, fitted with the built
library, on contact-sheet pages (data | residual), worst fit first, with
automatic flags for what would bias an ePSF: a neighbour or cosmic ray in
the stamp, masked pixels near the core, a poor fit. The flags and per-star
numbers go to a CSV, so the pages only need a look at the flagged stars.
"""
import glob
import os
import re
import sys
import warnings

import numpy as np

import roman_epsf
import roman_epsf_lib as L

APER_R = 4.0            # px: model-free flux for the photometric check
BRIGHT_SNR = 200.0      # stars that enter flux_rstd_pct / zone_offset_pct
WING_HALF = 11          # 23x23 residual box (stays inside the 25x25 stamp)
# inspect flags
NEIGHBOUR_SIG = 6.0     # residual peak outside r = 3 px above this many sigma ...
NEIGHBOUR_FRAC = 0.01   # ... and above this fraction of the star's peak pixel
CR_SIG = 10.0           # single-pixel residual inside r = 3 px above this many sigma
MASKED_CORE_FRAC = 0.0  # any masked pixel within r = 3 px (stamps are clean there by selection)


# ---------------------------------------------------------------------------
# Models
# ---------------------------------------------------------------------------

class _Fixed:
    """One ePSF for every star (a roman-phot per-exposure ePSF file)."""

    def __init__(self, arr, os_, path):
        self.arr, self.os_, self.path = np.asarray(arr, float), int(os_), path
        self._f = roman_epsf.epsf_sampler(self.arr, self.os_)

    def at(self, x, y, exposures=None):
        return self._f

    def native(self, x, y):
        return _native(self._f)


class _Grid:
    """An ePSF library's 9 zone ePSFs (bilinear between zone centres)."""

    def __init__(self, grid):
        self.grid, self.path = grid, grid.path

    def at(self, x, y, exposures=None):
        return self.grid.at(x, y)

    def native(self, x, y):
        f = self.grid.at(np.atleast_1d(x), np.atleast_1d(y))
        return _native(lambda dx, dy: f(dx[None], dy[None])[0])



class _Own:
    """Each star's own exposure's roman-phot ePSF (found under root)."""

    def __init__(self, root, sca):
        self.root, self.sca, self.path = root, int(sca), f'own:{root}'
        self._cache = {}

    def _get(self, exp):
        if exp not in self._cache:
            hits = glob.glob(os.path.join(self.root, '**', f'{exp}_sca{self.sca:02d}_epsf.fits'),
                             recursive=True)
            self._cache[exp] = _Fixed(*_read_fixed(hits[0]), hits[0]) if hits else None
        return self._cache[exp]

    def at(self, x, y, exposures=None):
        exposures = np.asarray(exposures)
        groups = {e: np.flatnonzero(exposures == e) for e in np.unique(exposures)}
        models = {e: self._get(e) for e in groups}

        def f(dx, dy):
            dx = np.asarray(dx, float)
            dy = np.broadcast_to(np.asarray(dy, float), dx.shape)
            out = np.full(dx.shape, np.nan)
            for e, rows in groups.items():
                if models[e] is not None:
                    out[rows] = models[e]._f(dx[rows], dy[rows])
            return out
        return f

    def native(self, x, y):
        ims = [m.native(x, y) for m in self._cache.values() if m is not None]
        return np.median(ims, axis=0) if ims else None


def _native(f, half=12):
    """The model at native-pixel offsets, star on a pixel centre, unit sum."""
    k = np.arange(-half, half + 1, dtype=float)
    dx, dy = np.meshgrid(k, k)
    im = f(dx.ravel(), dy.ravel()).reshape(dx.shape)
    return im / np.nansum(im)


def _read_fixed(path):
    from astropy.io import fits
    with fits.open(path) as h:
        a = np.asarray(h[0].data, float)
        os_ = h[0].header['OVERSAMP']
    if a.ndim == 3:                     # a library cube file: its middle zone
        a = a[a.shape[0] // 2]
    return a, os_


def load_model(spec, filter_name, sca):
    """(name, model) from NAME=SPEC (see the module docstring)."""
    name, _, path = spec.partition('=')
    if not path:
        name, path = os.path.basename(os.path.normpath(spec)), spec
    if path.startswith('own:'):
        return name, _Own(path[4:], sca)
    if os.path.isdir(path):
        g = L.load_grid(path, filter_name, sca)
        if g is None:
            raise FileNotFoundError(f'{path}: no ePSF for {filter_name} SCA {sca:02d} '
                                    f'({L.epsf_path(path, filter_name, sca)})')
        return name, _Grid(g)
    if os.path.isfile(path):
        from astropy.io import fits
        with fits.open(path) as h:
            if 'ZONES' in h:
                g = L.load_grid(os.path.dirname(os.path.dirname(os.path.dirname(path))),
                                filter_name, sca)
                if g is not None and os.path.samefile(g.path, path):
                    return name, _Grid(g)
        return name, _Fixed(*_read_fixed(path), path)
    raise FileNotFoundError(f'model {spec!r}: no such library, file or own:ROOT')


# ---------------------------------------------------------------------------
# Fitting the star stamps
# ---------------------------------------------------------------------------

def fit_model(model, stamps, weights, t, chunk=L.FIT_CHUNK):
    """roman-phot's 7x7 fit of `model` to every stamp, plus the 23x23
    residual with that flux and position. Returns per-star arrays."""
    parts = [_fit_chunk(model, stamps[i:i + chunk], weights[i:i + chunk], t[i:i + chunk])
             for i in range(0, len(stamps), chunk)]
    return {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}


def _fit_chunk(model, stamps, weights, t):
    n, s, _ = stamps.shape
    img = np.transpose(stamps, (1, 0, 2)).reshape(s, n * s).astype(float)
    w = np.transpose(weights, (1, 0, 2)).reshape(s, n * s).astype(float)
    mask = ~(w > 0)
    err = np.where(mask, np.inf, 1.0 / np.where(mask, 1.0, w))
    xd, yd = np.asarray(t['x'], float), np.asarray(t['y'], float)
    xl, yl = xd - np.asarray(t['x0']), yd - np.asarray(t['y0'])
    xs = np.arange(n) * s + xl
    psf = model.at(xd, yd, np.asarray(t['exposure']))
    r = roman_epsf._fit_box(img, err, mask, xs, yl, None, None, psf,
                            roman_epsf.PSF_FIT_HALF, False)
    ok = r['ok'] & (r['flux'] > 0) & np.isfinite(r['chi2r'])
    flux = np.where(ok, r['flux'], np.nan)
    resid7 = L.residual_stamps(img, None, mask, r['x'], r['y'], flux, psf)
    # The whole stamp, centred on the stamp (the fitted position moves < 1.5 px).
    xf, yf = r['x'] - np.arange(n) * s, r['y']
    c = s // 2
    k = np.arange(c - WING_HALF, c + WING_HALF + 1)
    gy, gx = np.meshgrid(k, k, indexing='ij')
    gx, gy = gx.ravel(), gy.ravel()
    mod = flux[:, None] * psf(gx[None, :] - xf[:, None], gy[None, :] - yf[:, None])
    d = stamps[:, gy, gx].astype(float)
    good = weights[:, gy, gx] > 0
    with np.errstate(invalid='ignore', divide='ignore'):
        rw = np.where(good, (d - mod) / flux[:, None], np.nan)
        sig = np.where(good, (d - mod) * weights[:, gy, gx], np.nan)
    m = 2 * WING_HALF + 1
    aper = _aperture(stamps, weights, xl, yl)
    return dict(ok=ok, flux=flux, chi2r=np.where(ok, r['chi2r'], np.nan),
                dx=r['x'] - xs, dy=r['y'] - yl, resid7=resid7,
                resid=rw.reshape(n, m, m), sig=sig.reshape(n, m, m), aper=aper,
                x_fit=xf, y_fit=yf)


def _aperture(stamps, weights, xl, yl, r=APER_R):
    """Exact-overlap circular aperture sum per stamp; NaN if a pixel inside
    is masked (no background: the stamps are background-subtracted)."""
    from photutils.aperture import CircularAperture
    out = np.full(len(stamps), np.nan)
    for i in range(len(stamps)):
        ap = CircularAperture((xl[i], yl[i]), r)
        mk = ap.to_mask(method='exact')
        wt = mk.multiply(weights[i])
        cover = mk.data > 0
        if wt is None or (wt[cover] <= 0).any():
            continue
        out[i] = float(np.sum(mk.multiply(stamps[i])))
    return out


def _rstd(v):
    v = v[np.isfinite(v)]
    return 1.4826 * np.median(np.abs(v - np.median(v))) if len(v) >= 5 else np.nan


def metrics(fit, use, zone):
    """Metric dict for the stars `use` (bool) of one model."""
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        n = int(use.sum())
        if n == 0:
            return dict(n_fit=0)
        R7 = np.nanmedian(fit['resid7'][use], axis=0)
        RW = np.nanmedian(fit['resid'][use], axis=0)
        h7 = R7.shape[0] // 2
        hw = RW.shape[0] // 2
        inner = np.zeros(RW.shape, bool)
        inner[hw - h7:hw + h7 + 1, hw - h7:hw + h7 + 1] = True
        ratio = fit['flux'] / fit['aper']
        br = use & (fit['snr'] >= BRIGHT_SNR) & np.isfinite(ratio)
        med = np.nanmedian(ratio[br]) if br.any() else np.nan
        zmed = [np.nanmedian(ratio[br & (zone == z)]) for z in range(L.GRID_N ** 2)
                if (br & (zone == z)).sum() >= 5]
        return dict(
            n_fit=n,
            chi2r_med=float(np.nanmedian(fit['chi2r'][use])),
            resid_frac=float(np.nansum(np.abs(R7))),
            core_resid=float(R7[h7, h7]),
            wing_resid=float(np.nansum(np.abs(RW[~inner]))),
            n_bright=int(br.sum()),
            flux_ratio=float(med),
            flux_rstd_pct=float(100 * _rstd(ratio[br]) / med) if br.any() else np.nan,
            zone_offset_pct=float(100 * np.std(np.asarray(zmed) / med)) if len(zmed) >= 3 else np.nan,
            dx_med=float(np.nanmedian(fit['dx'][use])),
            dy_med=float(np.nanmedian(fit['dy'][use])))


def shape_rows(model, ref, nx, ny):
    """EE50/EE80/FWHM per zone centre, and the rms difference from `ref`
    (native grid, % of the peak)."""
    rows = []
    for z in range(L.GRID_N ** 2):
        xn = float(L.zone_nodes(nx)[z % L.GRID_N])
        yn = float(L.zone_nodes(ny)[z // L.GRID_N])
        im = model.native(xn, yn)
        r = dict(zone=z, x_node=xn, y_node=yn)
        if im is None:
            rows.append(r)
            continue
        r.update({f'{k}': v for k, v in roman_epsf.epsf_metrics(im, 1).items()
                  if k in ('ee50_pix', 'ee80_pix', 'ellipticity')})
        r['peak_frac'] = float(np.nanmax(im))
        r['neg_frac'] = float(-np.nansum(np.clip(im, None, 0)))
        if ref is not None:
            ri = ref.native(xn, yn)
            if ri is not None:
                r['diff_rms_pct'] = float(100 * np.sqrt(np.nanmean((im - ri) ** 2)) / np.nanmax(ri))
                r['diff_max_pct'] = float(100 * np.nanmax(np.abs(im - ri)) / np.nanmax(ri))
        rows.append(r)
    return rows


def compare(stars_lib, specs, *, filter_name, scas, exposures=None, out, ref=None,
            snr_min=L.FIT_SNR_MIN, programs=None, quiet=False):
    """Fit every model to the held-out stars of each SCA; write
    compare_{F}_{zones,shape}.csv, compare_{F}_summary.png and per SCA
    compare_{F}_scaNN_resid.png. Returns the zone rows."""
    os.makedirs(out, exist_ok=True)
    F = filter_name.upper()
    zone_rows, shape_all, exp_rows, resid_ims = [], [], [], {}
    for sca in scas:
        got = L.read_star_files(stars_lib, F, sca, programs=programs)
        if got is None:
            print(f'[epsf-compare] {F} SCA {sca:02d}: no star files', file=sys.stderr)
            continue
        stamps, weights, t, nx, ny = got
        sel = np.asarray(t['snr'], float) >= snr_min
        if exposures:
            ex = np.asarray(t['exposure']).astype(str)
            sel &= np.array([any(e.startswith(p) for p in exposures) for e in ex])
        k = np.flatnonzero(sel)
        if len(k) == 0:
            print(f'[epsf-compare] {F} SCA {sca:02d}: no held-out stars', file=sys.stderr)
            continue
        stamps, weights, t = stamps[k], weights[k], t[k]
        zone = L.zone_of(t['x'], t['y'], nx, ny)
        models = [load_model(s, F, sca) for s in specs]
        names = [m[0] for m in models]
        refm = dict(models).get(ref) if ref else None
        fits_ = {}
        for name, model in models:
            fit = fit_model(model, stamps, weights, t)
            fit['snr'] = np.asarray(t['snr'], float)
            fits_[name] = fit
        # The same stars for every model: fitted by all of them.
        common = np.logical_and.reduce([f['ok'] for f in fits_.values()])
        exps = np.asarray(t['exposure']).astype(str)
        for name, model in models:
            fit = fits_[name]
            for z in list(range(L.GRID_N ** 2)) + [-1]:
                use = common & ((zone == z) if z >= 0 else True)
                zone_rows.append(dict(filter=F, sca=sca, model=name, zone=z,
                                      **metrics(fit, use, zone)))
            for e in np.unique(exps):
                exp_rows.append(dict(filter=F, sca=sca, model=name, exposure=e,
                                     **metrics(fit, common & (exps == e), zone)))
            for r in shape_rows(model, refm if model is not refm else None, nx, ny):
                shape_all.append(dict(filter=F, sca=sca, model=name, **r))
            with warnings.catch_warnings():
                warnings.simplefilter('ignore', RuntimeWarning)
                resid_ims[(sca, name)] = (np.nanmedian(fit['resid'][common], axis=0),
                                          model.native(nx / 2, ny / 2))
        if not quiet:
            print(f'[epsf-compare] {F} SCA {sca:02d}: {int(common.sum())} stars from '
                  f'{len(np.unique(exps))} exposure(s)', file=sys.stderr)
            for name in names:
                r = [z for z in zone_rows if z['sca'] == sca and z['model'] == name and z['zone'] == -1][0]
                print(f'  {name:>14s}: chi2r {r["chi2r_med"]:.3f}  resid {r["resid_frac"]:.4f}  '
                      f'core {r["core_resid"]:+.4f}  wing {r["wing_resid"]:.4f}  '
                      f'flux rstd {r["flux_rstd_pct"]:.2f} %  zone spread '
                      f'{r["zone_offset_pct"]:.2f} %', file=sys.stderr)
        if refm is not None and isinstance(refm, _Grid):
            plot_zones(refm.grid, os.path.join(out, f'compare_{F}_sca{sca:02d}_{ref}_zones.png'),
                       title=f'{F} SCA {sca:02d} {ref}')
        plot_resid(resid_ims, sca, names, os.path.join(out, f'compare_{F}_sca{sca:02d}_resid.png'),
                   title=f'{F} SCA {sca:02d}: median normalised residual of {int(common.sum())} '
                         f'held-out stars')
    if not zone_rows:
        return zone_rows
    _write_rows(zone_rows, os.path.join(out, f'compare_{F}_zones.csv'))
    _write_rows(exp_rows, os.path.join(out, f'compare_{F}_exposures.csv'))
    _write_rows(shape_all, os.path.join(out, f'compare_{F}_shape.csv'))
    plot_summary(zone_rows, [s.partition('=')[0] if '=' in s else os.path.basename(os.path.normpath(s))
                             for s in specs],
                 os.path.join(out, f'compare_{F}_summary.png'), title=f'{F}: ePSF models on held-out stars')
    return zone_rows


# ---------------------------------------------------------------------------
# Plots
# ---------------------------------------------------------------------------

def _dark(plt):
    plt.rcParams.update({'figure.facecolor': '#1a1a1a', 'axes.facecolor': '#1a1a1a',
                         'axes.edgecolor': '#888888', 'axes.labelcolor': '#dddddd',
                         'xtick.color': '#bbbbbb', 'ytick.color': '#bbbbbb',
                         'text.color': '#dddddd', 'legend.facecolor': '#262626',
                         'legend.edgecolor': '#555555'})


def plot_resid(ims, sca, names, path, *, title):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    _dark(plt)
    n = len(names)
    fig, axs = plt.subplots(2, n, figsize=(2.3 * n + 0.6, 5.0), squeeze=False)
    lim = 0.004
    for j, name in enumerate(names):
        R, im = ims[(sca, name)]
        a = axs[0, j]
        if im is not None:
            a.imshow(np.clip(im, 1e-5, None), origin='lower', cmap='inferno',
                     norm=LogNorm(1e-5, 0.3), interpolation='nearest')
        a.set_title(name, fontsize=8)
        b = axs[1, j]
        h = b.imshow(R, origin='lower', cmap='RdBu_r', vmin=-lim, vmax=lim, interpolation='nearest')
        c = R.shape[0] // 2
        b.add_patch(matplotlib.patches.Rectangle((c - 3.5, c - 3.5), 7, 7, fill=False,
                                                 ec='#cccccc', lw=0.6, ls=':'))
        b.set_xlabel(f'sum|R| {np.nansum(np.abs(R)):.3f}', fontsize=7)
        for x in (a, b):
            x.set_xticks([]); x.set_yticks([])
    axs[0, 0].set_ylabel('model (SCA centre, log)', fontsize=7)
    axs[1, 0].set_ylabel('(data - model) / flux', fontsize=7)
    fig.colorbar(h, ax=axs[1, :].tolist(), fraction=0.02, pad=0.01)
    fig.suptitle(title + '; dotted = 7x7 fit box', fontsize=8.5)
    fig.savefig(path, dpi=130)
    plt.close(fig)


def plot_zones(grid, path, *, title, half=6):
    """A library's 9 zone ePSFs at full oversampling (zone 0 bottom-left):
    log stretch; each zone minus the median of the 9 (how the PSF changes
    over the SCA); and each zone minus itself smoothed by one oversampled
    cell (cell-to-cell noise / checkerboard from too few stars per phase).
    Linear rows in % of the zone's peak."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    from scipy.ndimage import gaussian_filter
    _dark(plt)
    cube, os_ = grid.cube, grid.oversampling
    c, r = cube.shape[1] // 2, half * os_
    cut = cube[:, c - r:c + r + 1, c - r:c + r + 1]
    med = np.median(cut, axis=0)
    fig = plt.figure(figsize=(11, 4.2))
    rows = [('log', None), ('zone - median of zones', 3.0), ('high-pass (1 cell)', 1.0)]
    for k, (lab, lim) in enumerate(rows):
        for z in range(L.GRID_N ** 2):
            iz, jz = z % L.GRID_N, z // L.GRID_N
            ax = fig.add_axes([0.02 + k * 0.33 + iz * 0.098, 0.06 + jz * 0.28, 0.095, 0.27])
            a = cut[z]
            pk = a.max()
            if lim is None:
                ax.imshow(np.clip(a / pk, 1e-4, None), origin='lower', cmap='inferno',
                              norm=LogNorm(1e-4, 1), interpolation='nearest')
            else:
                d = a - med if k == 1 else a - gaussian_filter(a, 1.0)
                ax.imshow(100 * d / pk, origin='lower', cmap='RdBu_r', vmin=-lim, vmax=lim,
                              interpolation='nearest')
            ax.set_xticks([]); ax.set_yticks([])
            if jz == L.GRID_N - 1 and iz == 1:
                ax.set_title(lab + ('' if lim is None else f' (+-{lim:g} % of peak)'), fontsize=8)
    fig.suptitle(f'{title}: zone ePSFs at x{os_} oversampling, central {2 * half + 1} native px',
                 fontsize=9, y=0.995)
    fig.savefig(path, dpi=130)
    plt.close(fig)


def plot_summary(zone_rows, names, path, *, title):
    """Whole-SCA metrics per model (x = model, in the order given), one line per SCA."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    _dark(plt)
    keys = [('chi2r_med', 'median chi2r (7x7)'), ('resid_frac', 'sum |median resid| 7x7'),
            ('core_resid', 'core residual'), ('wing_resid', 'sum |median resid| wings'),
            ('flux_rstd_pct', 'flux / aperture rstd (%)'),
            ('zone_offset_pct', 'zone-to-zone flux spread (%)')]
    scas = sorted({r['sca'] for r in zone_rows})
    fig, axs = plt.subplots(3, 2, figsize=(max(9, 0.32 * len(names) + 4), 10), squeeze=False)
    x = np.arange(len(names))
    for ax, (k, lab) in zip(axs.ravel(), keys):
        for sca in scas:
            v = [next((r.get(k, np.nan) for r in zone_rows if r['sca'] == sca and
                       r['model'] == m and r['zone'] == -1), np.nan) for m in names]
            ax.plot(x, v, 'o-', ms=4, lw=1, label=f'SCA {sca:02d}')
        ax.set_xticks(x)
        ax.set_xticklabels(names, rotation=45, ha='right', fontsize=7)
        ax.set_title(lab, fontsize=8.5)
        ax.grid(alpha=0.2)
        if k == 'core_resid':
            ax.axhline(0, color='#888888', lw=0.6)
        else:
            ax.set_yscale('log')     # a few bad models would flatten the rest
    axs[0, 0].legend(fontsize=7)
    fig.suptitle(title, fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


# ---------------------------------------------------------------------------
# The CRDS (STPSF) ePSF as a library
# ---------------------------------------------------------------------------

CRDS_SPECTRAL = {'A0V': 0, 'G2V': 1, 'M5V': 2}


ORIENT = {'none': lambda a: a, 'rot180': lambda a: a[..., ::-1, ::-1],
          'flipx': lambda a: a[..., :, ::-1], 'flipy': lambda a: a[..., ::-1, :]}


def crds_library(out, *, filter_name, scas, start_time, spectral='G2V', defocus=0,
                 pixel_integrate=True, orient='none', blur=0.0, context=None,
                 size=roman_epsf.EPSF_SIZE, quiet=False):
    """Write the CRDS EPSF reference of each SCA as a library file
    (out/epsf/FILTER/scaNN.fits), so compare/roman-phot --epsf-lib can use it.
    The reference holds STPSF PSFs (x4 oversampled, IPC applied) at 9 detector
    positions (corners, edge centres, centre), per defocus and spectral type.
    Each library zone gets the bilinear interpolation of the 4 surrounding
    positions at its centre. The CRDS arrays are not pixel-integrated (they
    sum to ~1 at x4): `pixel_integrate` convolves them with the native pixel
    (a 4x4 box, trapezoid-weighted to stay centred), which an ePSF is.
    `orient` flips the stamps (which frame the reference is in was not
    checked: on 1059 F158 SCA 10, 'rot180' fits the stars' asymmetry better);
    `blur` convolves with a Gaussian of that sigma in native px (jitter /
    charge diffusion missing from the model)."""
    import asdf
    from astropy.io import fits
    from astropy.table import Table
    from scipy.ndimage import convolve1d
    import roman_crowdphot
    F = filter_name.upper()
    paths = []
    for sca in scas:
        ref = roman_crowdphot.crds_references(f'WFI{int(sca):02d}', F, start_time,
                                              reftypes=('epsf',), context=context)['epsf']
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            with asdf.open(ref, memmap=False) as af:
                r = af['roman']
                os_ = int(r['meta']['oversample'])
                px = np.asarray(r['meta']['pixel_x'], float)
                py = np.asarray(r['meta']['pixel_y'], float)
                spec = list(r['meta']['spectral_type'])
                k = spec.index(spectral) if spectral in spec else CRDS_SPECTRAL[spectral]
                psf = np.asarray(r['psf'][defocus, k], float)       # (9, 361, 361)
        h = size * os_ // 2
        c = psf.shape[1] // 2
        psf = psf[:, c - h:c + h + 1, c - h:c + h + 1]
        if pixel_integrate:
            ker = np.r_[0.5, np.ones(os_ - 1), 0.5] / os_
            psf = convolve1d(convolve1d(psf, ker, axis=1), ker, axis=2)
        if blur > 0:
            from scipy.ndimage import gaussian_filter
            psf = gaussian_filter(psf, (0, blur * os_, blur * os_))
        psf = np.ascontiguousarray(ORIENT[orient](psf))
        xs, ys = np.unique(px), np.unique(py)
        grid = np.zeros((len(ys), len(xs)) + psf.shape[1:])
        for i in range(len(px)):
            grid[np.searchsorted(ys, py[i]), np.searchsorted(xs, px[i])] = psf[i]
        nx = ny = 4088
        cube = []
        for z in range(L.GRID_N ** 2):
            x = L.zone_nodes(nx)[z % L.GRID_N]
            y = L.zone_nodes(ny)[z // L.GRID_N]
            fx = np.interp(x, xs, np.arange(len(xs)))
            fy = np.interp(y, ys, np.arange(len(ys)))
            i0, j0 = min(int(fx), len(xs) - 2), min(int(fy), len(ys) - 2)
            tx, ty = fx - i0, fy - j0
            a = ((1 - tx) * (1 - ty) * grid[j0, i0] + tx * (1 - ty) * grid[j0, i0 + 1]
                 + (1 - tx) * ty * grid[j0 + 1, i0] + tx * ty * grid[j0 + 1, i0 + 1])
            cube.append(a / a.sum() * os_ ** 2)
        cube = np.array(cube)
        zones = Table()
        zones['zone'] = np.arange(L.GRID_N ** 2)
        zones['x_node'] = np.tile(L.zone_nodes(nx), L.GRID_N)
        zones['y_node'] = np.repeat(L.zone_nodes(ny), L.GRID_N)
        zones['source'] = ['crds'] * L.GRID_N ** 2
        for key in ('ee50_pix', 'ee80_pix', 'fwhm_pix', 'ellipticity'):
            zones[key] = [roman_epsf.epsf_metrics(a, os_)[key] for a in cube]
        for key in ('n_stars', 'chi2r_med', 'resid_frac'):
            zones[key] = [0 if key == 'n_stars' else np.nan] * L.GRID_N ** 2
        hd = fits.Header()
        for kk, v in (('FILTER', F), ('SCA', int(sca)), ('OVERSAMP', os_), ('NX', nx), ('NY', ny),
                      ('GRIDN', L.GRID_N), ('CRDSREF', os.path.basename(ref)),
                      ('SPECTYPE', spectral), ('DEFOCUS', int(defocus)),
                      ('PIXINT', bool(pixel_integrate)), ('ORIENT', orient),
                      ('BLUR', float(blur))):
            hd[kk] = v
        hd['COMMENT'] = 'CRDS EPSF reference (STPSF) interpolated to the library zone centres.'
        path = L.epsf_path(out, F, sca)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        fits.HDUList([fits.PrimaryHDU(cube.astype(np.float32), header=hd),
                      fits.BinTableHDU(zones, name='ZONES')]).writeto(path, overwrite=True)
        paths.append(path)
        if not quiet:
            print(f'[epsf-crds] {F} SCA {sca:02d}: {os.path.basename(ref)} {spectral} defocus '
                  f'{defocus}{" pixel-integrated" if pixel_integrate else ""} orient {orient} '
                  f'blur {blur}, EE50 '
                  f'{np.median(zones["ee50_pix"]):.2f} px -> {path}', file=sys.stderr)
    return paths


# ---------------------------------------------------------------------------
# inspect
# ---------------------------------------------------------------------------

FLAGS = ('outlier', 'neighbour', 'core_hit', 'masked_core', 'fit_failed')


def star_flags(fit, stamps, weights, t, nx, ny):
    """Per-star flags from a fit_model result: 'outlier' (summed |residual|
    in the 7x7 box above the build's own rejection limit), 'neighbour' (a
    residual peak beyond 3 px from the star above NEIGHBOUR_SIG sigma and
    NEIGHBOUR_FRAC of the star's peak: a companion, a spike or a cosmic ray
    in the stamp), 'core_hit' (a pixel within 3 px above CR_SIG sigma on a
    star fitted 2x worse than its zone's median: a close double, a cosmic
    ray on the core), 'masked_core' (a masked pixel in the central 7x7),
    'fit_failed'. Returns (flags array of comma-joined strings, dict of the
    per-star numbers behind them)."""
    n, m = len(stamps), 2 * WING_HALF + 1
    c = stamps.shape[1] // 2
    yy, xx = np.mgrid[:m, :m] - WING_HALF
    r_pix = np.hypot(xx[None] - (fit['x_fit'][:, None, None] - c),
                     yy[None] - (fit['y_fit'][:, None, None] - c))
    sig = fit['sig']
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        peak = np.nanmax(stamps, axis=(1, 2))
        res_abs = fit['resid'] * fit['flux'][:, None, None]
        outer = r_pix > 3
        nb_sig = np.nanmax(np.where(outer, sig, np.nan), axis=(1, 2))
        nb_amp = np.nanmax(np.where(outer, res_abs, np.nan), axis=(1, 2)) / peak
        core_sig = np.nanmax(np.where(~outer, np.abs(sig), np.nan), axis=(1, 2))
        core_masked = (weights[:, c - 3:c + 4, c - 3:c + 4] <= 0).mean(axis=(1, 2))
        star_resid = np.nansum(np.abs(fit['resid7']), axis=(1, 2))
        star_resid = np.where(fit['ok'], star_resid, np.nan)
        zone = L.zone_of(t['x'], t['y'], nx, ny)
        zmed = np.array([np.nanmedian(star_resid[zone == z]) if (zone == z).any() else np.nan
                         for z in range(L.GRID_N ** 2)])
        lim = np.maximum(L.STAR_RESID_OUTLIER, L.OUTLIER_VS_MEDIAN * zmed[zone])
        hit = {'fit_failed': ~fit['ok'],
               'outlier': star_resid > lim,
               'neighbour': (nb_sig > NEIGHBOUR_SIG) & (nb_amp > NEIGHBOUR_FRAC),
               'core_hit': (core_sig > CR_SIG) & (star_resid > 2 * zmed[zone]),
               'masked_core': core_masked > MASKED_CORE_FRAC}
    flags = np.array([','.join(k for k in FLAGS if hit[k][i]) for i in range(n)])
    return flags, dict(zone=zone, star_resid=star_resid, neighbour_sig=nb_sig,
                       neighbour_frac=nb_amp, core_sig=core_sig, core_masked=core_masked)


def inspect(lib, *, filter_name, sca, model_lib=None, out=None, per_page=100,
            max_pages=None, quiet=False, **select):
    """Contact sheets + per-star flags for every star of one (filter, SCA).
    `model_lib`: library (or build --out DIR) whose ePSFs fit the stars
    (default: lib). Writes inspect_{F}_scaNN_stars.csv and
    inspect_{F}_scaNN_pNN.png (worst first) to out (default LIB/report/inspect)."""
    F = filter_name.upper()
    got = L.read_star_files(lib, F, sca, **select)
    if got is None:
        print(f'[epsf-inspect] {F} SCA {sca:02d}: no star files', file=sys.stderr)
        return None
    stamps, weights, t, nx, ny = got
    g = L.load_grid(model_lib or lib, F, sca)
    if g is None:
        print(f'[epsf-inspect] {F} SCA {sca:02d}: not built in {model_lib or lib}', file=sys.stderr)
        return None
    out = out or os.path.join(model_lib or lib, 'report', 'inspect')
    os.makedirs(out, exist_ok=True)
    fit = fit_model(_Grid(g), stamps, weights, t)
    n = len(stamps)
    flags, q = star_flags(fit, stamps, weights, t, nx, ny)
    zone, star_resid = q['zone'], q['star_resid']
    nb_sig, nb_amp, core_sig, core_masked = (q['neighbour_sig'], q['neighbour_frac'],
                                              q['core_sig'], q['core_masked'])
    rows = [dict(exposure=str(t['exposure'][i]), x=float(t['x'][i]), y=float(t['y'][i]),
                 zone=int(zone[i]), snr=float(t['snr'][i]), chi2r=float(fit['chi2r'][i]),
                 star_resid=float(star_resid[i]), neighbour_sig=float(nb_sig[i]),
                 neighbour_frac=float(nb_amp[i]), core_sig=float(core_sig[i]),
                 core_masked=float(core_masked[i]), flag=flags[i]) for i in range(n)]
    _write_rows(rows, os.path.join(out, f'inspect_{F}_sca{sca:02d}_stars.csv'))
    # Worst first: flagged stars, then by summed |residual|.
    order = np.lexsort((-np.nan_to_num(star_resid, nan=9), flags == ''))
    pages = int(np.ceil(n / per_page))
    if max_pages:
        pages = min(pages, max_pages)
    paths = []
    for p in range(pages):
        idx = order[p * per_page:(p + 1) * per_page]
        path = os.path.join(out, f'inspect_{F}_sca{sca:02d}_p{p + 1:02d}.png')
        _contact_sheet(stamps, fit, idx, flags, star_resid, t, path,
                       title=f'{F} SCA {sca:02d} ePSF stars, page {p + 1}/{int(np.ceil(n / per_page))} '
                             f'(worst first; flagged: {int((flags != "").sum())} of {n})')
        paths.append(path)
    if not quiet:
        u, c = np.unique([x for f in flags for x in f.split(',') if x], return_counts=True)
        print(f'[epsf-inspect] {F} SCA {sca:02d}: {n} stars, flags '
              f'{dict(zip(u.tolist(), c.tolist()))}; {len(paths)} page(s) -> {out}', file=sys.stderr)
    return rows, paths


def _contact_sheet(stamps, fit, idx, flags, star_resid, t, path, *, title):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    _dark(plt)
    ncol = 10
    nrow = int(np.ceil(len(idx) / ncol))
    fig = plt.figure(figsize=(ncol * 1.6, nrow * 0.95 + 0.5))
    W, H = ncol * 1.6, nrow * 0.95 + 0.5
    for j, i in enumerate(idx):
        col, row = j % ncol, j // ncol
        x0 = col * 1.6 / W
        y0 = (H - 0.4 - (row + 1) * 0.95) / H
        s = stamps[i].astype(float)
        pk = np.nanmax(s)
        a = fig.add_axes([x0 + 0.02 / W, y0, 0.76 / W, 0.76 / H])
        a.imshow(np.arcsinh(np.clip(s, -pk, None) / (0.002 * pk)), origin='lower', cmap='gray',
                 vmin=-2, vmax=np.arcsinh(500), interpolation='nearest')
        b = fig.add_axes([x0 + 0.80 / W, y0, 0.76 / W, 0.76 / H])
        R = fit['resid'][i]
        b.imshow(R, origin='lower', cmap='RdBu_r', vmin=-0.01, vmax=0.01, interpolation='nearest')
        for ax in (a, b):
            ax.set_xticks([]); ax.set_yticks([])
            for sp in ax.spines.values():
                sp.set_color('#ff6060' if flags[i] else '#555555')
        lab = f"{_exp_short(t['exposure'][i])} S/N {t['snr'][i]:.0f} r{star_resid[i]:.3f}"
        fig.text(x0 + 0.02 / W, y0 + 0.78 / H, lab, fontsize=4.5, color='#cccccc')
        if flags[i]:
            fig.text(x0 + 0.80 / W, y0 - 0.10 / H, flags[i], fontsize=4.5, color='#ff8080')
    fig.text(0.5, 1 - 0.12 / H, title + '; left: data (asinh), right: (data - library) / flux, '
             '+-1 %', ha='center', va='top', fontsize=8)
    fig.savefig(path, dpi=110)
    plt.close(fig)


def _write_rows(rows, path):
    """CSV of dict rows whose keys differ (the union, in first-seen order)."""
    import csv
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=keys, restval='')
        w.writeheader()
        for r in rows:
            w.writerow({k: (f'{v:.6g}' if isinstance(v, float) else v) for k, v in r.items()})


def _exp_short(e):
    m = re.match(r'(\d{19})_(\d{4})', str(e))
    return f'{m.group(1)[-6:]}_{m.group(2)}' if m else str(e)
