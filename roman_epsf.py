"""Effective PSF (ePSF) reconstruction from the stars roman-phot finds.

The stars come from the Fix-E stellar locus in roman_pointext_demo (the most
concentrated population, bright-star rows included), so the sample does not
depend on Gaia or on a PSF model. photutils' EPSFBuilder (Anderson & King
2000) then stacks them on an oversampled grid, iterating centroids and the
ePSF. Walkthrough: notebooks/epsf_reconstruction.ipynb.

Used by roman_phot (on by default, `--no-epsf` skips it): one ePSF per SCA,
written as `{exp}_sca{NN}_epsf.fits`, plus `{exp}_epsf_mosaic.png` and
epsf_* columns in the summary CSV.
"""
import warnings

import numpy as np

EPSF_SIZE = 25          # native px; odd so the star sits on the centre pixel
EPSF_OVERSAMPLING = None  # None: auto, ~7 stars per sub-pixel phase, 2..4
EPSF_MAXITERS = 5       # held-out residuals: no gain from 10 (epsf_reconstruction.ipynb §5)
EPSF_MAX_STARS = 100    # brightest usable stars; 200 took 2-3x longer for the same held-out residual
EPSF_MIN_STARS = 10
EPSF_SNR_MIN = 50.0
EPSF_CORE_CLEAN_PIX = 3  # no masked pixel within this radius of the star
EPSF_LOCUS_NSIG = 2.0    # |concentration - locus| <= this x locus sigma


def select_epsf_stars(merged, bad, *, size=EPSF_SIZE, snr_min=EPSF_SNR_MIN,
                      max_stars=EPSF_MAX_STARS, locus_nsig=EPSF_LOCUS_NSIG,
                      return_stats=False):
    """Rows of the classified `merged` table usable as ePSF stars.

    Point sources (and unsaturated bright-star rows) on the stellar
    concentration locus stored in merged.meta by Fix E, SNR >= snr_min, a
    clean core, the whole stamp on the detector, and no other real
    detection inside the stamp. Returns row indices, brightest first.
    """
    from scipy.spatial import cKDTree
    n = len(merged)
    if n == 0:
        empty = np.array([], dtype=int)
        return (empty, dict(n_input=0)) if return_stats else empty
    x = np.asarray(merged['x_centroid'], float)
    y = np.asarray(merged['y_centroid'], float)
    cls = np.asarray(merged['class']).astype(str)
    bs = (np.asarray(merged['bs_flag']).astype(str) if 'bs_flag' in merged.colnames
          else np.full(n, ''))
    snr = np.asarray(merged['snr_est'], float)
    conc = np.asarray(merged['concentration'], float)
    stats = dict(n_input=int(n))
    ok = (cls == 'point') & np.isin(bs, ('', 'bright_star', 'bs_neighbour'))
    ok &= np.isfinite(x) & np.isfinite(y)
    stats['n_point'] = int(ok.sum())
    ok &= (snr >= snr_min)
    stats['n_after_snr'] = int(ok.sum())
    c0, sig = merged.meta.get('locus_conc'), merged.meta.get('locus_conc_sigma')
    if c0 is not None and sig is not None and np.isfinite(c0) and np.isfinite(sig):
        ok &= np.abs(conc - c0) <= locus_nsig * sig
    stats['n_after_locus'] = int(ok.sum())
    half = size // 2
    ny, nx = bad.shape
    ok &= (x >= half + 1) & (y >= half + 1) & (x < nx - half - 2) & (y < ny - half - 2)
    stats['n_after_edge'] = int(ok.sum())
    # Isolation from every detection, artifacts included: in crowded fields
    # (LMC) 'artifact' rows are often real neighbours inside a bright star's
    # zone, and a neighbour in the stamp widens the ePSF (EE50 9 px vs 1.7).
    real = np.isfinite(x) & np.isfinite(y)
    k = np.flatnonzero(ok)
    if len(k) and real.sum() >= 2:
        d, _ = cKDTree(np.column_stack([x[real], y[real]])).query(np.column_stack([x[k], y[k]]), k=2)
        dn = np.where(d[:, 0] < 1e-6, d[:, 1], d[:, 0])
        k = k[dn > half * np.sqrt(2)]
    stats['n_after_isolation'] = int(len(k))
    # Clean core: saturated / hot-pixel-masked centres bias the stack.
    r = EPSF_CORE_CLEAN_PIX
    yy, xx = np.mgrid[-r:r + 1, -r:r + 1]
    disk = (xx ** 2 + yy ** 2) <= r * r
    clean = [not bad[int(round(y[i])) - r:int(round(y[i])) + r + 1,
                     int(round(x[i])) - r:int(round(x[i])) + r + 1][disk].any() for i in k]
    k = k[np.asarray(clean, bool)] if len(k) else k
    stats['n_after_clean_core'] = int(len(k))
    k = k[np.argsort(-snr[k])][:max_stars]
    stats['n_selected'] = int(len(k))
    return (k, stats) if return_stats else k


def auto_oversampling(n_stars):
    """Oversampling the star count can support: each of the os^2 sub-pixel
    phases needs a handful of stars. On 1020 WFI04 F062 (66 stars) os=4 left
    negative speckles in the core and os=3 did not."""
    return int(np.clip(np.floor(np.sqrt(n_stars / 7.0)), 2, 4))


def build_epsf(data_sub, x, y, *, err=None, bad=None, size=EPSF_SIZE,
               oversampling=EPSF_OVERSAMPLING, maxiters=EPSF_MAXITERS):
    """Build an ePSF from stars at (x, y) on a background-subtracted image.

    Masked pixels get zero weight. Returns (epsf_array, info); the array is
    the oversampled ePSF normalised so its native-pixel sum is 1, and info
    has n_stars, oversampling, fwhm_pix, ellipticity, ee50_pix, ee80_pix.
    For undersampled filters the half-max FWHM depends on the oversampling
    (F062: 1.6 px at os=2, 1.0 at os=4); EE50 does not, so compare EE50.
    """
    oversampling = oversampling or auto_oversampling(len(np.atleast_1d(x)))
    from astropy.nddata import NDData, StdDevUncertainty
    from astropy.table import Table
    from photutils.psf import EPSFBuilder, extract_stars
    d = np.where(np.isfinite(data_sub), data_sub, 0.0).astype(float)
    mask = ~np.isfinite(data_sub) if bad is None else (bad | ~np.isfinite(data_sub))
    unc = None
    if err is not None:
        e = np.where(np.isfinite(err) & (err > 0), err, np.nanmax(err[np.isfinite(err)]))
        unc = StdDevUncertainty(e)
    nd = NDData(d, mask=mask, uncertainty=unc)
    stars = extract_stars(nd, Table(dict(x=np.asarray(x, float), y=np.asarray(y, float))),
                          size=(size, size))
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        epsf, fitted = EPSFBuilder(oversampling=oversampling, maxiters=maxiters,
                                   progress_bar=False)(stars)
    arr = np.asarray(epsf.data, float)
    arr = arr / arr.sum() * oversampling ** 2
    info = dict(n_stars=int(len(stars)), oversampling=int(oversampling), size=int(size))
    info.update(epsf_metrics(arr, oversampling))
    return arr, info


def epsf_metrics(arr, oversampling):
    """FWHM (from the half-maximum area, native px), moment ellipticity and
    the 50% / 80% encircled-energy radii of an oversampled ePSF."""
    a = np.clip(arr, 0, None)
    ny, nx = a.shape
    yy, xx = np.mgrid[:ny, :nx]
    tot = a.sum()
    cx, cy = (a * xx).sum() / tot, (a * yy).sum() / tot
    # FWHM of the circle with the same area as the >= half-max region:
    # robust for undersampled, non-Gaussian cores where a fit is not.
    fwhm = 2 * np.sqrt((a >= 0.5 * a.max()).sum() / np.pi) / oversampling
    core = (xx - cx) ** 2 + (yy - cy) ** 2 <= (1.5 * fwhm * oversampling) ** 2
    w = a * core
    sw = w.sum()
    qxx = (w * (xx - cx) ** 2).sum() / sw
    qyy = (w * (yy - cy) ** 2).sum() / sw
    qxy = (w * (xx - cx) * (yy - cy)).sum() / sw
    det = np.sqrt(((qxx - qyy) / 2) ** 2 + qxy ** 2)
    lam1, lam2 = (qxx + qyy) / 2 + det, (qxx + qyy) / 2 - det
    ellip = float(1 - np.sqrt(max(lam2, 0) / lam1)) if lam1 > 0 else np.nan
    rr = np.hypot(xx - cx, yy - cy).ravel()
    o = np.argsort(rr)
    cum = np.cumsum(a.ravel()[o]) / tot
    ee = {f'ee{int(f * 100)}_pix': float(rr[o][np.searchsorted(cum, f)] / oversampling)
          for f in (0.5, 0.8)}
    return dict(fwhm_pix=float(fwhm), ellipticity=ellip,
                theta_deg=float(0.5 * np.degrees(np.arctan2(2 * qxy, qxx - qyy))), **ee)


def epsf_for_sca(merged, data_sub, err, bad, **kw):
    """select_epsf_stars + build_epsf; (None, info) when too few stars."""
    idx, stats = select_epsf_stars(merged, bad, return_stats=True,
                                   **{k: v for k, v in kw.items()
                                      if k in ('size', 'snr_min', 'max_stars')})
    if len(idx) < EPSF_MIN_STARS:
        # Which filter cut the sample below EPSF_MIN_STARS? Pick the last
        # stage whose count was >= EPSF_MIN_STARS: that stage is the culprit.
        stages = ('n_input', 'n_point', 'n_after_snr', 'n_after_locus',
                  'n_after_edge', 'n_after_isolation', 'n_after_clean_core')
        culprit = 'n_input'
        for i, s in enumerate(stages[:-1]):
            if stats.get(s, 0) >= EPSF_MIN_STARS and stats.get(stages[i + 1], 0) < EPSF_MIN_STARS:
                culprit = stages[i + 1]
        reason = (f'fewer than {EPSF_MIN_STARS} stars ({len(idx)}); '
                  f'cut by {culprit}; ' +
                  ', '.join(f'{k}={v}' for k, v in stats.items()))
        return None, dict(n_stars=int(len(idx)), reason=reason, **stats)
    x = np.asarray(merged['x_centroid'], float)[idx]
    y = np.asarray(merged['y_centroid'], float)[idx]
    arr, info = build_epsf(data_sub, x, y, err=err, bad=bad,
                           **{k: v for k, v in kw.items()
                              if k in ('size', 'oversampling', 'maxiters')})
    info.update(stats)
    return arr, info


def write_epsf_fits(path, arr, info, *, sca=None, detector=None, filter_name=None, exp_label=None):
    from astropy.io import fits
    h = fits.Header()
    for k, v in (('EXPOSURE', exp_label), ('SCA', sca), ('DETECTOR', detector),
                 ('FILTER', filter_name), ('OVERSAMP', info.get('oversampling')),
                 ('NSTARS', info.get('n_stars')), ('FWHM', info.get('fwhm_pix')),
                 ('ELLIP', info.get('ellipticity')), ('EE50', info.get('ee50_pix')),
                 ('EE80', info.get('ee80_pix'))):
        if v is not None and not (isinstance(v, float) and not np.isfinite(v)):
            h[k] = v
    h['COMMENT'] = 'Effective PSF from roman-phot stellar-locus stars (photutils EPSFBuilder).'
    h['COMMENT'] = 'Oversampled grid; sum over the array / OVERSAMP**2 = 1.'
    fits.PrimaryHDU(arr.astype(np.float32), header=h).writeto(path, overwrite=True)


def make_epsf_mosaic_png(epsfs, out_path, *, title=None, quiet=False,
                         fig_w=14.0, dpi=None):
    """Per-SCA ePSFs placed on the WFI focal-plane layout (same geometry as
    the image mosaic), log stretch, with FWHM / ellipticity / N annotated
    on each tile and a radial-profile inset."""
    import sys
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    from matplotlib.patches import Rectangle
    # Import here to avoid a circular import at module load.
    from roman_phot import _WFI_SCA_LAYOUT, _ROMAN_SCA_FULL_SIZE, _ROMAN_PIXEL_SCALE_MM, _add_watermark

    plt.rcParams['font.family'] = 'serif'
    plt.rcParams['font.serif'] = ['Times New Roman', 'Times', 'DejaVu Serif']

    epsfs = {s: v for s, v in sorted(epsfs.items()) if v is not None and v[0] is not None}
    if not epsfs:
        return

    half = _ROMAN_SCA_FULL_SIZE * _ROMAN_PIXEL_SCALE_MM / 2  # 20.48 mm
    all_cx = [cx for cx, _, _ in _WFI_SCA_LAYOUT.values()]
    all_cy = [cy for _, cy, _ in _WFI_SCA_LAYOUT.values()]
    pad = 5.0
    x_lo, x_hi = min(all_cx) - half - pad, max(all_cx) + half + pad
    y_lo, y_hi = min(all_cy) - half - pad, max(all_cy) + half + pad

    aspect = (x_hi - x_lo) / (y_hi - y_lo)
    mosaic_h = fig_w / aspect
    # Reserve ~30% extra width on the right for the radial-profile panel so it
    # sits alongside the focal plane rather than on top of it.
    side_frac = 0.30
    fig_h = mosaic_h
    fig_w_total = fig_w * (1.0 + side_frac)
    fig = plt.figure(figsize=(fig_w_total, fig_h), facecolor='#1a1a1a')
    ax = fig.add_axes([0.0, 0.0, fig_w / fig_w_total, 1.0], facecolor='#1a1a1a')
    ax.set_xlim(x_hi, x_lo)  # East on sky = left
    ax.set_ylim(y_lo, y_hi)
    ax.set_aspect('equal')
    ax.set_xticks([]); ax.set_yticks([])

    peak = max(v[0].max() for v in epsfs.values())
    norm = LogNorm(vmin=peak * 1e-4, vmax=peak)

    for sca_num, (cx_mm, cy_mm, rot) in _WFI_SCA_LAYOUT.items():
        x0, x1 = cx_mm - half, cx_mm + half
        y0, y1 = cy_mm - half, cy_mm + half
        has_data = sca_num in epsfs
        if has_data:
            arr, info = epsfs[sca_num]
            tile = np.clip(arr, peak * 1e-4, None)
            tile = np.fliplr(np.flipud(tile))
            if rot == 180.0:
                tile = np.rot90(tile, 2)
            ax.imshow(tile, extent=[x0, x1, y0, y1], origin='upper',
                      cmap='inferno', norm=norm, interpolation='nearest', aspect='auto')
            ax.text(cx_mm, y0 + 0.6,
                    f"FWHM {info['fwhm_pix']:.2f}  e={info['ellipticity']:.2f}\n"
                    f"EE50 {info['ee50_pix']:.2f}px  N={info['n_stars']}",
                    ha='center', va='bottom', fontsize=6.5,
                    color='white', family='serif')
        ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, linewidth=0.6,
                               edgecolor='#555555' if has_data else '#333333',
                               facecolor='none'))
        ax.text(cx_mm, y1 + 0.5, f'WFI{sca_num:02d}',
                ha='center', va='bottom', fontsize=7,
                color='#888888' if has_data else '#555555',
                fontweight='bold')

    # Radial-profile panel in the reserved right-hand strip (no overlap with SCAs).
    strip_x0 = fig_w / fig_w_total
    ax_r = fig.add_axes([strip_x0 + 0.04, 0.20, (1 - strip_x0) - 0.08, 0.60],
                        facecolor='#1a1a1a')
    for sca, (arr, info) in epsfs.items():
        o = info['oversampling']
        ny, nx = arr.shape
        yy, xx = np.mgrid[:ny, :nx]
        c = (ny - 1) / 2
        r = np.hypot(xx - c, yy - c).ravel() / o
        rb = np.arange(0, r.max(), 0.25)
        idx = np.digitize(r, rb)
        prof = np.array([arr.ravel()[idx == i].mean() if (idx == i).any() else np.nan
                         for i in range(1, len(rb))])
        ax_r.semilogy(rb[:-1] + 0.125, prof / np.nanmax(prof), lw=0.7, label=f'{sca:02d}')
    ax_r.set_xlabel('radius (native px)', color='white', fontsize=9)
    ax_r.set_ylabel('azimuthal mean / peak', color='white', fontsize=9)
    ax_r.set_xlim(0, next(iter(epsfs.values()))[1]['size'] / 2)
    ax_r.set_ylim(1e-4, 1.5)
    ax_r.tick_params(colors='white', labelsize=8)
    for spine in ax_r.spines.values():
        spine.set_color('#555555')
    ax_r.grid(alpha=0.2, color='#555555')
    ax_r.legend(fontsize=7, ncol=3, title='SCA', title_fontsize=8,
                labelcolor='white', facecolor='#1a1a1a', edgecolor='#555555')

    ax.text(0.5 * (x_hi + x_lo), y_hi - 1.5,
            title or 'Effective PSF per SCA',
            color='white', fontsize=12, ha='center', va='top',
            transform=ax.transData, family='serif')
    ax.axis('off')
    _add_watermark(fig)
    fig_dpi = dpi if dpi is not None else round(300 * fig_w / 14.0)
    fig.savefig(out_path, dpi=fig_dpi, facecolor=fig.get_facecolor())
    plt.close(fig)
    if not quiet:
        print(f'[roman_phot] ePSF mosaic -> {out_path}', file=sys.stderr)
