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
                      max_stars=EPSF_MAX_STARS, locus_nsig=EPSF_LOCUS_NSIG):
    """Rows of the classified `merged` table usable as ePSF stars.

    Point sources (and unsaturated bright-star rows) on the stellar
    concentration locus stored in merged.meta by Fix E, SNR >= snr_min, a
    clean core, the whole stamp on the detector, and no other real
    detection inside the stamp. Returns row indices, brightest first.
    """
    from scipy.spatial import cKDTree
    n = len(merged)
    if n == 0:
        return np.array([], dtype=int)
    x = np.asarray(merged['x_centroid'], float)
    y = np.asarray(merged['y_centroid'], float)
    cls = np.asarray(merged['class']).astype(str)
    bs = (np.asarray(merged['bs_flag']).astype(str) if 'bs_flag' in merged.colnames
          else np.full(n, ''))
    snr = np.asarray(merged['snr_est'], float)
    conc = np.asarray(merged['concentration'], float)
    ok = (cls == 'point') & np.isin(bs, ('', 'bright_star', 'bs_neighbour'))
    ok &= np.isfinite(x) & np.isfinite(y) & (snr >= snr_min)
    c0, sig = merged.meta.get('locus_conc'), merged.meta.get('locus_conc_sigma')
    if c0 is not None and sig is not None and np.isfinite(c0) and np.isfinite(sig):
        ok &= np.abs(conc - c0) <= locus_nsig * sig
    half = size // 2
    ny, nx = bad.shape
    ok &= (x >= half + 1) & (y >= half + 1) & (x < nx - half - 2) & (y < ny - half - 2)
    # Isolation from every detection, artifacts included: in crowded fields
    # (LMC) 'artifact' rows are often real neighbours inside a bright star's
    # zone, and a neighbour in the stamp widens the ePSF (EE50 9 px vs 1.7).
    real = np.isfinite(x) & np.isfinite(y)
    k = np.flatnonzero(ok)
    if len(k) and real.sum() >= 2:
        d, _ = cKDTree(np.column_stack([x[real], y[real]])).query(np.column_stack([x[k], y[k]]), k=2)
        dn = np.where(d[:, 0] < 1e-6, d[:, 1], d[:, 0])
        k = k[dn > half * np.sqrt(2)]
    # Clean core: saturated / hot-pixel-masked centres bias the stack.
    r = EPSF_CORE_CLEAN_PIX
    yy, xx = np.mgrid[-r:r + 1, -r:r + 1]
    disk = (xx ** 2 + yy ** 2) <= r * r
    clean = [not bad[int(round(y[i])) - r:int(round(y[i])) + r + 1,
                     int(round(x[i])) - r:int(round(x[i])) + r + 1][disk].any() for i in k]
    k = k[np.asarray(clean, bool)] if len(k) else k
    return k[np.argsort(-snr[k])][:max_stars]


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
    idx = select_epsf_stars(merged, bad, **{k: v for k, v in kw.items()
                                            if k in ('size', 'snr_min', 'max_stars')})
    if len(idx) < EPSF_MIN_STARS:
        return None, dict(n_stars=int(len(idx)), reason=f'fewer than {EPSF_MIN_STARS} stars')
    x = np.asarray(merged['x_centroid'], float)[idx]
    y = np.asarray(merged['y_centroid'], float)[idx]
    return build_epsf(data_sub, x, y, err=err, bad=bad,
                      **{k: v for k, v in kw.items() if k in ('size', 'oversampling', 'maxiters')})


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


def make_epsf_mosaic_png(epsfs, out_path, *, title=None, quiet=False):
    """3 x 6 grid of per-SCA ePSFs (log stretch) with FWHM / ellipticity /
    star count, plus a radial-profile panel comparing all SCAs."""
    import sys
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    epsfs = {s: v for s, v in sorted(epsfs.items()) if v is not None and v[0] is not None}
    if not epsfs:
        return
    fig = plt.figure(figsize=(16, 7.5), facecolor='white')
    gs = fig.add_gridspec(3, 8, width_ratios=[1] * 6 + [0.15, 2.2])
    peak = max(v[0].max() for v in epsfs.values())
    for sca in range(1, 19):
        ax = fig.add_subplot(gs[(sca - 1) // 6, (sca - 1) % 6])
        ax.set_xticks([])
        ax.set_yticks([])
        if sca not in epsfs:
            ax.text(0.5, 0.5, f'WFI{sca:02d}\n—', ha='center', va='center', transform=ax.transAxes)
            continue
        arr, info = epsfs[sca]
        ax.imshow(np.clip(arr, peak * 1e-4, None), origin='lower', cmap='inferno',
                  norm=LogNorm(vmin=peak * 1e-4, vmax=peak))
        ax.set_title(f"WFI{sca:02d}  EE50 {info['ee50_pix']:.2f}px\n"
                     f"FWHM {info['fwhm_pix']:.2f}  e={info['ellipticity']:.2f}  N={info['n_stars']}",
                     fontsize=7)
    ax = fig.add_subplot(gs[:, 7])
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
        ax.semilogy(rb[:-1] + 0.125, prof / np.nanmax(prof), lw=0.8, label=f'{sca:02d}')
    ax.set_xlabel('radius (native px)')
    ax.set_ylabel('azimuthal mean / peak')
    ax.set_xlim(0, (next(iter(epsfs.values()))[1]['size']) / 2)
    ax.set_ylim(1e-4, 1.5)
    ax.legend(fontsize=6, ncol=3, title='SCA', title_fontsize=7)
    ax.grid(alpha=0.3)
    fig.suptitle(title or 'Effective PSF per SCA', fontsize=10)
    fig.tight_layout()
    fig.savefig(out_path, dpi=120)
    plt.close(fig)
    if not quiet:
        print(f'[roman_phot] ePSF mosaic -> {out_path}', file=sys.stderr)
