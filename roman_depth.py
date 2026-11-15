"""5-sigma point-source depth of one SCA, measured on empty sky (roman-phot).

The same method as roman-stack-depth (random apertures on pixels no source
covers, robust scatter of the fluxes), but with roman-phot's own
measurements, so the depth describes its catalogues:

- aperture: roman-phot's aperture, local sky annulus and masks
  (`roman_photometry.aperture_photometry_robust`), times the aperture
  correction at each position, i.e. `flux_corrected` of a point source;
- PSF: the SCA's ePSF fitted at fixed positions (`roman_epsf.psf_photometry
  (fixed=True)`, 7x7 box, global sky only, as the catalogue fit), times
  `psf_flux_scale`, i.e. the flux behind the catalogue's `mag_ab`.

sigma = 1.4826 x MAD of those fluxes, so correlated noise and faint
undetected sources count. depth = zp_ab - 2.5 log10(5 sigma) (AB mag of a
point source measured at SNR 5). The `_pred` values use the median error the
catalogue would quote for the same apertures instead (err ratio = measured /
quoted sigma; > 1 = catalogue errors too small).

Positions: pixels whose whole disk of radius max(aperture, PSF box) + 1 px
is clear of bad pixels and of every pass-1 / pass-2 segment grown by
`SRC_GROW` px, drawn uniformly (with a random sub-pixel offset) by rejection
sampling, so no full-image filter is needed.
"""

import numpy as np

N_APERTURES = 3000      # per SCA; robust sigma to ~2 % (0.02 mag)
MIN_APERTURES = 200     # fewer free positions -> no depth ('few_apertures')
NSIGMA = 5.0
SRC_GROW = 3            # px grown around every segment
CROWD_FRAC = 0.1        # Fix H crowd_frac above this -> flag 'crowded' (values kept)
_MAD = 1.4826
_AB_UJY = 23.9          # AB mag of 1 uJy


def _disk_offsets(r):
    n = int(np.ceil(r))
    yy, xx = np.mgrid[-n:n + 1, -n:n + 1]
    keep = xx ** 2 + yy ** 2 <= r ** 2
    return xx[keep], yy[keep]


def empty_positions(blocked, radius, n, rng, *, edge=0, max_draw=400_000):
    """Up to `n` random (x, y) whose disk of `radius` px has no `blocked`
    pixel, at least `edge` px from the border, plus the free fraction of
    the SCA (accepted / drawn). Pixel centres + uniform +-0.5 px offsets."""
    ny, nx = blocked.shape
    ox, oy = _disk_offsets(radius)
    lo = max(int(np.ceil(radius)), int(edge))
    if nx <= 2 * lo or ny <= 2 * lo:
        return np.empty(0), np.empty(0), 0.0
    acc, drawn, n_ok = [], 0, 0
    chunk = max(4 * n, 20_000)
    while drawn < max_draw and n_ok < n:
        cx = rng.integers(lo, nx - lo, chunk)
        cy = rng.integers(lo, ny - lo, chunk)
        drawn += chunk
        ok = ~blocked[cy[:, None] + oy[None, :], cx[:, None] + ox[None, :]].any(axis=1)
        n_ok += int(ok.sum())
        acc.append(cy[ok] * nx + cx[ok])
    free_frac = n_ok / drawn
    idx = np.concatenate(acc)
    _, first = np.unique(idx, return_index=True)     # each pixel once, draw order kept
    idx = idx[np.sort(first)][:n]
    x = (idx % nx).astype(float)
    y = (idx // nx).astype(float)
    x += rng.uniform(-0.5, 0.5, len(x))
    y += rng.uniform(-0.5, 0.5, len(y))
    return x, y, free_frac


def _rsig(v):
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    return _MAD * float(np.median(np.abs(v - np.median(v)))) if len(v) else float('nan')


def _mag(sigma, zp_ab, nsigma=NSIGMA):
    with np.errstate(invalid='ignore', divide='ignore'):
        return float(zp_ab - 2.5 * np.log10(nsigma * sigma)) if sigma > 0 else float('nan')


def empty_result(flag=''):
    """The summary columns with no measurement."""
    out = {f'depth_{m}{s}': float('nan') for m in ('ap', 'psf')
           for s in ('', '_pred', '_sigma_ujy', '_err_ratio')}
    out.update(depth_n_ap=0, depth_n_psf=0, depth_free_frac=float('nan'), depth_flag=flag)
    return out


def sca_depth(data_sub, err, bad, segms, *, zp_ab, r_ap, r_in, r_out, ap_corr=None,
              psf=None, crowd_frac=float('nan'), n=N_APERTURES, seed=0,
              min_apertures=MIN_APERTURES):
    """Measured 5-sigma depth of one SCA in aperture and PSF photometry.

    data_sub, err: roman-phot's background-subtracted image and error array
    (same units). bad: pixels roman-phot masks (full_bad | hot). segms:
    segmentation images (pass 1, pass 2; None skipped). ap_corr(x, y): the
    aperture correction roman-phot used (None = 1). psf: dict(mask, epsf,
    oversampling, psf_for, scale) for the ePSF fit, or None (no PSF depth).
    Returns the `depth_*` summary columns (see empty_result).
    """
    from roman_photometry import aperture_photometry_robust, build_global_source_mask
    out = empty_result()
    srcs = [build_global_source_mask(s, dilate=SRC_GROW) for s in segms if s is not None]
    blocked = np.asarray(bad, bool) | ~np.isfinite(data_sub)
    for m in srcs:
        blocked = blocked | m
    # The 7x7 PSF box must be clear too (corner at 3 sqrt(2) px).
    radius = max(r_ap, 3 * np.sqrt(2)) + 1.0
    rng = np.random.default_rng(seed)
    x, y, free = empty_positions(blocked, radius, n, rng, edge=radius + 4)
    out['depth_free_frac'] = free
    flags = []
    if np.isfinite(crowd_frac) and crowd_frac > CROWD_FRAC:
        flags.append('crowded')
    if len(x) < min_apertures:
        flags.append('few_apertures')
        out['depth_flag'] = ','.join(flags)
        return out
    to_ujy = 10 ** ((_AB_UJY - zp_ab) / 2.5)

    # Aperture photometry: annulus masked for bad pixels and sources, as
    # photometer_points does (it masks pass-1 segments grown by 3 px).
    ann_src = srcs[0] if srcs else None
    ph = aperture_photometry_robust(
        data_sub, err, np.column_stack([x, y]), np.zeros(len(x), int),
        r_aperture=r_ap, r_annulus_in=r_in, r_annulus_out=r_out,
        bad_mask=np.asarray(bad, bool), global_source_mask=ann_src)
    corr = np.ones(len(x)) if ap_corr is None else np.asarray(ap_corr(x, y), float)
    f = np.asarray(ph['flux_bkgsub'], float) * corr
    e = np.asarray(ph['flux_err'], float) * corr
    good = np.isfinite(f) & np.isfinite(e) & (np.asarray(ph['npix_annulus']) > 0)
    if good.sum() >= min_apertures:
        s, sp = _rsig(f[good]), float(np.median(e[good]))
        out.update(depth_ap=_mag(s, zp_ab), depth_ap_pred=_mag(sp, zp_ab),
                   depth_ap_sigma_ujy=s * to_ujy, depth_ap_err_ratio=s / sp,
                   depth_n_ap=int(good.sum()))

    if psf is not None and np.isfinite(psf.get('scale', np.nan)):
        import roman_epsf
        r = roman_epsf.psf_photometry(x, y, data_sub, err, psf['mask'], psf.get('epsf'),
                                      psf.get('oversampling'), psf_for=psf.get('psf_for'),
                                      fixed=True)
        ok = r['ok'] & np.isfinite(r['flux']) & (r['masked'] < 0.05)
        if ok.sum() >= min_apertures:
            f, e = psf['scale'] * r['flux'][ok], psf['scale'] * r['flux_err'][ok]
            s, sp = _rsig(f), float(np.median(e))
            out.update(depth_psf=_mag(s, zp_ab), depth_psf_pred=_mag(sp, zp_ab),
                       depth_psf_sigma_ujy=s * to_ujy, depth_psf_err_ratio=s / sp,
                       depth_n_psf=int(ok.sum()))
    elif psf is None:
        flags.append('no_psf')
    else:
        flags.append('no_psf_scale')
    out['depth_flag'] = ','.join(flags)
    return out
