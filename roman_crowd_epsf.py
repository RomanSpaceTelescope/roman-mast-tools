"""ePSF of a CrowdPhot SCA, estimated from the image's own stars.

roman-phot's normal ePSF (roman_epsf.epsf_for_sca) needs isolated stars from the
stellar locus; on the very crowded SCAs that go to CrowdPhot it is contaminated
by neighbours. Here (roman-phot --crowdphot, on by default):

1. Seed: CrowdPhot's own builder (Anderson & King residual stacking,
   CrowdPhot.PSF.fit_psf, julia/crowdphot/epsf_seed.jl) on the bright stars
   that dominate their own cutout. No CRDS or roman-phot ePSF is involved.
   It has no neighbour subtraction, so its wings carry neighbour light.
2. Rebuild (roman-crowd-check's method, issue #200, made local): the seed
   models every CrowdPhot source; the sky under the crowd is re-estimated on the
   star-subtracted image (residual_sky_map); for the brightest clean stars
   (>= 13 px apart) the neighbours within 26 px are refitted (flux + shift,
   Gauss-Seidel) and subtracted, and the ePSF is built from those
   neighbour-subtracted stamps (photutils EPSFBuilder, roman_epsf.build_epsf).
   Repeated `cycles` times with the new ePSF. Only the neighbourhoods of the
   chosen stars are refitted (a few thousand sources of 400k).

The result goes where the standard path's ePSF goes ({exp}_sca{NN}_epsf.fits,
the ePSF mosaic, the epsf_* summary columns, epsf_source = 'crowdphot').
Numbers (1008 F062 SCA 18, 384k sources): notes/crowdphot_upgrade_2026-11-08.md.
"""
import sys
import time

import numpy as np

import roman_crowd_check as cc
import roman_epsf

REFIT_RADIUS = 26.0     # px: neighbours refitted and subtracted around each chosen star
MODEL_RADIUS = 40.0     # px: stars drawn into the residual (the rest is left in)


def _metrics(arr, os_):
    m = roman_epsf.epsf_metrics(arr, os_)
    return {k: float(m[k]) for k in ('fwhm_pix', 'ee50_pix', 'ee80_pix', 'ellipticity')}


def seed_info(arr, os_, run=None):
    """Info dict (roman_epsf layout) of the Julia seed alone."""
    run = run or {}
    info = _metrics(arr, os_)
    info.update(n_stars=int(run.get('epsf_seed_n_used', 0)), oversampling=int(os_),
                source='crowdphot-seed')
    return info


def estimate(data, err, mask, x, y, flux, snr, seed, *, cycles=2, passes=2,
             max_stars=300, snr_min=None, quiet=True):
    """(epsf_array, info) for one SCA.

    data, err : image (float, any finite-or-NaN), same units as `flux`
                (flux in image units x pixels: the sum of a star's pixels)
    mask      : True = pixel left out of the fits (DQ bad, saturated + grown)
    x, y      : 0-based source positions; flux, snr per source (rows to
                trust only: pass NaN for the rest)
    seed      : (array, oversampling) from the Julia seed builder
    Falls back to the seed when fewer than roman_epsf.EPSF_MIN_STARS clean
    stars are available (info['source'] = 'crowdphot-seed').
    """
    from scipy.spatial import cKDTree
    arr, os_ = seed
    sampler = roman_epsf.epsf_sampler(arr, os_)
    shape = data.shape
    x = np.asarray(x, float).copy()
    y = np.asarray(y, float).copy()
    f = np.asarray(flux, float).copy()
    snr = np.asarray(snr, float)
    drawn = np.isfinite(x) & np.isfinite(y) & np.isfinite(f) & (f > 0)
    f[~drawn] = 0.0
    if drawn.sum() < roman_epsf.EPSF_MIN_STARS:
        info = _metrics(arr, os_)
        info.update(n_stars=0, oversampling=int(os_), source='crowdphot-seed',
                    reason='too few CrowdPhot sources for the neighbour-subtracted rebuild')
        return arr, info

    t0 = time.time()
    data = np.asarray(data, np.float64)
    err = np.asarray(err, np.float64)
    # sky under the crowd: the seed models every source, what is left is sky
    resid = data - cc.render(shape, x[drawn], y[drawn], f[drawn], sampler)
    sky = cc.residual_sky_map(resid, mask)
    data_sub = data - sky
    del resid, data
    history = [dict(step='seed', **_metrics(arr, os_))]
    idx_all = np.flatnonzero(drawn)
    tree = cKDTree(np.c_[x[idx_all], y[idx_all]])
    cur_arr, cur_os, cur_info = arr, os_, None
    for cyc in range(max(int(cycles), 1)):
        sel = cc.pick_rebuild_stars(x, y, f, snr, drawn, mask, shape, max_stars=max_stars,
                                    **({} if snr_min is None else {'snr_min': float(snr_min)}))
        if len(sel) < roman_epsf.EPSF_MIN_STARS:
            if not quiet:
                print(f'[crowd_epsf] only {len(sel)} rebuild stars', file=sys.stderr)
            break
        centres = np.c_[x[sel], y[sel]]

        def near(r):
            hit = tree.query_ball_point(centres, r)
            return idx_all[np.unique(np.concatenate([np.asarray(h, int) for h in hit]))]
        r2, r1 = near(MODEL_RADIUS), near(REFIT_RADIUS)
        in_r2 = np.zeros(len(x), bool)
        in_r2[r2] = True
        fit = np.zeros(len(x), bool)
        fit[r1] = True
        # refit_all draws only stars with flux != 0: the rest of the SCA stays in the image
        xr, yr, fr, fer, _, okr, resid = cc.refit_all(
            data_sub, err, mask, x, y, np.where(in_r2, f, 0.0), fit, sampler,
            passes=passes, quiet=True)
        good = sel[okr[sel]]
        if len(good) < roman_epsf.EPSF_MIN_STARS:
            break
        img = resid
        cc.render(shape, xr[good], yr[good], fr[good], sampler, out=img)   # stars back in
        new_arr, new_info = roman_epsf.build_epsf(img, xr[good], yr[good], err=err, bad=mask)
        del img, resid
        cur_arr, cur_os, cur_info = new_arr, int(new_info['oversampling']), new_info
        sampler = roman_epsf.epsf_sampler(cur_arr, cur_os)
        upd = okr & fit & (fr > 0)
        x[upd], y[upd], f[upd] = xr[upd], yr[upd], fr[upd]
        history.append(dict(step=f'cycle {cyc + 1}', n_stars=int(len(good)),
                            **_metrics(cur_arr, cur_os)))
        if not quiet:
            print(f'[crowd_epsf] cycle {cyc + 1}: {len(good)} stars, EE50 '
                  f'{history[-1]["ee50_pix"]:.2f} EE80 {history[-1]["ee80_pix"]:.2f} px',
                  file=sys.stderr)
    if cur_info is None:
        info = _metrics(arr, os_)
        info.update(n_stars=0, oversampling=int(os_), source='crowdphot-seed',
                    reason='no neighbour-subtracted rebuild (too few clean stars)')
        return arr, info
    info = dict(cur_info)
    info.update(_metrics(cur_arr, cur_os))
    info.update(source='crowdphot', oversampling=cur_os, n_stars=int(history[-1]['n_stars']),
                seed_ee50_pix=history[0]['ee50_pix'], seed_ee80_pix=history[0]['ee80_pix'],
                cycles=len(history) - 1, history=history, t_wall=time.time() - t0,
                sky_median=float(np.nanmedian(sky)))
    return cur_arr, info
