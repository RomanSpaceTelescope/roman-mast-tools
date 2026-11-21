"""Compare two roman-mosaic folders on the same grid: one made from MAST's
L3 visit coadds (`roman-mosaic --l3`), one from the L2 SCAs.

    python scripts/docs/compare_l3_mosaic.py L3_DIR L2_DIR --out OUT --name NAME
        [--zoom RA DEC ARCSEC]

Writes to OUT:
  NAME_panels.jpg   L3 | ours | L3 - ours, same stretch around each sky,
                    plus a zoomed row (--zoom, default: the brightest
                    isolated star)
  NAME_stats.png    star flux ratio L3/ours vs magnitude, centroid offsets,
                    sky (64-px block medians) of both
  NAME_stars.csv    matched isolated stars: positions, fluxes, offsets
  NAME_summary.json the numbers quoted in docs/workflows/mosaic-from-l3.md

Needs photutils and scipy. Both folders must share the grid
(`roman-mosaic --write-grid`, then `--grid-from` for both)."""

import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..'))
from roman_mosaic import MosaicProducts  # noqa: E402

BLOCK = 64          # px, sky block size
R_AP = 4.0          # px aperture radius (0.44" at 0.11"/px)
R_IN, R_OUT = 12.0, 18.0


def load(path):
    mp = MosaicProducts(path)
    sci, w = mp.load(1, quiet=True)
    nexp = None
    try:
        from astropy.io import fits
        parts = np.zeros_like(sci, dtype=np.int16)
        for f, x0, y0, nx, ny in mp.tiles:
            with fits.open(f) as h:
                if 'NEXP' in h:
                    parts[y0:y0 + ny, x0:x0 + nx] = h['NEXP'].data
        nexp = parts
    except Exception:  # noqa: BLE001
        pass
    return mp, sci.astype(np.float32), w, nexp


def sky_stats(img, mask):
    from astropy.stats import sigma_clipped_stats
    v = img[mask & np.isfinite(img)]
    _, med, std = sigma_clipped_stats(v[::3], sigma=3.0, maxiters=10)
    return float(med), float(std)


def block_sky(img, src_mask, b=BLOCK, min_frac=0.5):
    ny, nx = img.shape[0] // b, img.shape[1] // b
    out = np.full((ny, nx), np.nan)
    for j in range(ny):
        for i in range(nx):
            blk = img[j * b:(j + 1) * b, i * b:(i + 1) * b]
            m = ~src_mask[j * b:(j + 1) * b, i * b:(i + 1) * b] & np.isfinite(blk)
            if m.mean() >= min_frac:
                out[j, i] = np.median(blk[m])
    return out


def source_mask(img, sky, std, grow=4):
    from scipy.ndimage import binary_dilation
    m = np.isfinite(img) & (img > sky + 3 * std)
    return binary_dilation(m, iterations=grow)


def stretch(img, sky, std, lo=-2, hi=60):
    a = np.clip((img - (sky + lo * std)) / ((hi - lo) * std), 0, 1)
    return np.arcsinh(10 * a) / np.arcsinh(10)


def measure(img, xy):
    from photutils.aperture import (ApertureStats, CircularAnnulus,
                                    CircularAperture)
    from photutils.centroids import centroid_2dg
    ap = CircularAperture(xy, R_AP)
    an = CircularAnnulus(xy, R_IN, R_OUT)
    bkg = ApertureStats(img, an, sigma_clip=None).median
    st = ApertureStats(img, ap)
    flux = st.sum - bkg * ap.area
    cen = []
    for x, y in xy:
        x0, y0 = int(round(x)), int(round(y))
        cut = img[y0 - 5:y0 + 6, x0 - 5:x0 + 6]
        if cut.shape != (11, 11) or not np.isfinite(cut).all():
            cen.append((np.nan, np.nan))
            continue
        cx, cy = centroid_2dg(cut - np.median(cut))
        cen.append((x0 - 5 + cx, y0 - 5 + cy))
    return np.asarray(flux), np.asarray(cen)


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('l3')
    p.add_argument('l2')
    p.add_argument('--out', required=True)
    p.add_argument('--name', required=True)
    p.add_argument('--title', default='')
    p.add_argument('--zoom', nargs=3, type=float, default=None,
                   metavar=('RA', 'DEC', 'ARCSEC'))
    p.add_argument('--nsigma', type=float, default=30.0)
    p.add_argument('--mag-min', type=float, default=19.0,
                   help='brightest AB mag used for the flux ratio (cores '
                        'saturate above it; default 19)')
    a = p.parse_args()
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from photutils.detection import DAOStarFinder

    os.makedirs(a.out, exist_ok=True)
    m3, s3, w3, n3 = load(a.l3)
    m2, s2, w2, n2 = load(a.l2)
    if s3.shape != s2.shape or not np.allclose(w3.wcs.crpix, w2.wcs.crpix):
        sys.exit(f'not on the same grid: {s3.shape} vs {s2.shape}')
    both = np.isfinite(s3) & np.isfinite(s2)
    sky3, sd3 = sky_stats(s3, both)
    sky2, sd2 = sky_stats(s2, both)
    srcm = source_mask(s2, sky2, sd2) | source_mask(s3, sky3, sd3)
    sky3c, sd3c = sky_stats(s3, both & ~srcm)
    sky2c, sd2c = sky_stats(s2, both & ~srcm)
    pix_sr = (abs(np.linalg.det(w2.pixel_scale_matrix)) * (np.pi / 180) ** 2)

    # Sources found in each image; matched within 1.5 px = real in both.
    # Found in one only: spikes (cosmic rays, hot pixels) that one of the
    # two pipelines removed, or real sources the other lost.
    from scipy.spatial import cKDTree

    def find(img, sky, sd):
        d = np.where(both, img - sky, 0.0)
        t = DAOStarFinder(fwhm=1.8, threshold=a.nsigma * sd, sharplo=0.2,
                          sharphi=1.2, roundlo=-0.8, roundhi=0.8,
                          exclude_border=True)(d)
        return (np.zeros((0, 2)) if t is None else
                np.transpose([t['xcentroid'], t['ycentroid']]))

    xy2, xy3 = find(s2, sky2c, sd2c), find(s3, sky3c, sd3c)
    d23, _ = cKDTree(xy3).query(xy2) if len(xy3) else (np.full(len(xy2), np.inf), None)
    d32, _ = cKDTree(xy2).query(xy3) if len(xy2) else (np.full(len(xy3), np.inf), None)
    only2, only3 = xy2[d23 > 1.5], xy3[d32 > 1.5]
    xy = xy2[d23 <= 1.5]
    n_match_all = int(len(xy))
    dist, _ = cKDTree(xy).query(xy, k=2)
    edge = 25
    keep = ((dist[:, 1] > 15) & (xy[:, 0] > edge) & (xy[:, 1] > edge)
            & (xy[:, 0] < s2.shape[1] - edge) & (xy[:, 1] < s2.shape[0] - edge))
    xy = xy[keep]
    full = np.array([both[int(y) - 18:int(y) + 19, int(x) - 18:int(x) + 19].all()
                     for x, y in xy])
    xy = xy[full]
    f2, c2 = measure(np.where(both, s2, np.nan), xy)
    f3, c3 = measure(np.where(both, s3, np.nan), xy)
    jy2 = f2 * 1e6 * pix_sr
    mag = -2.5 * np.log10(np.clip(jy2, 1e-30, None) / 3631.0)
    ratio = f3 / f2
    off = (c3 - c2) * abs(np.linalg.det(w2.pixel_scale_matrix)) ** 0.5 * 3.6e6  # mas
    good = np.isfinite(ratio) & (f2 > 0) & np.isfinite(off).all(axis=1)
    peak = np.array([np.nanmax(s2[int(y) - 2:int(y) + 3, int(x) - 2:int(x) + 3])
                     for x, y in xy]) if len(xy) else np.zeros(0)
    unsat = good & (mag > a.mag_min)

    def robust(v):
        v = v[np.isfinite(v)]
        if not len(v):
            return np.nan, np.nan
        med = float(np.median(v))
        return med, float(1.4826 * np.median(np.abs(v - med)))

    rmed, rmad = robust(ratio[unsat])
    bright = unsat & (mag < np.nanpercentile(mag[unsat], 50)) if unsat.any() else unsat
    rb, rbm = robust(ratio[bright])
    oxm, oxs = robust(off[good, 0])
    oym, oys = robust(off[good, 1])

    b3 = block_sky(s3, srcm | ~both)
    b2 = block_sky(s2, srcm | ~both)
    diff_px = (s3 - sky3c) - (s2 - sky2c)
    dsky, dstd = sky_stats(diff_px, both & ~srcm)
    summ = dict(
        name=a.name, l3=os.path.abspath(a.l3), l2=os.path.abspath(a.l2),
        shape=list(s2.shape), pixel_scale_arcsec=float(
            abs(np.linalg.det(w2.pixel_scale_matrix)) ** 0.5 * 3600),
        covered_both_frac=float(both.mean()),
        sky_l3=sky3c, sky_l2=sky2c, sky_ratio=sky3c / sky2c,
        noise_l3=sd3c, noise_l2=sd2c, noise_ratio=sd3c / sd2c,
        nexp_l3_median=float(np.median(n3[both])) if n3 is not None else None,
        nexp_l2_median=float(np.median(n2[both])) if n2 is not None else None,
        block_sky_rms_l3=float(np.nanstd(b3)), block_sky_rms_l2=float(np.nanstd(b2)),
        block_sky_ptp_l3=float(np.nanpercentile(b3, 99) - np.nanpercentile(b3, 1)),
        block_sky_ptp_l2=float(np.nanpercentile(b2, 99) - np.nanpercentile(b2, 1)),
        diff_noise=dstd,
        n_stars=int(unsat.sum()), flux_ratio_median=rmed, flux_ratio_mad=rmad,
        flux_ratio_bright_half=rb, flux_ratio_bright_mad=rbm,
        offset_mas_x=[oxm, oxs], offset_mas_y=[oym, oys],
        n_found_ours=int(len(xy2)), n_found_l3=int(len(xy3)),
        n_matched=n_match_all, n_matched_isolated=int(len(xy)), n_only_ours=int(len(only2)),
        n_only_l3=int(len(only3)), mag_min=a.mag_min,
        aperture_px=R_AP, units=m2.units, sky_mode_l3=m3.sky, sky_mode_l2=m2.sky,
        l2_zp=str(m2.header.get('MOSZPCOR')), l3_zp=str(m3.header.get('MOSZPCOR')),
    )
    with open(os.path.join(a.out, f'{a.name}_summary.json'), 'w') as fh:
        json.dump(summ, fh, indent=1, default=float)
    import csv
    with open(os.path.join(a.out, f'{a.name}_stars.csv'), 'w', newline='') as fh:
        wr = csv.writer(fh)
        wr.writerow(['x', 'y', 'mag_ab_ours', 'flux_l3', 'flux_ours', 'ratio',
                     'dx_mas', 'dy_mas', 'used'])
        for k in range(len(xy)):
            wr.writerow([round(xy[k, 0], 2), round(xy[k, 1], 2),
                         round(mag[k], 3), f3[k], f2[k], ratio[k],
                         round(off[k, 0], 2), round(off[k, 1], 2), int(unsat[k])])

    # ---- panels -------------------------------------------------------------
    if a.zoom:
        zx, zy = w2.wcs_world2pix([a.zoom[0]], [a.zoom[1]], 0)
        zx, zy, half = float(zx[0]), float(zy[0]), a.zoom[2] / 2 / summ['pixel_scale_arcsec']
    else:
        k = np.nanargmax(np.where(unsat, f2, -np.inf)) if unsat.any() else 0
        zx, zy = (xy[k] if len(xy) else (s2.shape[1] / 2, s2.shape[0] / 2))
        half = 60
    zs = (slice(max(0, int(zy - half)), int(zy + half)),
          slice(max(0, int(zx - half)), int(zx + half)))
    fig, ax = plt.subplots(2, 3, figsize=(15, 10.6),
                           gridspec_kw=dict(height_ratios=[1, 0.55]))
    dlim = 5 * dstd
    for row, sl in ((0, (slice(None), slice(None))), (1, zs)):
        ims = [stretch(s3[sl], sky3c, sd3c), stretch(s2[sl], sky2c, sd2c),
               diff_px[sl]]
        for i, im in enumerate(ims):
            kw = (dict(cmap='gray', vmin=0, vmax=1) if i < 2 else
                  dict(cmap='RdBu_r', vmin=-dlim, vmax=dlim))
            h = ax[row, i].imshow(im, origin='lower', interpolation='nearest', **kw)
            ax[row, i].set_xticks([])
            ax[row, i].set_yticks([])
            if row == 0 and i == 2:
                cb = fig.colorbar(h, ax=ax[row, i], fraction=0.046, pad=0.02)
                cb.set_label(f'L3 − ours, each minus its sky [{m2.units}]')
    if True:
        r = plt.Rectangle((zs[1].start, zs[0].start), zs[1].stop - zs[1].start,
                          zs[0].stop - zs[0].start, fill=False, ec='#f2b134', lw=1.2)
        ax[0, 0].add_patch(r)
    ax[0, 0].set_title(f'MAST L3 visit coadd(s) via roman-mosaic --l3\n'
                       f'sky {sky3c:.4f}, σ {sd3c:.4f} {m2.units}', fontsize=10)
    ax[0, 1].set_title(f'roman-mosaic from the L2 files\n'
                       f'sky {sky2c:.4f}, σ {sd2c:.4f} {m2.units}', fontsize=10)
    ax[0, 2].set_title(f'difference (±5σ = ±{dlim:.3g})\n'
                       f'stars: L3/ours = {rmed:.3f} ± {rmad:.3f} '
                       f'({summ["n_stars"]})\n○ only in ours ({len(only2)}), '
                       f'□ only in L3 ({len(only3)})', fontsize=10)
    for (x, y) in only2:
        ax[0, 2].plot(x, y, 'o', mfc='none', mec='#222', ms=7, mew=0.8)
    for (x, y) in only3:
        ax[0, 2].plot(x, y, 's', mfc='none', mec='#2a7a2a', ms=7, mew=0.8)
    ax[1, 0].set_ylabel('zoom (yellow box)')
    fig.suptitle(a.title or a.name, fontsize=12)
    fig.tight_layout()
    fig.savefig(os.path.join(a.out, f'{a.name}_panels.jpg'), dpi=110,
                pil_kwargs=dict(quality=88))
    plt.close(fig)

    # ---- stats --------------------------------------------------------------
    fig, ax = plt.subplots(1, 4, figsize=(17, 4.2))
    ax[0].axhline(1, color='#888', lw=0.8)
    ax[0].scatter(mag[good & ~unsat], ratio[good & ~unsat], s=10, c='#c44',
                  label=f'brighter than {a.mag_min:g} (saturated cores; not used)')
    ax[0].scatter(mag[unsat], ratio[unsat], s=10, c='#2a6fb0',
                  label=f'used: median {rmed:.3f}')
    ax[0].set_ylim(max(0.5, rmed - 8 * max(rmad, 0.01)),
                   min(1.5, rmed + 8 * max(rmad, 0.01)))
    ax[0].set_xlabel('AB mag (ours, r = 0.44" aperture)')
    ax[0].set_ylabel('aperture flux  L3 / ours')
    ax[0].legend(fontsize=8, loc='lower left')
    ax[0].set_title('star fluxes', fontsize=10)
    lim = max(30.0, 4 * max(oxs, oys) if np.isfinite(oxs) else 30.0)
    ax[1].scatter(off[good, 0], off[good, 1], s=8, c='#2a6fb0')
    ax[1].axhline(0, color='#888', lw=0.8)
    ax[1].axvline(0, color='#888', lw=0.8)
    ax[1].set_xlim(-lim, lim)
    ax[1].set_ylim(-lim, lim)
    ax[1].set_aspect('equal')
    ax[1].set_xlabel('Δx L3 − ours [mas]')
    ax[1].set_ylabel('Δy [mas]')
    ax[1].set_title(f'centroids: ({oxm:+.1f}, {oym:+.1f}) mas, '
                    f'MAD ({oxs:.1f}, {oys:.1f})', fontsize=10)
    vlo = np.nanpercentile(np.r_[b3.ravel(), b2.ravel()] - np.r_[
        np.full(b3.size, sky3c), np.full(b2.size, sky2c)], 1)
    vhi = np.nanpercentile(np.r_[b3.ravel(), b2.ravel()] - np.r_[
        np.full(b3.size, sky3c), np.full(b2.size, sky2c)], 99)
    v = max(abs(vlo), abs(vhi))
    for i, (b, lab, s) in enumerate(((b3, 'L3', sky3c), (b2, 'ours', sky2c))):
        h = ax[2 + i].imshow(b - s, origin='lower', cmap='RdBu_r', vmin=-v, vmax=v)
        ax[2 + i].set_xticks([])
        ax[2 + i].set_yticks([])
        ax[2 + i].set_title(f'{lab}: sky in {BLOCK}-px blocks − median\n'
                            f'rms {np.nanstd(b):.2e} {m2.units}', fontsize=10)
    fig.colorbar(h, ax=ax[2:], fraction=0.03, pad=0.02).set_label(m2.units)
    fig.suptitle(a.title or a.name, fontsize=11)
    fig.savefig(os.path.join(a.out, f'{a.name}_stats.png'), dpi=110,
                bbox_inches='tight')
    plt.close(fig)
    print(json.dumps(summ, indent=1, default=float))


if __name__ == '__main__':
    main()
