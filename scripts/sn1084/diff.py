#!/usr/bin/env python
"""Stage B of the 1084 transient search: difference images + detection, one mosaic tile.

For every epoch e (one execution plan = one per-epoch F158 mosaic on the shared grid):

    R_e   = inverse-variance mean of all OTHER epochs        (leave-one-out reference)
    D_e   = S_e - R_e - sky_e                                 (sky_e: 128-px median grid of D)
    var_e = ERR_e^2 + ERR_R^2 + (f_mis * R_src)^2             (f_mis: PSF-mismatch term)
    SNR_e = (D w) * P / sqrt(w * P^2),   w = 1/var            (PSF matched filter)
    SNR_e /= 1.4826 MAD(SNR_e)                                 (empirical noise rescale)

Local extrema with |SNR| >= --thresh are written (both signs) with shape/vetting numbers
and, for |SNR| >= --stamp-thresh, 21x21 stamps of S_e, R_e, D_e.

The PSF P is an empirical stack of isolated stars in the all-epoch combination of this tile
(it already includes the mosaic resampling blur); Gaussian sigma 0.85 px if < 15 stars.

--inject N adds N fake point sources (P x flux, AB 23-29.5) to each epoch BEFORE the
difference, writes to <out>/inject/, and saves the truth table: completeness test.

Usage:
  python scripts/sn1084/diff.py --list                    # print the tile names (array size)
  python scripts/sn1084/diff.py --task-index $SLURM_ARRAY_TASK_ID [--inject 300]
"""
import argparse, glob, json, os, re, sys, time
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy import ndimage

ROOT = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/transients'
HALF = 10          # stamp half-size -> 21x21
AB0 = 3631.0


def epoch_tiles(root):
    """{plan: {tile: path}} from <root>/epochs/planNN/filter_*_n*/tiles/*.fits"""
    out = {}
    for d in sorted(glob.glob(f'{root}/epochs/plan*/filter_*_n*/tiles')):
        plan = re.search(r'plan(\d+)', d).group(1)
        out[plan] = {re.search(r'_(x\d\dy\d\d)\.fits$', f).group(1): f
                     for f in glob.glob(f'{d}/*_x??y??.fits')}
    return out


def all_tiles(et):
    return sorted(set().union(*[set(v) for v in et.values()])) if et else []


def plan_times(root):
    """mean start MJD per plan from each epoch's mosaic_members.csv"""
    from astropy.time import Time
    import csv
    t = {}
    for f in glob.glob(f'{root}/epochs/plan*/filter_*_n*/mosaic_members.csv'):
        plan = re.search(r'plan(\d+)', f).group(1)
        rows = list(csv.DictReader(open(f)))
        t[plan] = float(np.mean(Time([r['start'] for r in rows], scale='utc').mjd))
    return t


def grid_sky(img, w, cell=128):
    """sigma-clipped median on a cell grid, bilinear back to full size (NaN-safe)."""
    ny, nx = img.shape
    gy, gx = -(-ny // cell), -(-nx // cell)
    pad = np.full((gy * cell, gx * cell), np.nan, np.float32)
    pad[:ny, :nx] = np.where(w > 0, img, np.nan)
    blk = pad.reshape(gy, cell, gx, cell).transpose(0, 2, 1, 3).reshape(gy, gx, -1)
    with np.errstate(all='ignore'):
        med = np.nanmedian(blk, axis=2)
        mad = np.nanmedian(np.abs(blk - med[..., None]), axis=2)
        clip = np.where(np.abs(blk - med[..., None]) < 3 * 1.4826 * mad[..., None] + 1e-12, blk, np.nan)
        med = np.nanmedian(clip, axis=2)
    good = np.isfinite(med)
    if not good.any():
        return np.zeros_like(img)
    if not good.all():   # fill holes with nearest valid cell
        idx = ndimage.distance_transform_edt(~good, return_distances=False, return_indices=True)
        med = med[tuple(idx)]
    full = ndimage.zoom(med, cell, order=1, mode='nearest')[:ny, :nx]
    return full.astype(np.float32)


def empirical_psf(C, wC, nmax=200):
    """median stack of isolated, unsaturated stars in the combined image C (weights wC)."""
    sky = grid_sky(C, wC)
    sig = np.where(wC > 0, 1 / np.sqrt(np.maximum(wC, 1e-30)), np.inf)
    snr = np.where(wC > 0, (C - sky) / sig, 0)
    mx = ndimage.maximum_filter(snr, 21)
    ys, xs = np.nonzero((snr == mx) & (snr > 100) & (snr < 3000))
    stamps = []
    order = np.argsort(-snr[ys, xs])
    for i in order:
        y, x = ys[i], xs[i]
        if y < HALF + 3 or x < HALF + 3 or y >= C.shape[0] - HALF - 3 or x >= C.shape[1] - HALF - 3:
            continue
        cut = (C - sky)[y - HALF - 2:y + HALF + 3, x - HALF - 2:x + HALF + 3]
        wcut = wC[y - HALF - 2:y + HALF + 3, x - HALF - 2:x + HALF + 3]
        if (wcut <= 0).any() or not np.isfinite(cut).all():
            continue
        pk = cut[HALF + 2, HALF + 2]
        ring = cut.copy(); ring[HALF - 1:HALF + 6, HALF - 1:HALF + 6] = 0
        if ring.max() > 0.05 * pk:          # a neighbour: not isolated
            continue
        c3 = cut[HALF + 1:HALF + 4, HALF + 1:HALF + 4]
        c3 = np.clip(c3, 0, None)
        dy = (c3[2].sum() - c3[0].sum()) / c3.sum(); dx = (c3[:, 2].sum() - c3[:, 0].sum()) / c3.sum()
        sh = ndimage.shift(cut, (-dy, -dx), order=3, mode='nearest')[2:-2, 2:-2]
        stamps.append(sh / sh.sum())
        if len(stamps) >= nmax:
            break
    if len(stamps) < 15:
        yy, xx = np.mgrid[-HALF:HALF + 1, -HALF:HALF + 1]
        P = np.exp(-(xx ** 2 + yy ** 2) / (2 * 0.85 ** 2))
        return (P / P.sum()).astype(np.float32), 0
    P = np.median(stamps, axis=0)
    P = np.clip(P, 0, None)
    return (P / P.sum()).astype(np.float32), len(stamps)


def load(path):
    with fits.open(path, memmap=False) as h:
        S = h[0].data.astype(np.float32)
        E = h['ERR'].data.astype(np.float32)
        N = h['NEXP'].data.astype(np.int16)
        hdr = h[0].header
    w = np.where((N > 0) & np.isfinite(S) & np.isfinite(E) & (E > 0), 1 / np.maximum(E, 1e-30) ** 2, 0).astype(np.float32)
    return np.nan_to_num(S), w, N, hdr


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--root', default=ROOT)
    ap.add_argument('--list', action='store_true')
    ap.add_argument('--task-index', type=int)
    ap.add_argument('--tile')
    ap.add_argument('--tile-list', help='file with one tile name per line (index = --task-index)')
    ap.add_argument('--thresh', type=float, default=4.5)
    ap.add_argument('--stamp-thresh', type=float, default=5.0)
    ap.add_argument('--f-mis', type=float, default=0.03, help='PSF-mismatch fraction of the reference source flux')
    ap.add_argument('--inject', type=int, default=0, help='fake sources per epoch (completeness run)')
    ap.add_argument('--seed', type=int, default=1)
    a = ap.parse_args()

    et = epoch_tiles(a.root)
    tiles = all_tiles(et)
    if a.list:
        print(len(tiles)); print(' '.join(tiles)); return
    if a.tile_list:
        tiles = open(a.tile_list).read().split()
    tile = a.tile or tiles[a.task_index]
    plans = sorted(p for p in et if tile in et[p])
    sub = 'inject' if a.inject else 'detect'
    out = f'{a.root}/diff/{sub}'; os.makedirs(out, exist_ok=True)
    print(f'tile {tile}: epochs {plans}', flush=True)
    t0 = time.time()
    if len(plans) < 2:
        json.dump({'tile': tile, 'plans': plans, 'note': 'fewer than 2 epochs'}, open(f'{out}/{tile}.json', 'w'))
        return
    times = plan_times(a.root)
    S, W, N = {}, {}, {}
    for p in plans:
        S[p], W[p], N[p], hdr = load(et[p][tile])
    wcs = WCS(hdr)
    pixarea_sr = abs(np.linalg.det(wcs.pixel_scale_matrix)) * (np.pi / 180) ** 2
    to_jy = 1e6 * pixarea_sr                          # MJy/sr * px  ->  Jy
    ix, iy = int(tile[1:3]), int(tile[4:6]); X0, Y0 = ix * 4096, iy * 4096   # global grid offset

    Wsum = sum(W.values())
    C = sum(S[p] * W[p] for p in plans) / np.maximum(Wsum, 1e-30)
    P, npsf = empirical_psf(C, Wsum)
    P2 = (P ** 2).astype(np.float32)
    rng = np.random.default_rng(a.seed + 7919 * ix + 104729 * iy)

    truth = []
    if a.inject:
        yy, xx = np.mgrid[-HALF:HALF + 1, -HALF:HALF + 1]
        for p in plans:
            good = np.argwhere((N[p] >= 2) & (W[p] > 0))
            good = good[(good[:, 0] > 15) & (good[:, 1] > 15) & (good[:, 0] < 4080) & (good[:, 1] < 4080)]
            if len(good) == 0:
                continue
            for k in rng.choice(len(good), min(a.inject, len(good)), replace=False):
                y, x = good[k]
                fx, fy = rng.uniform(-0.5, 0.5, 2)
                mag = rng.uniform(23, 29.5)
                flux = AB0 * 10 ** (-0.4 * mag) / to_jy      # MJy/sr*px
                st = ndimage.shift(P, (fy, fx), order=3) * flux
                S[p][y - HALF:y + HALF + 1, x - HALF:x + HALF + 1] += st
                truth.append((p, x + fx + X0, y + fy + Y0, mag, x, y))

    rows, stamps, meta = [], [], {'tile': tile, 'plans': plans, 'npsf': int(npsf), 'epochs': {}}
    for e in plans:
        oth = [p for p in plans if p != e]
        wR = sum(W[p] for p in oth)
        R = sum(S[p] * W[p] for p in oth) / np.maximum(wR, 1e-30)
        NR = sum(N[p] for p in oth)
        m = (W[e] > 0) & (wR > 0)
        if m.sum() < 1000:
            continue
        D = np.where(m, S[e] - R, 0).astype(np.float32)
        D -= np.where(m, grid_sky(D, m.astype(np.float32)), 0)
        skyR = grid_sky(R, m.astype(np.float32))
        Rsrc = ndimage.maximum_filter(np.clip(np.where(m, R - skyR, 0), 0, None), 3)
        var = 1 / np.maximum(W[e], 1e-30) + 1 / np.maximum(wR, 1e-30) + (a.f_mis * Rsrc) ** 2
        w = np.where(m, 1 / var, 0).astype(np.float32)
        num = ndimage.correlate(D * w, P, mode='constant')
        den = ndimage.correlate(w, P2, mode='constant')
        ok = den > 0.5 * ndimage.correlate(m.astype(np.float32), P2, mode='constant') * np.median(w[m])
        ok &= ndimage.binary_erosion(m, iterations=3)
        snr = np.where(ok, num / np.sqrt(np.maximum(den, 1e-30)), 0)
        fpsf = np.where(ok, num / np.maximum(den, 1e-30), 0)
        v = snr[ok][::7]
        scale = 1.4826 * np.median(np.abs(v - np.median(v)))
        snr /= scale
        ef = 1.0 / np.sqrt(np.maximum(den, 1e-30)) * scale      # flux error (MJy/sr*px)
        meta['epochs'][e] = {'mjd': times.get(e), 'snr_scale': float(scale), 'npix': int(ok.sum()),
                             'lim5_mag': float(-2.5 * np.log10(5 * np.median(ef[ok]) * to_jy / AB0))}
        # local extrema of |SNR|
        A = np.abs(snr)
        pk = (A >= a.thresh) & (A == ndimage.maximum_filter(A, 5))
        ys, xs = np.nonzero(pk)
        if len(ys) > 30000:                  # bad epoch-tile: keep the strongest
            o = np.argsort(-A[ys, xs])[:30000]; ys, xs = ys[o], xs[o]
        sigR = 1 / np.sqrt(np.maximum(wR, 1e-30))
        for y, x in zip(ys, xs):
            s = float(snr[y, x])
            y0, y1, x0, x1 = max(y - 3, 0), y + 4, max(x - 3, 0), x + 4
            d = D[y0:y1, x0:x1] * np.sign(s)
            pos, neg = np.clip(d, 0, None).sum(), -np.clip(d, None, 0).sum()
            mfrac = 1 - m[y - 3:y + 4, x - 3:x + 4].mean() if 3 <= y < 4093 and 3 <= x < 4093 else 1.0
            # second moment of the positive part (size; PSF ~ 1)
            yy, xx = np.mgrid[y0:y1, x0:x1]
            q = np.clip(d, 0, None)
            r2 = ((yy - y) ** 2 + (xx - x) ** 2) * q
            size = float(np.sqrt(r2.sum() / q.sum())) if q.sum() > 0 else np.nan
            # reference: is there a source here, and how bright / compact?
            rsnr = float((R[y, x] - skyR[y, x]) / sigR[y, x])
            rr = R[max(y - 4, 0):y + 5, max(x - 4, 0):x + 5]
            ry, rx = np.unravel_index(np.argmax(rr), rr.shape)
            roff = float(np.hypot(ry + max(y - 4, 0) - y, rx + max(x - 4, 0) - x))
            ra, dec = wcs.all_pix2world([[x, y]], 0)[0]
            F = float(fpsf[y, x])
            mag = -2.5 * np.log10(abs(F) * to_jy / AB0) if F != 0 else np.nan
            rows.append((e, x + X0, y + Y0, ra, dec, s, F, float(ef[y, x]), mag, int(N[e][y, x]), int(NR[y, x]),
                         neg / max(pos, 1e-30), size, mfrac, rsnr, roff, float(Rsrc[y, x] / max(abs(F), 1e-30))))
            if abs(s) >= a.stamp_thresh and HALF <= y < 4096 - HALF and HALF <= x < 4096 - HALF:
                sl = np.s_[y - HALF:y + HALF + 1, x - HALF:x + HALF + 1]
                stamps.append(np.stack([S[e][sl], R[sl], D[sl]]).astype(np.float16))
            else:
                stamps.append(None)
        print(f'{tile} plan {e}: {len(ys)} peaks, scale {scale:.2f}, 5σ {meta["epochs"][e]["lim5_mag"]:.2f} AB', flush=True)

    cols = 'plan x y ra dec snr flux_psf flux_err mag nexp nexp_ref dipole size mask_frac ref_snr ref_peak_off ref_over_diff'.split()
    tab = {c: np.array([r[i] for r in rows]) for i, c in enumerate(cols)} if rows else {c: np.array([]) for c in cols}
    has = np.array([s is not None for s in stamps], bool)
    st = np.stack([s for s in stamps if s is not None]) if has.any() else np.zeros((0, 3, 21, 21), np.float16)
    meta.update(seconds=round(time.time() - t0, 1), to_jy=to_jy, pixarea_sr=pixarea_sr)
    np.savez_compressed(f'{out}/{tile}.npz', **tab, has_stamp=has, stamps=st, psf=P,
                        truth=np.array([t[1:4] for t in truth]) if truth else np.zeros((0, 3)),
                        truth_plan=np.array([t[0] for t in truth]))
    json.dump(meta, open(f'{out}/{tile}.json', 'w'), indent=1)
    print(f'{tile}: {len(rows)} detections, {has.sum()} stamps, PSF from {npsf} stars, {meta["seconds"]} s')


if __name__ == '__main__':
    main()
