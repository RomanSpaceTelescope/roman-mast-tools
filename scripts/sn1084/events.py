#!/usr/bin/env python
"""Stage C of the 1084 transient search: detections -> candidates -> light curves.

  1. read <root>/diff/detect/*.npz (all tiles, all epochs)
  2. per-detection artefact cuts ("clean"):
        nexp >= 2              (>= 2 exposures in that epoch: no lone cosmic ray / hot pixel)
        mask_frac <= 0.05      (not on a mask / chip-gap edge)
        dipole <= 0.4          (not a +/- pair = mis-registration or PSF mismatch)
        0.6 <= size/size_psf <= 1.6   (PSF-like: not a sharp pixel, not a diffuse sky residual)
        ref_over_diff <= 5     (not a few-% residual of a much brighter reference source)
  3. cluster clean positive detections with SNR >= --snr-min across epochs (2.5 px = 0.27")
  4. forced PSF photometry at each cluster position in EVERY epoch image (host light cancels
     in the difference to a baseline built from the epochs where nothing was detected)
  5. classify: transient (no compact source under it in the reference), variable_point
     (on a compact reference source = star or AGN nucleus), single_epoch (one epoch only)

Writes <root>/events/{detections_clean.csv, candidates.csv, lightcurves.csv, stamps.npz, summary.json}.
"""
import argparse, glob, json, os, re
import sys
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
from scipy import ndimage

ROOT = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/transients'
AB0 = 3631.0
# shape cuts, calibrated on injected fakes vs blank-sky real detections (calib_shape.py, note §5):
# keep 96 % of fakes, reject 89 % of blank-reference positives (diffraction spikes, trails, pixel hits)
ELONG_MAX, SHARP_MIN, SHARP_MAX = 1.5, 0.18, 0.38


def load_detections(d, snr_keep=6.0):
    """All tiles' detections.  Shape numbers (shape.py) are computed here from each tile's stamps;
    only stamps of positive SNR >= snr_keep rows are kept (the candidate seeds), so memory stays small
    (job 61918 kept all 2.5e6 stamps x 3 x 21 x 21 and was OOM-killed at 48 GB)."""
    from shape import shape
    tabs, stamps, psfs, metas = [], [], {}, {}
    nst = 0
    for f in sorted(glob.glob(f'{d}/x??y??.npz')):
        tile = os.path.basename(f)[:6]
        z = np.load(f); z = {k: z[k] for k in z.files}      # NpzFile re-decompresses on every access
        if 'snr' not in z or len(z['snr']) == 0:
            continue
        n = len(z['snr'])
        t = {k: z[k] for k in z if k not in ('stamps', 'has_stamp', 'psf', 'truth', 'truth_plan')}
        t['tile'] = np.array([tile] * n)
        si = np.full(n, -1); si[z['has_stamp']] = np.arange(z['has_stamp'].sum())
        el, sh = np.full(n, np.nan), np.full(n, np.nan)
        for i in np.nonzero((si >= 0) & (np.abs(z['snr']) >= 4.5))[0]:
            el[i], sh[i] = shape(z['stamps'][si[i]][2].astype(float) * np.sign(z['snr'][i]))
        t['elong'], t['sharp'] = el, sh
        keep = (si >= 0) & (z['snr'] >= snr_keep)
        idx = np.full(n, -1); idx[keep] = np.arange(keep.sum()) + nst; nst += keep.sum()
        t['stamp_idx'] = idx
        stamps.append(z['stamps'][si[keep]]); psfs[tile] = z['psf']
        metas[tile] = json.load(open(f[:-4] + '.json'))
        tabs.append(t)
    T = {k: np.concatenate([t[k] for t in tabs]) for k in tabs[0]}
    T['plan'] = np.array([str(p).zfill(2) for p in T['plan']])
    return T, np.concatenate(stamps), psfs, metas


def clean_mask(T, size_psf):
    return ((T['nexp'] >= 2) & (T['mask_frac'] <= 0.05) & (T['dipole'] <= 0.4)
            & (T['size'] >= 0.6 * size_psf) & (T['size'] <= 1.6 * size_psf) & (T['ref_over_diff'] <= 5)
            & (T['elong'] <= ELONG_MAX) & (T['sharp'] >= SHARP_MIN) & (T['sharp'] <= SHARP_MAX))


def clusters(x, y, r):
    tree = cKDTree(np.c_[x, y])
    pairs = np.array(list(tree.query_pairs(r)))
    lab = np.arange(len(x))
    if len(pairs):
        from scipy.sparse import coo_matrix
        from scipy.sparse.csgraph import connected_components
        g = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(len(x), len(x)))
        _, lab = connected_components(g, directed=False)
    return lab


def epoch_tile_paths(root):
    out = {}
    for d in sorted(glob.glob(f'{root}/epochs/plan*/filter_*_n*/tiles')):
        plan = re.search(r'plan(\d+)', d).group(1)
        out[plan] = {re.search(r'_(x\d\dy\d\d)\.fits$', f).group(1): f for f in glob.glob(f'{d}/*_x??y??.fits')}
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--root', default=ROOT)
    ap.add_argument('--snr-min', type=float, default=5.0)
    ap.add_argument('--snr-cand', type=float, default=6.0, help='peak SNR needed for a candidate')
    ap.add_argument('--radius', type=float, default=2.5, help='cluster radius, px')
    ap.add_argument('--size-psf', type=float, default=None, help='PSF second moment (px); default: from injections')
    ap.add_argument('--crowd-r', type=float, default=64.0, help='same-epoch neighbour radius, px')
    ap.add_argument('--crowd-max', type=int, default=3, help='reject if >= this many same-epoch clean neighbours')
    a = ap.parse_args()
    out = f'{a.root}/events'; os.makedirs(out, exist_ok=True)

    T, ST, psfs, metas = load_detections(f'{a.root}/diff/detect', a.snr_cand)
    mjd = {}
    for m in metas.values():
        for p, e in m['epochs'].items():
            mjd[p.zfill(2)] = e['mjd']
    plans = sorted(mjd)
    to_jy = next(iter(metas.values()))['to_jy']

    size_psf = a.size_psf
    if size_psf is None:      # second moment of recovered injected sources at high SNR
        sz = []
        for f in glob.glob(f'{a.root}/diff/inject/x??y??.npz'):
            z = np.load(f)
            if len(z['truth']) and len(z['snr']):
                tr = cKDTree(z['truth'][:, :2]); d, _ = tr.query(np.c_[z['x'], z['y']])
                sz.append(z['size'][(d < 1.5) & (z['snr'] > 10)])
        size_psf = float(np.median(np.concatenate(sz))) if sz and len(np.concatenate(sz)) > 20 else 1.2
    print(f'{len(T["snr"])} detections, size_psf = {size_psf:.2f} px')

    clean = clean_mask(T, size_psf)
    # same-epoch crowding: artefacts (footprint edges, ghost rings, spikes that survive the shape cut)
    # come in hundreds along a structure; random clean detections have ~0.2 neighbours within 64 px
    T['n_near'] = np.zeros(len(T['snr']), int)
    base = clean & (np.abs(T['snr']) >= a.snr_min)
    for p in np.unique(T['plan']):
        ii = np.nonzero(base & (T['plan'] == p))[0]
        if len(ii):
            tr = cKDTree(np.c_[T['x'][ii], T['y'][ii]])
            T['n_near'][ii] = np.array([len(q) - 1 for q in tr.query_ball_point(np.c_[T['x'][ii], T['y'][ii]], a.crowd_r)])
    crowd_ok = T['n_near'] < a.crowd_max
    clean = clean & crowd_ok
    pos = clean & (T['snr'] >= a.snr_min)
    neg = clean & (T['snr'] <= -a.snr_min)
    summ = {'n_det': int(len(T['snr'])), 'n_clean_pos': int(pos.sum()), 'n_clean_neg': int(neg.sum()),
            'size_psf': size_psf, 'plans': plans, 'mjd': mjd,
            'cuts': {k: int((~v).sum()) for k, v in {
                'nexp<2': T['nexp'] >= 2, 'mask': T['mask_frac'] <= 0.05, 'dipole': T['dipole'] <= 0.4,
                'size': (T['size'] >= 0.6 * size_psf) & (T['size'] <= 1.6 * size_psf),
                'bright_ref': T['ref_over_diff'] <= 5, 'elong': T['elong'] <= ELONG_MAX,
                'sharp': (T['sharp'] >= SHARP_MIN) & (T['sharp'] <= SHARP_MAX), 'crowd': crowd_ok}.items()}}
    # false-alarm check: clean negatives above a threshold estimate the false positives above it
    summ['pos_neg_by_snr'] = {str(t): [int((clean & (T['snr'] >= t)).sum()), int((clean & (T['snr'] <= -t)).sum())]
                              for t in (6, 8, 10, 15, 20, 30, 50)}
    keep = np.abs(T['snr']) >= 4.5
    import csv
    cols = [c for c in T if c not in ('stamp_idx',)]
    with open(f'{out}/detections_clean.csv', 'w', newline='') as fh:
        w = csv.writer(fh); w.writerow(cols + ['clean'])
        for i in np.nonzero(keep & (np.abs(T['snr']) >= a.snr_min))[0]:
            w.writerow([T[c][i] for c in cols] + [int(clean[i])])

    # --- clusters of clean positive detections
    ip = np.nonzero(pos)[0]
    lab = clusters(T['x'][ip], T['y'][ip], a.radius)
    tree_all = cKDTree(np.c_[T['x'], T['y']])
    cands = []
    for L in np.unique(lab):
        mem = ip[lab == L]
        best = mem[np.argmax(T['snr'][mem])]
        if T['snr'][best] < a.snr_cand:
            continue
        near = tree_all.query_ball_point([T['x'][best], T['y'][best]], a.radius)
        near = np.array(near)
        ep_pos = sorted(set(T['plan'][near][T['snr'][near] >= 4.5]))
        ep_neg = sorted(set(T['plan'][near][T['snr'][near] <= -4.5]))
        cands.append(dict(cid=len(cands), tile=T['tile'][best], x=float(T['x'][best]), y=float(T['y'][best]),
                          ra=float(T['ra'][best]), dec=float(T['dec'][best]), peak_plan=T['plan'][best],
                          peak_snr=float(T['snr'][best]), peak_mag=float(T['mag'][best]),
                          n_pos_epochs=len(ep_pos), pos_epochs='+'.join(ep_pos), n_neg_epochs=len(ep_neg),
                          neg_epochs='+'.join(ep_neg), ref_snr=float(T['ref_snr'][best]),
                          ref_peak_off=float(T['ref_peak_off'][best]), size=float(T['size'][best]),
                          dipole=float(T['dipole'][best]), elong=float(T['elong'][best]),
                          sharp=float(T['sharp'][best]), stamp_idx=int(T['stamp_idx'][best])))
    print(f'{len(cands)} candidates')

    # --- forced light curves from the epoch tiles
    paths = epoch_tile_paths(a.root)
    lcs, cuts = [], {}
    by_tile = {}
    for c in cands:
        by_tile.setdefault(c['tile'], []).append(c)
    yy, xx = np.mgrid[-15:16, -15:16]; rr = np.hypot(xx, yy); ann = (rr >= 8) & (rr <= 14)
    for tile, cs in by_tile.items():
        P = psfs[tile]; h = P.shape[0] // 2
        X0, Y0 = int(tile[1:3]) * 4096, int(tile[4:6]) * 4096
        for p in plans:
            if tile not in paths.get(p, {}):
                continue
            with fits.open(paths[p][tile], memmap=True) as hd:
                S, E, N = hd[0].data, hd['ERR'].data, hd['NEXP'].data
                for c in cs:
                    lx, ly = c['x'] - X0, c['y'] - Y0
                    ix, iy = int(round(lx)), int(round(ly))
                    if not (15 <= ix < 4096 - 15 and 15 <= iy < 4096 - 15):
                        continue
                    s = np.array(S[iy - 15:iy + 16, ix - 15:ix + 16], float)
                    e = np.array(E[iy - 15:iy + 16, ix - 15:ix + 16], float)
                    n = int(N[iy, ix])
                    if n == 0 or not np.isfinite(s[15 - h:16 + h, 15 - h:16 + h]).all():
                        continue
                    sky = np.nanmedian(s[ann])
                    Ps = ndimage.shift(P, (ly - iy, lx - ix), order=3)
                    cut = s[15 - h:16 + h, 15 - h:16 + h] - sky
                    ec = e[15 - h:16 + h, 15 - h:16 + h]
                    wgt = Ps / ec ** 2
                    f = (cut * wgt).sum() / (Ps * wgt).sum()
                    ef = 1 / np.sqrt((Ps * wgt).sum())
                    lcs.append(dict(cid=c['cid'], plan=p, mjd=mjd[p], nexp=n, flux=f, flux_err=ef))
                    cuts[(c['cid'], p)] = (s - sky, e)
    # baseline = inverse-variance mean of the epochs with no positive detection
    import pandas as pd
    lc = pd.DataFrame(lcs); cd = pd.DataFrame(cands)
    cls, dmax = [], []
    for c in cands:
        l = lc[lc.cid == c['cid']]
        quiet = l[~l.plan.isin(c['pos_epochs'].split('+'))]
        if len(quiet) == 0:
            quiet = l
        for _ in range(5):   # drop quiet epochs > 3 sigma above the baseline (undetected tail of the event)
            wq = 1 / quiet.flux_err ** 2
            base = (quiet.flux * wq).sum() / wq.sum(); eb = 1 / np.sqrt(wq.sum())
            hi = (quiet.flux - base) / np.hypot(quiet.flux_err, eb) > 3
            if not hi.any() or hi.all():
                break
            quiet = quiet[~hi]
        idx = lc.cid == c['cid']
        lc.loc[idx, 'dflux'] = lc.loc[idx, 'flux'] - base
        lc.loc[idx, 'dflux_err'] = np.hypot(lc.loc[idx, 'flux_err'], eb)
        l = lc[idx]
        sig = l.dflux / l.dflux_err
        dmax.append(float(sig.max()) if len(sig) else np.nan)
        # what is under the event when it is OFF: inverse-variance mean of the quiet-epoch cutouts
        qs = [cuts[(c['cid'], p)] for p in quiet.plan if (c['cid'], p) in cuts]
        q_snr, q_off = np.nan, np.nan
        if qs:
            wq2 = sum(1 / e ** 2 for _, e in qs); img = sum(s / e ** 2 for s, e in qs) / wq2
            q_snr = float(base / eb)
            sub = img[11:20, 11:20]; py, px = np.unravel_index(np.nanargmax(sub), sub.shape)
            fx, fy = c['x'] - round(c['x']), c['y'] - round(c['y'])
            q_off = float(np.hypot(py - 4 - fy, px - 4 - fx))
        c['quiet_snr'], c['quiet_peak_off'] = q_snr, q_off
        cd.loc[cd.cid == c['cid'], ['quiet_snr', 'quiet_peak_off']] = q_snr, q_off
        compact_host = (q_snr > 20) and (q_off <= 1.0)
        if c['n_pos_epochs'] <= 1 and (sig >= 3).sum() <= 1:
            k = 'single_epoch'
        elif compact_host:
            k = 'variable_point'
        else:
            k = 'transient'
        cls.append(k)
    if len(cd):
        cd['lc_max_sig'] = dmax; cd['class'] = cls
        cd = cd.sort_values(['class', 'peak_snr'], ascending=[True, False])
    lc['dmag_ab'] = -2.5 * np.log10(np.clip(lc.get('dflux', np.nan), 1e-30, None) * to_jy / AB0)
    cd.to_csv(f'{out}/candidates.csv', index=False)
    lc.to_csv(f'{out}/lightcurves.csv', index=False)
    sel = [c['stamp_idx'] for c in cands]
    np.savez_compressed(f'{out}/stamps.npz', cid=np.array([c['cid'] for c in cands]),
                        stamps=ST[np.clip(sel, 0, None)] if len(sel) else ST[:0])
    summ['n_candidates'] = len(cd)
    summ['by_class'] = cd['class'].value_counts().to_dict() if len(cd) else {}
    json.dump(summ, open(f'{out}/summary.json', 'w'), indent=1)
    print(json.dumps(summ, indent=1))


if __name__ == '__main__':
    main()
