# Master list of one SCA from its observation-4 native stack (stack.sbatch; 72 exposures on REF's own pixels,
# so stack px = reference native px). Standard detection instead of SCA02's CrowdPhot-on-drizzle (density
# is far lower off SCA02):
#   1. sky = 20th percentile per 128-px block, median-filtered, bilinear (tile.py)
#   2. saturated stars = NEXP holes (NEXP < 0.5 x local; the stack drops saturated pixels) with wing flux
#      > SAT_MIN and the 3-6 px light centred on them: flux = median of data/model over the bright 25 % of the
#      4-15 px ring (tile.py recipe in native px), subtracted with the native PSF (±40 px); NEXP depressions
#      (< 0.9 x local, + 2 px) masked
#   3. detection: matched filter (5x5 PSF core), S/N > M13_NSIG (5), 3x3 local maxima; PSF fit (photutils,
#      native PSF, 5x5, grouped within 3 px); then one more pass on the residual
#   4. fitted sources whose 3x3 core has NEXP < 0.5 x local (partly saturated) -> saturated, wing flux as in 2
#   5. spikes/halo ghosts: empirical outer template T (median of data/flux over isolated bright stars,
#      ±R_T px, spikes included, per SCA), then every source's contamination C_i = sum over brighter stars of
#      F_k T(r_ik) at its position vs its own peak P_i = F_i x PSF peak: dropped if P_i < f C_i (f = 1 pass 1,
#      3 pass 2 = PSF-mismatch residuals), flagged near_bright (-> near_saturated, i.e. not clean) if
#      P_i < M13_NEAR_F C_i (3; 10 flagged most isolated faint stars).  `python master.py reflag` redoes 6 only. Saturated stars' near_saturated radius as merge.py (halo > M13_MASK_T DN/s per native px).
#   6. flux_nat > M13_FMIN (1 DN/s), iso (no neighbour > 0.3x within 2 px), id
# Writes scaNN/master.csv + master.json, outer_template.npy, and with M13_PNG=1 check PNGs.
import os, sys, json, time, glob
from pathlib import Path
import numpy as np
from astropy.io import fits
from astropy.table import Table, vstack
from scipy import ndimage
from scipy.spatial import cKDTree
from photutils.psf import ImagePSF, PSFPhotometry, SourceGrouper
import warnings; warnings.filterwarnings('ignore', module='photutils'); warnings.filterwarnings('ignore', category=RuntimeWarning)
sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C

NSIG = float(os.environ.get('M13_NSIG', 5))
FMIN = float(os.environ.get('M13_FMIN', 1.0))
SAT_MIN = 3000.0
MASK_T = float(os.environ.get('M13_MASK_T', 80.0))
NEAR_F = float(os.environ.get('M13_NEAR_F', 3.0))      # near_bright if own peak < NEAR_F x contamination
ALPHA, FLOOR = 0.01, 0.05
R_T = 80                                     # outer template half-size, native px
GROUP_MAX = int(os.environ.get('M13_GROUP_MAX', 20))   # pass-2 new peaks in larger SourceGrouper chains are dropped
R_F = int(os.environ.get('M13_RFAR', 250))   # far (saturated-star spike) template half-size, native px
HS = 20                                      # saturated-star wing window half-size


def stack_file():
    fs = glob.glob(str(C.S / 'stack' / '*' / f'sca_{C.SCA:02d}.fits'))
    if len(fs) != 1:
        sys.exit(f'expected one stack sca_{C.SCA:02d}.fits under {C.S / "stack"}, found {fs}')
    return Path(fs[0])


def block_up(a, b, func):
    ny, nx = -(-a.shape[0] // b), -(-a.shape[1] // b)
    p = np.full((ny * b, nx * b), np.nan); p[:a.shape[0], :a.shape[1]] = a
    blk = func(p.reshape(ny, b, nx, b).transpose(0, 2, 1, 3).reshape(ny, nx, -1))
    return np.where(np.isfinite(blk), blk, np.nanmedian(blk))


def detect(img, err, bad, kern):
    k = kern / kern.sum()
    num = ndimage.convolve(np.where(bad, 0, img), k, mode='constant')
    den = np.sqrt(ndimage.convolve(np.where(bad, 0, err**2), k**2, mode='constant'))
    snr = np.where(den > 0, num / np.where(den > 0, den, 1), 0)
    peak = (snr == ndimage.maximum_filter(snr, 3)) & (snr > NSIG) & ~bad
    y, x = np.nonzero(peak)
    return x.astype(float), y.astype(float)


def fit(img, err, bad, psf, x, y, flux0):
    gs = np.bincount(SourceGrouper(min_separation=3)(x, y))
    print(f'fit: {len(x)} sources, {len(gs) - 1} groups, largest {gs.max()}', flush=True)
    phot = PSFPhotometry(psf, fit_shape=(5, 5), aperture_radius=2, grouper=SourceGrouper(min_separation=3),
                         xy_bounds=(1.0, 1.0))
    res = phot(np.where(bad, 0, img), error=np.where(bad, 1e10, err), mask=bad,
               init_params=Table({'x': x, 'y': y, 'flux': np.clip(flux0, 1, None)}))
    return res, img - phot.make_model_image(img.shape, psf_shape=(41, 41))


def wing_flux(work, msk, psf, x, y):
    """tile.py: median of data / unit model over the bright 25 % of the 4-15 px ring outside the mask."""
    i, j = int(round(y)), int(round(x))
    if i < HS or j < HS or i > work.shape[0] - HS - 1 or j > work.shape[1] - HS - 1:
        return np.nan, np.nan
    sl = np.s_[i - HS:i + HS + 1, j - HS:j + HS + 1]
    gy, gx = np.mgrid[sl]
    unit = psf.evaluate(gx, gy, flux=1.0, x_0=x, y_0=y)
    rr = np.hypot(gx - x, gy - y)
    ring = (rr > 4) & (rr < 15)
    use = ~msk[sl] & ring & (unit > np.percentile(unit[ring], 75))
    if use.sum() < 30:
        return np.nan, np.nan
    q = work[sl][use] / unit[use]
    f = float(np.median(q))
    return f, float(1.4826 * np.median(np.abs(q - f)) / np.sqrt(use.sum()))


def flags(m, psf_arr):
    """6. near_saturated (saturated halo radius | near_bright), iso, snr, local columns, id."""
    c = psf_arr.shape[0] // 2
    fl = np.asarray(m['flux_nat'], float); xs, ys = np.asarray(m['x_nat']), np.asarray(m['y_nat'])
    tr = cKDTree(np.c_[xs, ys])
    t = (np.arange(psf_arr.shape[0]) - c) / C.UPN
    rr = np.hypot(*np.meshgrid(t, t))
    rb = np.arange(0, C.HN + 1)
    prof = np.array([psf_arr[(rr >= r) & (rr < r + 1)].mean() for r in rb])     # per native px, unit flux
    near = np.zeros(len(m), bool)
    for i in np.flatnonzero(m['saturated']):
        hit = prof * fl[i] > MASK_T
        R = rb[np.flatnonzero(hit)[-1]] + 1 if hit.any() else 0
        near[tr.query_ball_point((xs[i], ys[i]), R)] = True
    m['near_saturated'] = (near | m['near_bright']) & ~m['saturated']
    m['iso'] = [not any(fl[j] > 0.3 * fl[i] for j in nb if j != i)
                for i, nb in enumerate(tr.query_ball_point(np.c_[xs, ys], 2.0))]
    m['snr'] = fl / m['flux_err']
    m['tile'] = C.tile_of(xs, ys)
    m.sort(['y_nat', 'x_nat'])
    m['id'] = np.arange(len(m))
    return m


def main():
    t0 = time.time()
    f = stack_file()
    with fits.open(f) as h:
        data = np.array(h[0].data, np.float64)
        err = np.array(h['ERR'].data, np.float64); nexp = np.array(h['NEXP'].data, float)
        dq = np.array(h['DQ'].data)
    bad = (dq > 0) | (nexp == 0) | ~np.isfinite(data) | ~np.isfinite(err) | (err <= 0)
    print(f'{C.DET}: {f}, bad {bad.mean():.3e}, nexp median {np.median(nexp[nexp > 0]):.0f}', flush=True)
    sky = ndimage.zoom(ndimage.median_filter(block_up(np.where(bad, np.nan, data), 128,
                                                      lambda v: np.nanpercentile(v, 20, axis=-1)), 3),
                       128, order=1)[:data.shape[0], :data.shape[1]]
    psf_arr = C.native_psf()
    psf = ImagePSF(psf_arr, oversampling=C.UPN)
    c = psf_arr.shape[0] // 2
    peak_frac = psf_arr.max() / C.UPN**2 * 0.9          # peak pixel fraction (pixel-integrated, mean phase)
    lb = block_up(np.where(nexp > 0, nexp, np.nan), 8, lambda v: np.nanmedian(v, axis=-1))
    loc = ndimage.zoom(ndimage.median_filter(lb, 9), 8, order=1)[:data.shape[0], :data.shape[1]]
    rel = nexp / np.maximum(loc, 1)
    work = np.where(bad, 0, data - sky)
    msk9 = ndimage.binary_dilation(rel < 0.9, iterations=2) | bad
    lab9, _ = ndimage.label(rel < 0.9)

    def subtract(x, y, fl):
        i, j, H = int(round(y)), int(round(x)), C.HN
        sl2 = np.s_[max(i - H, 0):min(i + H + 1, 4088), max(j - H, 0):min(j + H + 1, 4088)]
        gy, gx = np.mgrid[sl2]
        work[sl2] -= psf.evaluate(gx, gy, flux=fl, x_0=x, y_0=y)

    # 2. saturated stars from NEXP holes
    lab, nlab = ndimage.label((rel < 0.5) & (loc > 0.5))
    sz = np.bincount(lab.ravel())[1:]
    com = np.array(ndimage.center_of_mass(np.ones_like(lab), lab, range(1, nlab + 1))).reshape(-1, 2)
    dyw, dxw = np.mgrid[-6:7, -6:7]; rw = np.hypot(dxw, dyw)
    sat_rows, accepted, n_rej = [], [], 0
    for q in np.argsort(-sz):
        if sz[q] < 2:
            continue
        yq, xq = com[q]
        i, j = int(round(yq)), int(round(xq))
        if not (6 <= i < 4082 and 6 <= j < 4082):
            continue
        win = work[i - 6:i + 7, j - 6:j + 7]
        ring = (rw >= 3) & (rw < 6) & ~msk9[i - 6:i + 7, j - 6:j + 7]
        wv = np.clip(win[ring], 0, None)
        if wv.sum() <= 0 or np.hypot((wv * dxw[ring]).sum() / wv.sum(), (wv * dyw[ring]).sum() / wv.sum()) > 1.5:
            n_rej += 1; continue
        fl, fe = wing_flux(work, msk9, psf, xq, yq)
        if not fl > SAT_MIN:
            n_rej += 1; continue
        accepted.append(lab9[i, j]); subtract(xq, yq, fl); sat_rows.append((xq, yq, fl, fe))
    print(f'{len(sat_rows)} saturated stars from NEXP holes, {n_rej} holes rejected ({time.time() - t0:.0f} s)', flush=True)
    bad_fit = bad | ndimage.binary_dilation(np.isin(lab9, [a for a in accepted if a > 0]), iterations=2)
    # 3. detection + PSF fit, two passes
    err_fit = np.sqrt(err**2 + (ALPHA * np.clip(work, 0, None))**2 + FLOOR**2)
    kern = psf_arr[c - 2 * C.UPN:c + 2 * C.UPN + 1:C.UPN, c - 2 * C.UPN:c + 2 * C.UPN + 1:C.UPN]
    x, y = detect(work, err_fit, bad_fit, kern)
    res, resid = fit(work, err_fit, bad_fit, psf, x, y, work[y.astype(int), x.astype(int)] / peak_frac)
    n1 = len(res)
    print(f'pass 1: {n1} fitted ({time.time() - t0:.0f} s)', flush=True)
    x2, y2 = detect(resid, err_fit, bad_fit, kern)
    d, _ = cKDTree(np.c_[res['x_fit'], res['y_fit']]).query(np.c_[x2, y2])
    x2, y2 = x2[d > 1.5], y2[d > 1.5]
    gid = SourceGrouper(min_separation=3)(np.r_[res['x_fit'], x2], np.r_[res['y_fit'], y2])
    gsz = np.bincount(gid)[gid][n1:]
    print(f'pass 2 group cap {GROUP_MAX}: dropped {(gsz > GROUP_MAX).sum()} of {len(x2)} new peaks in chains', flush=True)
    x2, y2 = x2[gsz <= GROUP_MAX], y2[gsz <= GROUP_MAX]
    res, resid = fit(work, err_fit, bad_fit, psf, np.r_[res['x_fit'], x2], np.r_[res['y_fit'], y2],
                     np.r_[res['flux_fit'], resid[y2.astype(int), x2.astype(int)] / peak_frac])
    print(f'pass 2: {len(x2)} new peaks, {len(res)} fitted ({time.time() - t0:.0f} s)', flush=True)
    m = Table({'x_nat': np.asarray(res['x_fit'], float), 'y_nat': np.asarray(res['y_fit'], float),
               'flux_nat': np.asarray(res['flux_fit'], float), 'flux_err': np.asarray(res['flux_err'], float),
               'qfit': np.asarray(res['qfit'], float), 'flags': np.asarray(res['flags'], int),
               'pass_number': np.r_[np.ones(n1, int), np.full(len(x2), 2)]})
    m['saturated'] = False
    # 4. partly saturated fitted sources -> wing flux
    ix = np.clip(np.round(m['x_nat']).astype(int), 1, 4086); iy = np.clip(np.round(m['y_nat']).astype(int), 1, 4086)
    core_rel = np.min([rel[iy + a, ix + b] for a in (-1, 0, 1) for b in (-1, 0, 1)], 0)
    n_part = 0
    for k in np.flatnonzero(core_rel < 0.5):
        fl, fe = wing_flux(work, msk9, psf, m['x_nat'][k], m['y_nat'][k])
        if fl > SAT_MIN:
            m['flux_nat'][k], m['flux_err'][k], m['saturated'][k] = fl, fe, True; n_part += 1
    if sat_rows:
        sr = np.array(sat_rows)
        dd, _ = cKDTree(sr[:, :2]).query(np.c_[m['x_nat'], m['y_nat']])
        m = m[dd > 2]                                   # fitted residuals on a subtracted saturated core
        m = vstack([m, Table({'x_nat': sr[:, 0], 'y_nat': sr[:, 1], 'flux_nat': sr[:, 2], 'flux_err': sr[:, 3],
                              'qfit': np.full(len(sr), np.nan), 'flags': np.zeros(len(sr), int),
                              'pass_number': np.zeros(len(sr), int), 'saturated': np.ones(len(sr), bool)})])
    # duplicates (two fits on one star): keep the brighter within 1 px
    pairs = cKDTree(np.c_[m['x_nat'], m['y_nat']]).query_pairs(1.0, output_type='ndarray')
    if len(pairs):
        m.remove_rows(np.unique(np.where(m['flux_nat'][pairs[:, 0]] < m['flux_nat'][pairs[:, 1]], pairs[:, 0], pairs[:, 1])))
    m = m[np.isfinite(m['flux_nat']) & (m['flux_nat'] > FMIN)]
    print(f'{n_part} partly saturated fitted stars, {len(m)} sources before the spike/halo veto', flush=True)
    # 5. empirical outer template
    fl = np.asarray(m['flux_nat'], float); xs, ys = np.asarray(m['x_nat']), np.asarray(m['y_nat'])
    tr = cKDTree(np.c_[xs, ys])
    for fmin_t in (3000, 1000):                         # sparse SCAs have < 10 isolated stars above 3000 DN/s
        brt = np.flatnonzero(~m['saturated'] & (fl > fmin_t) & (fl < 50000) & (xs > R_T) & (xs < 4087 - R_T)
                             & (ys > R_T) & (ys < 4087 - R_T))
        brt = [k for k in brt if not any(fl[j] > 0.3 * fl[k] for j in tr.query_ball_point((xs[k], ys[k]), 40) if j != k)]
        if len(brt) >= 10:
            break
    full = np.where(bad, np.nan, data - sky)
    cut = []
    for k in sorted(brt, key=lambda k: -fl[k])[:200]:
        i, j = int(round(ys[k])), int(round(xs[k]))
        cut.append(full[i - R_T:i + R_T + 1, j - R_T:j + R_T + 1] / fl[k])
    T = np.nanmedian(np.array(cut), 0) if len(cut) >= 5 else None
    if T is not None:
        T = np.where(np.isfinite(T), np.clip(T, 0, None), 0)
        yy, xx = np.mgrid[-R_T:R_T + 1, -R_T:R_T + 1]
        T[np.hypot(xx, yy) < 3] = 0                     # the fit handles companions inside 3 px
        np.save(C.S / 'outer_template.npy', T.astype(np.float32))
    print(f'outer template from {len(cut)} stars > {fmin_t} DN/s ({time.time() - t0:.0f} s)', flush=True)
    # far template for saturated stars: their spikes run beyond R_T; kept only where above the noise
    TF = None
    sat = np.flatnonzero(m['saturated'] & (fl > SAT_MIN))
    if T is not None and len(sat) >= 5:
        fp = np.pad(full, R_F, constant_values=np.nan)
        cutf = [fp[int(round(ys[k])):int(round(ys[k])) + 2 * R_F + 1, int(round(xs[k])):int(round(xs[k])) + 2 * R_F + 1] / fl[k]
                for k in sat]
        TF = np.nanmedian(np.array(cutf), 0)
        TF = np.where(np.isfinite(TF), TF, 0)
        yy, xx = np.mgrid[-R_F:R_F + 1, -R_F:R_F + 1]
        out = np.hypot(xx, yy) > R_T
        med = np.median(TF[out]); sig = 1.4826 * np.median(np.abs(TF[out] - med))
        TF = np.where(TF > med + 3 * sig, TF, 0)
        TF[R_F - R_T:R_F + R_T + 1, R_F - R_T:R_F + R_T + 1] = T
        np.save(C.S / 'outer_template_far.npy', TF.astype(np.float32))
    print(f'far template from {len(sat) if TF is not None else 0} saturated stars ({time.time() - t0:.0f} s)', flush=True)
    # contamination by brighter stars (saturated ones included)
    Cn = np.zeros(len(m))
    if T is not None:
        for k in np.flatnonzero(fl > 300):
            Tk, R = (TF, R_F) if (TF is not None and m['saturated'][k]) else (T, R_T)
            nb = np.array([j for j in tr.query_ball_point((xs[k], ys[k]), R * np.sqrt(2))
                           if fl[j] < fl[k] and abs(xs[j] - xs[k]) <= R and abs(ys[j] - ys[k]) <= R], int)
            if len(nb):
                Cn[nb] += fl[k] * Tk[np.round(ys[nb] - ys[k]).astype(int) + R, np.round(xs[nb] - xs[k]).astype(int) + R]
    P = fl * peak_frac
    f_drop = np.where(m['pass_number'] == 2, 3.0, 1.0)
    drop = ~m['saturated'] & (P < f_drop * Cn)
    m['near_bright'] = ~m['saturated'] & (P < NEAR_F * Cn)
    m['contam'] = Cn
    m = m[~drop]
    print(f'spike/halo veto: dropped {drop.sum()} (pass 2: {(drop & (f_drop == 3)).sum()}), '
          f'{m["near_bright"].sum()} near_bright left', flush=True)
    m['local_nexp'] = loc[np.clip(np.round(m['y_nat']).astype(int), 0, 4087), np.clip(np.round(m['x_nat']).astype(int), 0, 4087)]
    m = flags(m, psf_arr)
    m.write(C.S / 'master.csv', overwrite=True)
    fl = np.asarray(m['flux_nat'], float)
    clean = ~m['saturated'] & ~m['near_saturated']
    info = dict(n=len(m), saturated=int(m['saturated'].sum()), saturated_partly=n_part,
                near_saturated=int(m['near_saturated'].sum()), near_bright=int(m['near_bright'].sum()),
                dropped_spike_halo=int(drop.sum()), clean_iso_200_5000=int((clean & m['iso'] & (fl > 200) & (fl < 5000)).sum()),
                clean_30_5000=int((clean & (fl > 30) & (fl < 5000)).sum()),
                n_pass2=int((m['pass_number'] == 2).sum()), holes_rejected=n_rej, template_stars=len(cut), stack=str(f),
                resid_mad=float(1.4826 * np.nanmedian(np.abs((resid / err_fit)[~bad_fit]))), seconds=time.time() - t0)
    json.dump(info, open(C.S / 'master.json', 'w'), indent=1)
    print(info, flush=True)
    if os.environ.get('M13_PNG') == '1':
        import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
        dens = np.histogram2d(m['y_nat'], m['x_nat'], bins=16, range=[[0, 4088], [0, 4088]])[0]
        oy, ox = np.unravel_index(np.argmax(dens), dens.shape)
        b0 = np.argmax(np.where(m['saturated'], 0, fl))
        for tag, (x0, y0, w) in (('dense', (ox * 256 + 128 - 150, oy * 256 + 128 - 150, 300)),
                                 ('centre', (1894, 1894, 300)),
                                 ('bright', (int(m['x_nat'][b0]) - 150, int(m['y_nat'][b0]) - 150, 300)),
                                 ('sca', (0, 0, 4088))):
            x0, y0 = int(np.clip(x0, 0, 4088 - w)), int(np.clip(y0, 0, 4088 - w))
            sl = np.s_[y0:y0 + w, x0:x0 + w]
            fig, ax = plt.subplots(1, 2, figsize=(15, 7.5))
            lo, hi = np.nanpercentile(data[sl], [5, 99.7])
            ax[0].imshow(np.arcsinh((data[sl] - lo) / 0.5), origin='lower', cmap='gray', vmin=0, vmax=np.arcsinh((hi - lo) / 0.5))
            ax[1].imshow(np.where(bad_fit[sl], np.nan, resid[sl]), origin='lower', cmap='gray', vmin=-2, vmax=2)
            xx, yy = np.asarray(m['x_nat']) - x0, np.asarray(m['y_nat']) - y0   # m is post-veto
            inn = (xx >= 0) & (xx < w) & (yy >= 0) & (yy < w)
            ms = 10 if w <= 600 else 0.3
            for a in ax:
                for sel, col, s in ((inn & clean & (m['pass_number'] == 1), 'r', ms),
                                    (inn & clean & (m['pass_number'] == 2), 'c', ms),
                                    (inn & m['near_saturated'], 'm', ms),
                                    (inn & m['saturated'], 'y', 4 * ms + 20)):
                    a.scatter(xx[sel], yy[sel], s=s, facecolors='none', edgecolors=col, lw=.5)
                a.set_xlim(0, w); a.set_ylim(0, w)
            ax[0].set_title(f'{C.DET} {tag} x0 {x0} y0 {y0}: {inn.sum()} (red/cyan clean pass 1/2, magenta near, yellow sat)')
            ax[1].set_title('residual after PSF fit (before veto), DN/s')
            plt.tight_layout(); fig.savefig(C.S / f'master_{tag}.png', dpi=70); plt.close(fig)


def reflag():
    m = Table.read(C.S / 'master.csv')
    for col in ('saturated',):
        m[col] = np.array([str(v) == 'True' for v in m[col]])
    peak_frac = C.native_psf().max() / C.UPN**2 * 0.9
    m['near_bright'] = ~m['saturated'] & (np.asarray(m['flux_nat']) * peak_frac < NEAR_F * np.asarray(m['contam']))
    m = flags(m, C.native_psf())
    m.write(C.S / 'master.csv', overwrite=True)
    fl = np.asarray(m['flux_nat'], float); clean = ~m['saturated'] & ~m['near_saturated']
    info = json.load(open(C.S / 'master.json'))
    info.update(near_f=NEAR_F, near_saturated=int(m['near_saturated'].sum()), near_bright=int(m['near_bright'].sum()),
                clean_iso_200_5000=int((clean & m['iso'] & (fl > 200) & (fl < 5000)).sum()),
                clean_30_5000=int((clean & (fl > 30) & (fl < 5000)).sum()))
    json.dump(info, open(C.S / 'master.json', 'w'), indent=1)
    print(info)


if __name__ == '__main__':
    reflag() if sys.argv[1:] == ['reflag'] else main()
