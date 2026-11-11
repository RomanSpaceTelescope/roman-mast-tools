"""SCA 18 B (and controls): dark-line mask + empirical optical-band template in the background.
usage: bandfit.py SCA[,SCA] OUT_PREFIX"""
import sys, json, warnings, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.ndimage import median_filter, label, binary_dilation
import roman_grating_spec as gs, roman_psf_grating as g
warnings.simplefilter('ignore')
RUN = 's3-nexus/01028/analysis/grating175_l2/f087_ring_scaang'; SPEC = RUN + '/spec'
J = pd.read_csv(RUN + '/wavecal_joint_v4/wavecal_joint_F087.csv')
read = gs._Reader(None, '/home/mrizzo/grating175/cache_l2')
rows, files, cfg, _ = gs.load_run(RUN, 'F087')
DROP = '0102814018001005001'; BOUT = 25; d = np.arange(-BOUT, BOUT + 1, 1.0)


def dark_mask(images, x0, y0, half=800, hy=110):
    """pixels < 0.85 of a 41-px running median along y in the median of the star frames, long row-like pieces, grown 2 px."""
    X0, X1, Y0, Y1 = int(x0 - half), int(x0 + half), int(y0 - hy), int(y0 + hy)
    R = []
    for img, good in images:
        dd = np.where(good[Y0:Y1, X0:X1] > 0, img[Y0:Y1, X0:X1], np.nan)
        sm = median_filter(np.where(np.isfinite(dd), dd, np.nanmedian(dd)), size=(41, 1), mode='nearest')
        R.append(dd / sm)
    M = np.nanmedian(R, axis=0)
    low = np.nan_to_num(M, nan=1) < 0.85
    lab, n = label(low)
    keep = np.zeros_like(low)
    for i in range(1, n + 1):
        ys, xs = np.nonzero(lab == i)
        if np.ptp(xs) > 30 and np.ptp(ys) < 0.3 * np.ptp(xs):
            keep |= lab == i
    keep = binary_dilation(keep, iterations=2)
    full = np.zeros(images[0][0].shape, bool); full[Y0:Y1, X0:X1] = keep
    return full


def clipped_lstsq(X, y, nsig=3.0, iters=5):
    ok = np.isfinite(y)
    c = None
    for _ in range(iters):
        if ok.sum() < X.shape[1] + 4:
            return None
        c, *_ = np.linalg.lstsq(X[ok], y[ok], rcond=None)
        res = y - X @ c; s = 1.4826 * np.nanmedian(np.abs(res[ok]))
        new = np.isfinite(y) & (np.abs(res) <= nsig * max(s, 1e-12))
        if (new == ok).all():
            break
        ok = new
    return c


def _template(V, r, rr):
    sel = (r >= rr[0]) & (r <= rr[1])
    B = np.nanmedian(V[:, sel], axis=(0, 1))
    out_ = (d <= -21) | (d >= 12)
    B = B - np.polyval(np.polyfit(d[out_ & np.isfinite(B)], B[out_ & np.isfinite(B)], 1), d)
    B[~np.isfinite(B)] = 0
    return B


def extract(images, stars, arm_fit, r, mode, band_r=(380, 445), red_r=(610, 700)):
    a = arm_fit; phi = a['angle']; c = [a['trace_slope'], a['trace_offset_px']]
    P = np.array(a['template']); P /= P.sum(); n = (P.size - 1) // 2
    on = np.abs(d) <= n; Pf = np.zeros_like(d); Pf[on] = P
    V = np.array([gs.sample_trace(img, good, s['y'], s['x'], phi, r, d, c) / s['halo'] for (img, good), s in zip(images, stars)])
    B = None
    if mode in ('band', 'band2'):
        B = _template(V, r, band_r)
    if mode == 'band2':
        B = np.c_[B, _template(V, r, red_r)]
    F = []
    for v in V:
        if mode == 'side':
            side = (np.abs(d) >= 8) & (np.abs(d) <= 12)
            bg = g._running_nanmedian(np.nanmedian(v[:, side], axis=1), 15)[:, None] + 0 * d
        else:
            vs = np.array([g._running_nanmedian(v[:, j], 15) for j in range(d.size)]).T
            X = np.c_[Pf, B, np.ones_like(d), d]
            nb = 1 if B.ndim == 1 else B.shape[1]
            bg = np.full(v.shape, np.nan)
            for i in range(v.shape[0]):
                cc = clipped_lstsq(X, vs[i])
                if cc is not None:
                    bg[i] = X[:, 1:] @ cc[1:]
        w = v - bg; ww = w[:, on]; ok = np.isfinite(ww)
        num = (np.where(ok, ww, 0) * P).sum(1); den = (ok * P ** 2).sum(1); cov = (ok * P).sum(1)
        F.append(np.where(cov >= 0.6, num / np.where(den > 0, den, 1), np.nan))
    return np.array(F), (B if B is None or B.ndim == 1 else B[:, 0])


scas = [int(x) for x in sys.argv[1].split(',')]; outp = sys.argv[2]
fig, axs = plt.subplots(len(scas), 2, figsize=(16, 4 * len(scas)), squeeze=False, gridspec_kw=dict(width_ratios=[3, 1]))
summ = []
for i, sca in enumerate(scas):
    fit = json.load(open(f'{SPEC}/grating_spec_F087_sca{sca:02d}_fit.json'))
    at = tuple(np.mean(np.array(fit['star_xy'], float), axis=0))
    stars = [s for s in gs.pick_stars(rows, files, sca, at, 8.0) if DROP not in s['label'] and s['label'] in fit['labels']]
    images = []
    for s in stars:
        data, dq = read(gs.sca_filename(s['label'], sca))
        good = (np.isfinite(data) & ((dq & cfg.get('bad_bits', g._bad_bits())) == 0)).astype(np.float32)
        images.append((np.where(good > 0, data, 0.0).astype(np.float32), good))
    mask = dark_mask(images, *at)
    print(f'SCA {sca}: dark-line mask {mask.sum()} px', flush=True)
    imm = [(img, np.where(mask, 0, good).astype(np.float32)) for img, good in images]
    jr = J[J.sca == sca].iloc[0]; r = np.arange(200, 734, 1.0)
    prof = {}
    for f in 'AB':
        kf = jr[f'k_{f}']; lam = r / kf
        inb = (lam > jr.lam_blue_um + 0.01) & (lam < jr.lam_red_um - 0.01)
        for nm, ims, mode in (('side (current)', images, 'side'), ('side + mask', imm, 'side'), ('mask + band template', imm, 'band'), ('mask + blue & red templates', imm, 'band2')):
            if f == 'A' and nm != 'side (current)':
                continue
            tr = []; Bs = []
            for arm in (f + '1', f + '2'):
                Fx, B = extract(ims, stars, fit['arms'][arm], r, mode); tr.append(Fx); Bs.append(B)
            tr = np.vstack(tr)
            p = np.nanmedian(tr / np.nanmedian(tr[:, inb], axis=1)[:, None], axis=0)
            prof[(f, nm)] = (lam, p)
            if mode == 'band':
                for arm, B in zip((f + '1', f + '2'), Bs):
                    axs[i, 1].plot(d, B, label=f'{arm} band template')
    lamA, pA = prof[('A', 'side (current)')]
    for (f, nm), (lam, p) in prof.items():
        axs[i, 0].plot(lam, p, lw=1.0 if f == 'B' else 1.4, color='k' if f == 'A' else None, label=f'{f} {nm}')
        if f == 'B':
            grid = np.arange(0.775, 0.965, 0.002)
            ratio = np.interp(grid, lam, g._smooth(p)) / np.interp(grid, lamA, g._smooth(pA))
            sel = lambda lo, hi: np.nanmedian(p[(lam > lo) & (lam < hi)])
            summ.append(dict(sca=sca, mode=nm, ped_blue=sel(0.70, 0.745), ped_red=sel(0.995, 1.04),
                             B_over_A_rms=np.nanstd(ratio), B_over_A_0p95=np.nanmedian(ratio[grid > 0.94]),
                             B_over_A_0p91=np.nanmedian(ratio[(grid > 0.905) & (grid < 0.915)]),
                             edges_local=tuple(round(x / jr.k_B, 4) for x in g.edges(r, p, 'F087', jr.k_B, baseline='local'))))
    axs[i, 0].set_xlim(0.70, 1.04); axs[i, 0].set_ylim(-0.15, 1.45); axs[i, 0].axhline(0, color='0.5', lw=0.5)
    axs[i, 0].set_title(f'SCA {sca:02d}: B vs A (black)', fontsize=9); axs[i, 0].legend(fontsize=7)
    axs[i, 1].set_title('band template (r 380-445, halo units)', fontsize=9); axs[i, 1].legend(fontsize=7)
fig.tight_layout(); fig.savefig(outp + '.png', dpi=80)
df = pd.DataFrame(summ); df.to_csv(outp + '.csv', index=False); print(df.round(4).to_string(index=False))
