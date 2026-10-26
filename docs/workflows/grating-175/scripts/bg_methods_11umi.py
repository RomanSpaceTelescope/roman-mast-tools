"""Background subtraction and extraction methods on 11 UMi (1028 EP14 P17 SCA 1, F129, 24 exposures).

Every method works on the same bilinear strips (r along the arm, d across it) of the same 24 images,
in raw DN/s (no halo division):

  side         background = median of the side strips 8 <= |d| <= 12 per radius (roman-psf-grating 'side');
               flux = sum over |d| <= 5
  ring         background = median of the full circle per radius (roman-psf-grating 'ring'); same sum
  fourier      background = full circle at each radius fitted with harmonics m <= 4 (robust IRLS, the four
               arms masked, spikes/stars clipped at 3 sigma), evaluated at each strip pixel's own angle;
               same sum
  fourier+opt  same background, 1-D Gaussian optimal extraction (Horne 1986) with the per-radius pixel
               noise from the Fourier residuals; the Gaussian (centre line + sigma) is fitted per arm on
               the in-band median over exposures
  joint        per radius, Gaussian streak + straight line across the strip (|d| <= 15), Huber IRLS; the
               line's two coefficients are then smoothed along r (running median 15 px) and the amplitude
               refitted with the background fixed

Usage: bg_methods_11umi.py RUN_DIR CACHE_DIR OUT_PREFIX
  RUN_DIR = the 11 UMi roman-psf-grating run (spectra_F129.npz); CACHE_DIR = .npy cache of the images
  (filled from MAST on the first run, ~128 MB per file).
"""
import os, sys, json, warnings
import numpy as np
from scipy import ndimage

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '../../../..'))
import roman_psf_grating as g
import roman_grating_spec as rgs

warnings.simplefilter('ignore', RuntimeWarning)
run, cache, out = sys.argv[1], sys.argv[2], sys.argv[3]
K = {'A': 374.7, 'B': 590.4}
LO, HI = 1.13, 1.45
WIDTH, BG_IN, BG_OUT, DMAX = 5, 8, 12, 18
NHARM, SMOOTH, CLIP, FILL_MAX = 4, 15, 5.0, 8
METHODS = ['side', 'ring', 'fourier', 'fourier+opt', 'joint', 'fourier+opt+clip', 'joint+clip', 'fourier+opt+fill']

rows, files, cfg, _ = rgs.load_run(run, 'F129')
stars = rgs.pick_stars(rows, files, sca=1)[:int(os.environ.get('NEXP', 99))]
angles = cfg.get('angles', g.ARMS)
bad_bits = cfg.get('bad_bits', g._bad_bits())
read = rgs._Reader(cache=cache)
d = np.arange(-DMAX, DMAX + 1, dtype=float)
on, side = np.abs(d) <= WIDTH, (np.abs(d) >= BG_IN) & (np.abs(d) <= BG_OUT)
rgrid = {f: np.arange(np.floor(0.88 * K[f] * LO), np.ceil(1.12 * K[f] * HI) + 1) for f in 'AB'}
arms = {f: [a for a in angles if a.startswith(f)] for f in 'AB'}


def sample(img, good, X, Y):
    pts = np.array([Y.ravel(), X.ravel()])
    v = ndimage.map_coordinates(img, pts, order=1, mode='constant', cval=0.0)
    w = ndimage.map_coordinates(good, pts, order=1, mode='constant', cval=0.0)
    return np.where(w > 0.999, v, np.nan).reshape(X.shape)


def fourier_ring(img, good, x, y, r, arm_phis, mask_px):
    """Per radius: robust harmonic fit of the circle; returns coefficient array (n_r, 2*NHARM+1),
    per-pixel noise (n_r,) and the plain median (n_r,)."""
    coef = np.full((r.size, 2 * NHARM + 1), np.nan); sig = np.full(r.size, np.nan); med = np.full(r.size, np.nan)
    for i, rr in enumerate(r):
        n = int(2 * np.pi * rr)
        th = np.arange(n) * 2 * np.pi / n
        v = sample(img, good, x + rr * np.cos(th), y + rr * np.sin(th))
        med[i] = np.nanmedian(v)
        dist = np.min([np.abs(np.angle(np.exp(1j * (th - np.radians(p))))) for p in arm_phis], axis=0) * rr
        ok = np.isfinite(v) & (dist > mask_px)
        if ok.sum() < 0.3 * n:
            continue
        A = np.column_stack([np.ones(n)] + [f(m * th) for m in range(1, NHARM + 1) for f in (np.cos, np.sin)])
        w = ok.astype(float)
        for _ in range(6):
            c, *_ = np.linalg.lstsq(A[w > 0] * np.sqrt(w[w > 0, None]), v[w > 0] * np.sqrt(w[w > 0]), rcond=None)
            res = v - A @ c
            s = 1.4826 * np.nanmedian(np.abs(res[ok]))
            w = np.where(ok & (np.abs(res) < 3 * s), 1.0, 0.0)
        coef[i], sig[i] = c, s
    return coef, sig, med


def fourier_eval(coef, th):
    """coef (n_r, 2M+1), th (n_r, n_d) -> background (n_r, n_d)."""
    out = coef[:, :1] * np.ones_like(th)
    for m in range(1, NHARM + 1):
        out = out + coef[:, 2 * m - 1:2 * m] * np.cos(m * th) + coef[:, 2 * m:2 * m + 1] * np.sin(m * th)
    return out


# ---- pass 1: strips, ring medians, Fourier backgrounds per exposure and arm ----------------------------
S = {a: [] for f in 'AB' for a in arms[f]}          # raw strips (n_r, n_d)
BG = {m: {a: [] for a in S} for m in ('side', 'ring', 'fourier')}
NOISE = {a: [] for a in S}
for i, s in enumerate(stars):
    data, dq = read(rgs.sca_filename(s['label'], 1))
    good = (np.isfinite(data) & ((dq & bad_bits) == 0)).astype(np.float32)
    img = np.where(good > 0, data, 0.0).astype(np.float32)
    all_phis = [float(angles[a]) for a in angles]
    for f in 'AB':
        r = rgrid[f]
        coef, sig, med = fourier_ring(img, good, s['x'], s['y'], r, all_phis, BG_OUT + 3)
        for a in arms[f]:
            ph = np.radians(float(angles[a])); ux, uy = np.cos(ph), np.sin(ph)
            R, D = np.meshgrid(r, d, indexing='ij')
            v = sample(img, good, s['x'] + R * ux - D * uy, s['y'] + R * uy + D * ux)
            S[a].append(v)
            BG['side'][a].append(np.repeat(np.nanmedian(v[:, side], axis=1)[:, None], d.size, 1))
            BG['ring'][a].append(np.repeat(med[:, None], d.size, 1))
            th = ph + np.arctan2(D, R)                      # each strip pixel's own angle
            BG['fourier'][a].append(fourier_eval(coef, th))
            NOISE[a].append(sig)
    print(f'read + backgrounds {i + 1}/{len(stars)} {s["label"]}', file=sys.stderr, flush=True)
    del data, dq, good, img
S = {a: np.array(v) for a, v in S.items()}
BG = {m: {a: np.array(v) for a, v in BG[m].items()} for m in BG}
NOISE = {a: np.array(v) for a, v in NOISE.items()}


def shift_d(V, c):
    """Resample strips V (n_e, n_r, n_d) so that d is measured from the line c0 + c1 r (np.polyval c=[c1,c0])."""
    out = np.full_like(V, np.nan)
    for j, rr in enumerate(r_cur):
        off = np.polyval(c, rr)
        for e in range(V.shape[0]):
            y = V[e, j]; ok = np.isfinite(y)
            if ok.sum() > 3:      # linear in d, but a sample next to a masked one stays masked (no bridging of holes)
                v_ = np.interp(d + off, d, np.where(ok, y, 0.0), left=np.nan, right=np.nan)
                w_ = np.interp(d + off, d, ok.astype(float), left=0.0, right=0.0)
                out[e, j] = np.where(w_ > 0.999, v_, np.nan)
    return out


def gauss(dd, sigma):
    p = np.exp(-0.5 * (dd / sigma) ** 2)
    return p / p.sum()


res = {}
for f in 'AB':
    r_cur = rgrid[f]
    lam = r_cur / K[f]
    ib = (lam > LO + 0.02) & (lam < HI - 0.02)
    for a in arms[f]:
        V = S[a]
        # trace line + Gaussian sigma from the in-band median of the Fourier-subtracted strips
        c = np.zeros(2)
        for _ in range(4):
            Vs = shift_d(V - BG['fourier'][a], c)
            m = np.nanmedian(Vs, axis=0)
            core = np.abs(d) <= 4
            w = np.clip(m[:, core], 0, None)
            cen = np.nansum(w * d[core], 1) / np.nansum(w, 1)
            ok = ib & np.isfinite(cen)
            dc = np.polyfit(r_cur[ok], cen[ok], 1); c = c + dc
            if np.abs(np.polyval(dc, r_cur[ib])).max() < 0.03:
                break
        Vs = shift_d(V, c)
        BGs = {mm: shift_d(BG[mm][a], c) for mm in ('side', 'ring', 'fourier')}
        BGs['side'] = np.repeat(np.nanmedian(Vs[:, :, side], axis=2)[:, :, None], d.size, 2)  # side strips about the trace
        prof = np.nanmedian(np.nanmedian(Vs - BGs['fourier'], axis=0)[ib], axis=0)
        prof_off = np.nanmedian(np.nanmedian(Vs - BGs['fourier'], axis=0)[~ib & ((lam < LO - .03) | (lam > HI + .03))], axis=0)
        sel = np.abs(d) <= 6
        best = min(np.arange(0.6, 4.0, 0.02), key=lambda sg: np.nansum((prof[sel] - prof[sel].sum() * gauss(d[sel], sg)) ** 2))
        sigma = float(best)
        P = gauss(d, sigma)
        F = {}
        for mm in ('side', 'ring', 'fourier'):
            F[mm] = np.nansum((Vs - BGs[mm])[:, :, on], axis=2)
            F[mm][np.isfinite((Vs - BGs[mm])[:, :, on]).mean(2) < 0.6] = np.nan
        # optimal (Horne): F = sum P (v-b) / var / sum P^2 / var; var = per-radius pixel noise^2 + P F (Poisson ~ ignored: background-limited)
        X = Vs - BGs['fourier']; var = NOISE[a][:, :, None] ** 2 * np.ones_like(X)
        okk = np.isfinite(X) & (np.abs(d) <= 3 * sigma + 1)[None, None, :]
        num = np.nansum(np.where(okk, P * X / var, 0), 2); den = np.nansum(np.where(okk, P ** 2 / var, 0), 2)
        cov = np.nansum(np.where(okk, P, 0), 2)
        F['fourier+opt'] = np.where(cov > 0.6 * P[np.abs(d) <= 3 * sigma + 1].sum(), num / den, np.nan)
        # joint: Gaussian + line across |d| <= 15, Huber IRLS per (exposure, radius); then smooth the line along r
        dj = np.abs(d) <= 15
        Aj = np.column_stack([P[dj], np.ones(dj.sum()), d[dj]])
        coefs = np.full(Vs.shape[:2] + (3,), np.nan)
        for e in range(Vs.shape[0]):
            for j in range(Vs.shape[1]):
                y = Vs[e, j, dj]; ok = np.isfinite(y)
                if ok.sum() < 0.6 * dj.sum() or not ok[np.abs(d[dj]) <= 2].all():
                    continue
                w = np.ones(ok.sum())
                for _ in range(5):
                    cc, *_ = np.linalg.lstsq(Aj[ok] * np.sqrt(w)[:, None], y[ok] * np.sqrt(w), rcond=None)
                    rr_ = y[ok] - Aj[ok] @ cc; sc = 1.4826 * np.median(np.abs(rr_)) + 1e-12
                    w = np.minimum(1, 1.5 * sc / np.maximum(np.abs(rr_), 1e-12))
                coefs[e, j] = cc
        bgl = np.stack([g._running_nanmedian(coefs[e, :, 1], SMOOTH) for e in range(Vs.shape[0])])
        bgs = np.stack([g._running_nanmedian(coefs[e, :, 2], SMOOTH) for e in range(Vs.shape[0])])
        Y = Vs - (bgl[:, :, None] + bgs[:, :, None] * d[None, None, :])
        okk2 = np.isfinite(Y) & dj[None, None, :]
        F['joint'] = np.where(okk2.sum(2) > 0.6 * dj.sum(), np.nansum(np.where(okk2, P * Y, 0), 2) / np.nansum(np.where(okk2, P ** 2, 0), 2), np.nan)
        # Horne-style outlier rejection: drop pixels > CLIP sigma off F*P (sigma^2 = pixel noise^2 + (5 % of F*P)^2
        # for PSF/trace mismatch), refit, 4 iterations; the clipped pixel count per trace is kept
        def opt_clip(Xc, ok0, var0):
            okc = ok0.copy()
            for _ in range(4):
                num = np.nansum(np.where(okc, P * Xc / var0, 0), 2); den = np.nansum(np.where(okc, P ** 2 / var0, 0), 2)
                Fc = num / np.where(den > 0, den, np.nan)
                mod = Fc[:, :, None] * P[None, None, :]
                z_ = (Xc - mod) / np.sqrt(var0 + (0.05 * mod) ** 2)
                new = ok0 & (np.abs(z_) < CLIP)
                if (new == okc).all():
                    break
                okc = new
            cov = np.nansum(np.where(okc, P, 0), 2)
            return np.where(cov > 0.6 * P[ok0.any((0, 1))].sum(), Fc, np.nan), (ok0 & ~okc).sum(2)
        F['fourier+opt+clip'], nclip1 = opt_clip(X, okk, var)
        varj = NOISE[a][:, :, None] ** 2 * np.ones_like(Y)        # same per-radius pixel noise as fourier+opt
        F['joint+clip'], nclip2 = opt_clip(Y, okk2, varj)
        # fill masked samples along r (the dispersion direction) at each d: linear across gaps <= FILL_MAX px,
        # then the same clipped optimal extraction (all pixels now present where a gap was short)
        Xf = X.copy(); nfill = 0
        for e in range(Xf.shape[0]):
            for k_ in np.where(np.abs(d) <= 3 * sigma + 1)[0]:
                col = Xf[e, :, k_]; bad_ = ~np.isfinite(col)
                if not bad_.any() or bad_.all():
                    continue
                lab, nl = ndimage.label(bad_)
                idx = np.arange(col.size); okc = ~bad_
                for L in range(1, nl + 1):
                    sl = lab == L
                    if sl.sum() <= FILL_MAX and idx[sl].min() > 0 and idx[sl].max() < col.size - 1:
                        col[sl] = np.interp(idx[sl], idx[okc], col[okc]); nfill += sl.sum()
        okf = np.isfinite(Xf) & (np.abs(d) <= 3 * sigma + 1)[None, None, :]
        F['fourier+opt+fill'], _ = opt_clip(Xf, okf, var)
        print(f'{a}: filled {nfill / Xf.shape[0]:.0f} samples per exposure', file=sys.stderr, flush=True)
        print(f'{a}: clipped px per trace point: opt {nclip1.mean():.3f}, joint {nclip2.mean():.3f}', file=sys.stderr, flush=True)
        res[a] = dict(F=F, trace=c.tolist(), sigma=sigma, prof=prof, prof_off=prof_off, r=r_cur, lam=lam,
                      ib=ib, noise=np.nanmedian(NOISE[a], 0))
        print(f'{a}: trace {c[1]:+.2f} px {c[0]:+.5f} px/px, Gaussian sigma {sigma:.2f} px', file=sys.stderr, flush=True)

np.savez_compressed(out + '.npz', **{f'{a}__{m}': res[a]['F'][m] for a in res for m in METHODS},
                    **{f'{a}__r': res[a]['r'] for a in res}, **{f'{a}__prof': res[a]['prof'] for a in res},
                    **{f'{a}__prof_off': res[a]['prof_off'] for a in res}, d=d,
                    meta=json.dumps({a: dict(trace=res[a]['trace'], sigma=res[a]['sigma']) for a in res}))
print('wrote', out + '.npz', file=sys.stderr)
