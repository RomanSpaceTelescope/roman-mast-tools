"""1085 Vega: grating spectrum (features A and B, 4 arms) of Vega in ONE
exposure, for every cached exposure (one star per file, so the trace and
cross-strip template are fitted per exposure, not shared).

Per exposure:
  1. centre from the 12 diffraction spikes (roman_psf_grating.spike_center);
  2. per arm (A1 60°, A2 240°, B1 0°, B2 180°, + fitted angle offset):
     strip ±12 px around the trace, background per radius from the side strips
     (several models, see BG_MODES), trace line fitted to the centroid, optimal
     extraction with this exposure's cross-strip template P(d);
  3. edges of the band (step fit, roman_psf_grating.edges baseline='step') ->
     k_blue = r_blue/λ_lo, k_red = r_red/λ_hi for this exposure and arm.

BG_MODES (all computed, so the halo question can be answered on the same data):
  side   : median of both side strips (8..12 px) per radius, running median 15
           (= roman-grating-spec default)
  lin    : per radius, a line a + b·d fitted to the side-strip pixels (both
           sides; follows a halo gradient across the arm)
  quad   : a + b·d + c·d² over a wider strip (6..20 px) (curvature of the petals)
  ring   : ring median only (the roman-psf-grating default; leaves petals in)
  tmpl   : roman_grating_spec 'template' background: per radius, over ±25 px,
           P(d) + c1·B1(d) + c2·B2(d) + a + b·d with B1/B2 = the broad cross-
           strip light just outside the band (blue −0.13…−0.02 µm, red +0.03…+0.18)
Outputs one npz per exposure in OUT/parts/.

Usage: python extract.py CACHE OUT [TASK NTASK]
"""
import os, sys, json, glob, warnings
import numpy as np
from scipy import ndimage
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import roman_psf_grating as g

ARMS = {'A1': 60.0, 'A2': 240.0, 'B1': 0.0, 'B2': 180.0}
K0 = {'A': 375.0, 'B': 592.0}
BG_MODES = ('side', 'lin', 'quad', 'ring', 'tmpl')
W = 4            # extraction half-width (px)
D_OUT = 20       # sampled half-width across the arm (px)


def polar(img, good, y, x, phi, r, d, c=(0.0, 0.0)):
    ph = np.radians(phi)
    ux, uy = np.cos(ph), np.sin(ph)
    R, D = np.meshgrid(r, d, indexing='ij')
    D = D + np.polyval(c, R)
    X = x + R * ux - D * uy
    Y = y + R * uy + D * ux
    pts = np.array([Y.ravel(), X.ravel()])
    v = ndimage.map_coordinates(img, pts, order=1, mode='constant', cval=0.0)
    w = ndimage.map_coordinates(good, pts, order=1, mode='constant', cval=0.0)
    return np.where(w > 0.999, v, np.nan).reshape(R.shape)


def ring_median(img, good, y, x, r):
    """Median over the full circle at each radius (arms and spikes included,
    they are a small fraction of 2πr)."""
    out = np.full(r.size, np.nan)
    for i, rr in enumerate(r):
        n = max(64, int(2 * np.pi * rr))
        ph = np.linspace(0, 2 * np.pi, n, endpoint=False)
        pts = np.array([y + rr * np.sin(ph), x + rr * np.cos(ph)])
        v = ndimage.map_coordinates(img, pts, order=1, cval=np.nan)
        w = ndimage.map_coordinates(good, pts, order=1, cval=0.0)
        v = v[w > 0.999]
        if v.size > 20:
            out[i] = np.median(v)
    return out


def background(V, d, mode, ring, smooth=15):
    """Background (n_r, n_d) for the strip V (n_r, n_d)."""
    n_r = V.shape[0]
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        if mode == 'ring':
            return np.repeat(ring[:, None], d.size, axis=1)
        if mode == 'side':
            side = (np.abs(d) >= 8) & (np.abs(d) <= 12)
            b = g._running_nanmedian(np.nanmedian(V[:, side], axis=1), smooth)
            return np.repeat(b[:, None], d.size, axis=1)
        side = ((np.abs(d) >= 8) & (np.abs(d) <= 12)) if mode == 'lin' else \
               ((np.abs(d) >= 6) & (np.abs(d) <= 20))
        deg = 1 if mode == 'lin' else 2
        # smooth along r first (running median per column), then fit across d
        Vs = np.array([g._running_nanmedian(V[:, j], smooth) for j in range(d.size)]).T
        X = np.vander(d[side], deg + 1)
        out = np.full(V.shape, np.nan)
        for i in range(n_r):
            y = Vs[i, side]
            ok = np.isfinite(y)
            if ok.sum() < deg + 4:
                continue
            for _ in range(3):            # 3σ clip (stars, hot pixels in the side strips)
                c, *_ = np.linalg.lstsq(X[ok], y[ok], rcond=None)
                res = y - X @ c
                s = 1.4826 * np.nanmedian(np.abs(res[ok])) + 1e-12
                ok2 = np.isfinite(y) & (np.abs(res) < 3 * s)
                if (ok2 == ok).all() or ok2.sum() < deg + 4:
                    break
                ok = ok2
            out[i] = np.polyval(c, d)
        return out


def extract(img, good, y, x, phi, r, ib, ring, mode, c=(0.0, 0.0), P=None):
    d = np.arange(-D_OUT, D_OUT + 1, dtype=float)
    V = polar(img, good, y, x, phi, r, d, c)
    B = background(V, d, mode, ring)
    Z = V - B
    on = np.abs(d) <= W
    v = Z[:, on]
    if P is None:
        full = np.isfinite(v).all(axis=1) & ib
        rows = v[full]
        rows = rows[rows.sum(axis=1) > 0]
        P = np.clip(np.nanmedian(rows / rows.sum(axis=1, keepdims=True), axis=0), 0, None)
        P /= P.sum()
    ok = np.isfinite(v)
    num = (np.where(ok, v, 0) * P).sum(1)
    den = (ok * P ** 2).sum(1)
    cov = (ok * P).sum(1)
    flux = np.where(cov >= 0.6, num / np.where(den > 0, den, 1), np.nan)
    # noise: scatter of the background-subtracted side pixels (per pixel) -> per radius
    side = (np.abs(d) >= 8) & (np.abs(d) <= 12)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        sig = 1.4826 * np.nanmedian(np.abs(Z[:, side] - np.nanmedian(Z[:, side], 1, keepdims=True)), 1)
    err = sig / np.sqrt(np.where(den > 0, den, np.nan))
    return flux, err, P, Z, d


ANGLE_SEARCH, ANGLE_STEP = 3.0, 0.05   # deg


def fit_angle(img, good, y, x, phi0, r, ib):
    """Arm angle: the one (phi0 ± 3°, 0.05° steps) that puts the most in-band
    flux inside |d| <= 1.5 px, minus the 3–6 px side level. The SCAs are
    rotated slightly with respect to the pupil, so the nominal 0/60/180/240°
    can be > 1° off (SCA 17 B: streak 12 px off the nominal line at r = 500)."""
    rr = r[ib][::2]
    d = np.arange(-6.0, 6.01, 0.5)
    core, side = np.abs(d) <= 1.5, np.abs(d) >= 3
    best, bphi = -np.inf, phi0
    prof = []
    for dp in np.arange(-ANGLE_SEARCH, ANGLE_SEARCH + 1e-9, ANGLE_STEP):
        V = polar(img, good, y, x, phi0 + dp, rr, d)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)
            v = np.nanmedian(np.nanmean(V[:, core], 1) - np.nanmedian(V[:, side], 1))
        prof.append(v)
        if np.isfinite(v) and v > best:
            best, bphi = v, phi0 + dp
    return float(bphi), np.array(prof)


def fit_trace(img, good, y, x, phi, r, ib, ring, iters=4):
    """Straight-line trace (offset, slope) from the centroid of the side-
    subtracted strip, |d| <= 3 px, in band."""
    c = np.zeros(2)
    d = np.arange(-D_OUT, D_OUT + 1, dtype=float)
    for _ in range(iters):
        V = polar(img, good, y, x, phi, r, d, c)
        Z = V - background(V, d, 'side', ring)
        core = np.abs(d) <= 3
        w = np.clip(Z[:, core], 0, None)
        with np.errstate(invalid='ignore', divide='ignore'):
            cen = np.nansum(w * d[core], 1) / np.nansum(w, 1)
        m = ib & np.isfinite(cen)
        if m.sum() < 10:
            break
        # robust line
        p = np.polyfit(r[m], cen[m], 1)
        res = cen[m] - np.polyval(p, r[m])
        keep = np.abs(res) < 3 * 1.4826 * np.median(np.abs(res)) + 1e-6
        p = np.polyfit(r[m][keep], cen[m][keep], 1)
        c = c + p
        if np.abs(np.polyval(p, r[ib])).max() < 0.03:
            break
    return c


def do_one(meta, cache, out_dir):
    key = f"{meta['visit']}_{meta['filter'].lower()}"
    out = os.path.join(out_dir, 'parts', key + '.npz')
    if os.path.exists(out):
        return
    base = os.path.join(cache, f"{key}_wfi{meta['sca']:02d}")
    data, dq = np.load(base + '_data.npy'), np.load(base + '_dq.npy')
    good = (np.isfinite(data) & ((dq & g._bad_bits()) == 0)).astype(np.float32)
    img = np.where(good > 0, data, 0).astype(np.float32)
    sky = float(np.median(img[good > 0][::50]))
    img = img - sky
    filt = meta['filter'].upper()
    r_sat = np.sqrt(meta['n_sat'] / np.pi)
    c = g.spike_center(img, good, meta['y'], meta['x'], r_sat)
    y, x = (c[0], c[1]) if c else (meta['y'], meta['x'])
    lo, hi, piv = g.band(filt)
    r = np.arange(int(r_sat + 15), int(min(1900, K0['B'] * (hi + 0.25))), 1.0)
    ring = ring_median(img, good, y, x, r)
    res = {'r': r, 'ring': ring, 'y': y, 'x': x, 'r_sat': r_sat, 'sky': sky,
           'spike_rms': c[2] if c else np.nan}
    for arm, phi in ARMS.items():
        feat = arm[0]
        ib = (r > K0[feat] * lo + 5) & (r < K0[feat] * hi - 5)
        phi, aprof = fit_angle(img, good, y, x, phi, r, ib)
        res[arm + '_angle'] = phi
        res[arm + '_angle_prof'] = aprof
        tr = fit_trace(img, good, y, x, phi, r, ib, ring)
        res[arm + '_trace'] = tr
        P = None
        for mode in BG_MODES:
            if mode == 'tmpl':
                import roman_grating_spec as rgs
                if not getattr(rgs, '_safe', False):    # SVD failure on a radius -> NaN, not a crash
                    _orig = rgs._clipped_lstsq
                    def _safe_lstsq(X, y, *a_, **k_):
                        try:
                            return _orig(X, y, *a_, **k_)
                        except np.linalg.LinAlgError:
                            return None
                    rgs._clipped_lstsq, rgs._safe = _safe_lstsq, True
                o = rgs._template_background([(img, good)], [{'y': y, 'x': x, 'halo': 1.0}], phi, r, tr,
                                             res[arm + '_P'], W, rgs.band_windows(K0[feat], filt),
                                             rgs.TEMPLATE_HALF, 15, 0.6)
                res[f'{arm}_tmpl'] = o['flux'][0]
                res[f'{arm}_tmpl_err'] = res[f'{arm}_side_err']
                continue
            f, e, P_, Z, d = extract(img, good, y, x, phi, r, ib, ring, mode, tr,
                                     None if mode == 'side' else P)
            if mode == 'side':
                P = P_
                res[arm + '_P'] = P
                # keep a coarse image of the strip (for the halo checks)
                res[arm + '_Z_side'] = Z.astype(np.float32)
                res['d'] = d
            res[f'{arm}_{mode}'] = f
            res[f'{arm}_{mode}_err'] = e
        # raw strip without background (halo + streak), for the halo plots
        res[arm + '_V'] = polar(img, good, y, x, phi, r, d, tr).astype(np.float32)
    sat = ((dq & g.SATURATED) > 0).astype(np.float32)
    for arm, phi in ARMS.items():   # saturated fraction of the |d|<=4 strip per radius
        sv = polar(sat, np.ones_like(sat), y, x, res[arm + '_angle'], r, np.arange(-W, W + 1.0), res[arm + '_trace'])
        res[arm + '_satfrac'] = np.nanmean(sv > 0.01, axis=1)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    np.savez(out, **res, meta=json.dumps(meta))
    print('wrote', out, f'centre ({x:.2f},{y:.2f})', flush=True)


if __name__ == '__main__':
    cache, out_dir = sys.argv[1:3]
    task, ntask = (int(sys.argv[3]), int(sys.argv[4])) if len(sys.argv) > 4 else (0, 1)
    metas = sorted(glob.glob(os.path.join(cache, '*.json')))
    for i, p in enumerate(metas):
        if i % ntask == task:
            do_one(json.load(open(p)), cache, out_dir)
