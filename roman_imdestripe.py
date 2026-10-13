"""Joint row destriping of a mosaic's inputs where they overlap, for
`roman-mosaic --destripe imdestripe` (the default).

A port of the ImDestripe algorithm (K. Laliotis, github.com/kklaliotis/
ImDestripe, `destripe.py`). That repository is a research script, not an
installable package (hard-coded cluster paths, work done at import time,
the pyimcom C extension for interpolation), so the model and cost are
re-implemented here on roman-mosaic's grid instead of imported.

The model (ImDestripe's 'constant' model)
-----------------------------------------
Every input SCA A carries one unknown offset per detector row, p_A[r]
(stripes run along detector x). Where other exposures cover the same sky,
their mean is an estimate of the sky that has different stripes, so the
offsets are what minimises ImDestripe's cost

    ε(p) = Σ_A Σ_pixels (I_A − p_A − J_A)²,

where J_A is the mean of the other inputs (minus their own offsets) at that
pixel, bright objects masked, pixels covered by A alone left out. Per
pixel with n inputs, Σ_A (v_A − mean of the others)² = (n/(n−1))² Σ_A
(v_A − mean of all)², so ε is a classical destriper cost (inputs = common
sky + their row offsets) with the per-pixel factor (n/(n−1))². This module
minimises exactly that, with ImDestripe's conjugate gradients, from p = 0.

What differs from ImDestripe
----------------------------
* Where: on the mosaic grid, from what the accumulation pass already
  resampled (each input's grid window), not by interpolating SCA onto SCA.
  Nothing is streamed twice. The mosaic grid is aligned with the first
  exposure's detectors, so detector rows run along grid x; the cost is
  summed over `bin_x`-px runs of a grid row (default 16) after a run is
  reduced to one value, which changes the noise weighting slightly, not
  the model. Runs that are not fully clean (a source, a bad pixel, an edge)
  are left out of the fit.
* Bright-object mask: local median + 3 x MAD per 64 x 128 block (the
  `roman_destripe` mask), grown by 2 px (ImDestripe's 5 x 5 kernel), instead
  of "above 2 x the image median": the inputs are sky-subtracted MJy/sr.
* Solver: linear conjugate gradients with exact steps and a Jacobi
  preconditioner, the same minimum for a quadratic cost as ImDestripe's
  Fletcher-Reeves CG with a bisection line search, in far fewer passes.
* The fitted offsets go into the mosaic (each input's W·B·p comes off
  Σ W·A); ImDestripe writes destriped SCA files.

The cost does not change if the same constant is added to every input (or
to every row an input shares with no other), so those directions are not
fitted: CG from p = 0 leaves them alone. A stripe pattern every input has
at the same sky position (same pointing, same roll) can't be told from sky
either; dithers and different SCAs over the same sky are what constrain it.
"""

from __future__ import annotations

import os
import time

import numpy as np

SCA_SIZE = 4088
DEFAULT_BIN_X = 16          # grid px per run along a row
DEFAULT_MAXITER = 100       # CG iterations (ImDestripe's max_iter)
DEFAULT_RTOL = 1e-5         # gradient norm / initial norm (ImDestripe's tol)
DEFAULT_RIDGE = 0.1         # λ / median Hessian diagonal (0 = pure ImDestripe)
_MIN_RUN_FRAC = 1.0         # fraction of a run that must be clean
_B_SCALE = 255.0            # input coverage B stored as uint8


def options(enabled: bool, *, bin_x=None, maxiter=None, rtol=None,
            ridge=None):
    """`fit` keyword arguments for a CLI setting; None when off."""
    if not enabled:
        return None
    return dict(bin_x=int(bin_x or DEFAULT_BIN_X),
                maxiter=int(maxiter or DEFAULT_MAXITER),
                rtol=float(rtol or DEFAULT_RTOL),
                ridge=float(DEFAULT_RIDGE if ridge is None else ridge))


def _source_mask(v: np.ndarray, ok: np.ndarray, grow: int = 2) -> np.ndarray:
    """Bright-object mask of the values `v` (True = source), from the usable
    pixels `ok`: above the local (64 x 128 px) median + 3 MAD, grown."""
    from astropy.stats import sigma_clipped_stats
    from scipy.ndimage import maximum_filter

    from roman_destripe import _local_threshold
    sample = v[ok][::7]
    if sample.size < 1000:
        return np.zeros(v.shape, bool)
    _, sky, rms = sigma_clipped_stats(sample, sigma=3.0, maxiters=5)
    hot = np.zeros(v.shape, bool)
    ny, step = v.shape[0], 512
    for y0 in range(0, ny, step):
        y1 = min(y0 + step, ny)
        a0, a1 = max(y0 - grow, 0), min(y1 + grow, ny)
        sub = np.where(ok[a0:a1], v[a0:a1], np.nan).astype(np.float32)
        thr = _local_threshold(sub, 3.0, (sky, rms))
        with np.errstate(invalid='ignore'):
            h = sub > thr
        if grow:
            h = maximum_filter(h, size=2 * grow + 1)
        hot[y0:y1] = h[y0 - a0:y1 - a0]
    return hot


class StripeStore:
    """What the fit and the correction need from each accumulated input,
    on the scratch disk: per run (1 x `bin_x` grid px) its clean coverage
    U, mean value V and detector row R; per pixel the coverage B (uint8);
    the detector-row map on the resampler's coarse lattice (exact: the
    resampler interpolates it linearly from there)."""

    def __init__(self, scratch: str, bin_x: int = DEFAULT_BIN_X):
        from roman_stack import _COARSE_STEP
        self.dir = os.path.join(scratch, 'stripes')
        os.makedirs(self.dir, exist_ok=True)
        self.bin_x = max(1, int(bin_x))
        self.step = _COARSE_STEP
        self.items = []
        self.max_smear = 0.0

    def add(self, res, weight: float, row: dict):
        from roman_stack import _axis_samples
        ys, xs, A, B, _ = res
        Y = res.det_y
        h, w = A.shape
        f = self.bin_x
        with np.errstate(divide='ignore', invalid='ignore'):
            v = np.where(B > 0.5, A / B, np.nan).astype(np.float32)
        ok = np.isfinite(v)
        ok &= ~_source_mask(v, ok)
        # Runs on the grid's own bin_x lattice, so every input's runs line up.
        bx0 = xs.start // f
        ox = xs.start - bx0 * f
        nb = -(-(ox + w) // f)

        def runs(a, fill=0.0):
            pad = np.full((h, nb * f), fill, np.float32)
            pad[:, ox:ox + w] = a
            return pad.reshape(h, nb, f)

        good = runs(ok.astype(np.float32)).mean(axis=2) >= _MIN_RUN_FRAC
        bb = runs(np.where(ok, B, 0.0))
        U = bb.sum(axis=2)
        with np.errstate(divide='ignore', invalid='ignore'):
            V = (runs(np.where(ok, A, 0.0)).sum(axis=2) / U).astype(np.float32)
            Yr = (runs(np.where(ok, B * Y, 0.0)).sum(axis=2) / U)
            # Row change along a run: rolled inputs smear their rows.
            dy = np.nanmedian(np.abs(Y[:, -1] - Y[:, 0])) / max(w - 1, 1) * f
        good &= U > 0
        R = np.where(good, np.rint(Yr), -1)
        R = np.where((R >= 0) & (R < SCA_SIZE), R, -1).astype(np.int16)
        U = np.where(R >= 0, U, 0.0).astype(np.float32)
        V = np.where(R >= 0, V, 0.0).astype(np.float32)
        if np.isfinite(dy):
            self.max_smear = max(self.max_smear, float(dy))
        sy = _axis_samples(0, h, self.step).astype(int)
        sx = _axis_samples(0, w, self.step).astype(int)
        k = len(self.items)
        path = os.path.join(self.dir, f'{k:05d}.npz')
        np.savez(path, U=U, V=V, R=R,
                 B=np.rint(np.clip(B, 0, 1) * _B_SCALE).astype(np.uint8),
                 Y=Y[np.ix_(sy, sx)].astype(np.float64), sy=sy, sx=sx)
        row['stripe_index'] = k
        self.items.append(dict(path=path, ys=ys, xs=xs, bx0=bx0, nb=nb,
                               w=float(weight), row=row,
                               n_runs=int((R >= 0).sum())))


class _Binned:
    """Grid-sized sums on the run lattice (memmaps, sparse files)."""

    def __init__(self, scratch, ny, nbx):
        def mm(name, dtype):
            return np.lib.format.open_memmap(
                os.path.join(scratch, 'stripes', f'grid_{name}.npy'),
                mode='w+', dtype=dtype, shape=(ny, nbx))
        self.su = mm('su', np.float64)
        self.suv = mm('suv', np.float64)
        self.n = mm('n', np.int16)
        self.q = mm('q', np.float64)


def _load(it):
    with np.load(it['path']) as z:
        return z['U'].astype(np.float64), z['V'].astype(np.float64), z['R']


def fit(store: StripeStore, grid, *, bin_x=DEFAULT_BIN_X,
        maxiter=DEFAULT_MAXITER, rtol=DEFAULT_RTOL, ridge=DEFAULT_RIDGE,
        corrections=None):
    """Row offsets p (n_inputs x SCA_SIZE, the inputs' own units) that
    minimise ImDestripe's cost (module docstring), by preconditioned CG.
    `ridge` > 0 adds λ Σ p² with λ = ridge x the median Hessian diagonal:
    directions the overlaps barely constrain (rows of same-roll dithers
    cross at a few hundredths of a degree) stay near 0 instead of soaking
    up noise. `corrections`: per input (gain, offset) already applied to
    the mosaic (--sky overlap), so the fit sees v → g·v − o.
    Returns (p, info)."""
    items = store.items
    n = len(items)
    f = store.bin_x
    t0 = time.perf_counter()
    nbx = -(-grid.nx // f)
    acc = _Binned(store.dir.rsplit(os.sep, 1)[0], grid.ny, nbx)
    win = [(it['ys'], slice(it['bx0'], it['bx0'] + it['nb'])) for it in items]

    # Pass 0: the sky estimate S0 = Σ U V / Σ U and the coverage count.
    for k, it in enumerate(items):
        U, V, R = _load(it)
        if corrections is not None:
            g, o = corrections[k]
            V = np.where(R >= 0, g * V - o, 0.0)
        ys, bs = win[k]
        acc.su[ys, bs] += U
        acc.suv[ys, bs] += U * V
        acc.n[ys, bs] += (U > 0).astype(np.int16)

    def cfac(nn):
        nn = nn.astype(np.float64)
        with np.errstate(divide='ignore', invalid='ignore'):
            return np.where(nn >= 2, (nn / (nn - 1)) ** 2, 0.0)

    # Right-hand side b_A[r] = Σ_row c U_A (V_A − S0), Jacobi diagonal.
    # Each input's used runs (flat index, row, U, c·U) go to the scratch
    # disk: 14 bytes per run, read back once per CG iteration.
    b = np.zeros((n, SCA_SIZE))
    diag = np.zeros((n, SCA_SIZE))
    used = []
    for k, it in enumerate(items):
        U, V, R = _load(it)
        if corrections is not None:
            g, o = corrections[k]
            V = np.where(R >= 0, g * V - o, 0.0)
        ys, bs = win[k]
        su = np.asarray(acc.su[ys, bs])
        c = cfac(np.asarray(acc.n[ys, bs]))
        with np.errstate(divide='ignore', invalid='ignore'):
            s0 = np.where(su > 0, np.asarray(acc.suv[ys, bs]) / su, 0.0)
            frac = np.where(su > 0, U / su, 0.0)
        u = c * U
        idx = np.flatnonzero((R >= 0) & (u > 0)).astype(np.int32)
        r = R.flat[idx].astype(np.intp)
        b[k] = np.bincount(r, weights=(u * (V - s0)).flat[idx],
                           minlength=SCA_SIZE)
        diag[k] = np.bincount(r, weights=(u * (1.0 - frac)).flat[idx],
                              minlength=SCA_SIZE)
        path = it['path'][:-4] + '_used.npz'
        np.savez(path, idx=idx, r=r.astype(np.int16),
                 U=U.flat[idx].astype(np.float32),
                 u=u.flat[idx].astype(np.float32))
        used.append(path)
        del U, V, R, su, c, s0, frac, u

    def runs(k):
        with np.load(used[k]) as z:
            return (z['idx'], z['r'].astype(np.intp),
                    z['U'].astype(np.float64), z['u'].astype(np.float64))

    def hess(p):
        """H p: Σ_row c U_A (p_A[r] − Σ_B U_B p_B / Σ U)."""
        for k in range(n):
            acc.q[win[k]] = 0.0
        for k in range(n):
            idx, r, U, _ = runs(k)
            q = np.asarray(acc.q[win[k]])
            q.flat[idx] += U * p[k, r]
            acc.q[win[k]] = q
        out = np.zeros_like(p)
        for k in range(n):
            idx, r, U, u = runs(k)
            su = np.asarray(acc.su[win[k]]).flat[idx]
            q = np.asarray(acc.q[win[k]]).flat[idx] / su
            out[k] = np.bincount(r, weights=u * (p[k, r] - q),
                                 minlength=SCA_SIZE)
        return out

    lam = ridge * float(np.median(diag[diag > 0])) if (diag > 0).any() else 0.0
    if lam > 0:
        hess0 = hess

        def hess(p):
            return hess0(p) + lam * np.where(diag > 0, p, 0.0)
        diag = np.where(diag > 0, diag + lam, 0.0)
    m_inv = np.where(diag > 0, 1.0 / np.where(diag > 0, diag, 1.0), 0.0)
    p = np.zeros((n, SCA_SIZE))
    res = b.copy()
    z = m_inv * res
    d = z.copy()
    rz = float(np.sum(res * z))
    norm0 = float(np.linalg.norm(res))
    it_done = 0
    hist = [norm0]
    if norm0 > 0:
        for it_done in range(1, maxiter + 1):
            hd = hess(d)
            dhd = float(np.sum(d * hd))
            if not dhd > 0:
                break
            alpha = rz / dhd
            p += alpha * d
            res -= alpha * hd
            norm = float(np.linalg.norm(res))
            hist.append(norm)
            if norm < rtol * norm0:
                break
            z = m_inv * res
            rz_new = float(np.sum(res * z))
            d = z + (rz_new / rz) * d
            rz = rz_new
    for path in used:
        os.remove(path)
    fitted = diag > 0
    info = dict(n_inputs=n, iterations=it_done, ridge=lam, norm0=norm0,
                norm=hist[-1], converged=bool(hist[-1] < rtol * norm0)
                if norm0 > 0 else True,
                rows_fitted=int(fitted.sum()),
                offset_rms=float(np.sqrt(np.mean(p[fitted] ** 2)))
                if fitted.any() else 0.0,
                seconds=time.perf_counter() - t0, history=hist)
    return p, info


def apply(store: StripeStore, acc, p, *, band=512):
    """Σ W·A −= W·B·p_A(row) for every input, p linear between rows."""
    from roman_stack import _lin_matrix
    rows = np.arange(SCA_SIZE, dtype=np.float64)
    for k, it in enumerate(store.items):
        pk = p[k]
        if not np.any(pk):
            continue
        with np.load(it['path']) as z:
            B8, Yc, sy, sx = z['B'], z['Y'], z['sy'], z['sx']
        h, w = B8.shape
        mx = _lin_matrix(np.arange(w, dtype=float), sx.astype(float))
        gx = Yc @ mx.T
        ys, xs = it['ys'], it['xs']
        wt = np.float32(it['w'] / _B_SCALE)
        for a in range(0, h, band):
            yy = np.arange(a, min(a + band, h), dtype=float)
            Y = _lin_matrix(yy, sy.astype(float)) @ gx
            corr = np.interp(Y, rows, pk, left=0.0, right=0.0)
            sl = slice(ys.start + a, ys.start + a + len(yy))
            acc.sum_wd[sl, xs] -= (wt * B8[a:a + len(yy)]
                                   * corr.astype(np.float32))
        del B8
    acc.flush()


def write_offsets(path, store: StripeStore, p, info, units=''):
    """The fitted offsets as a FITS image (one row per input, in the order
    of `stripe_index` in mosaic_inputs.csv; columns = detector rows)."""
    from astropy.io import fits
    hdr = fits.Header()
    hdr['BUNIT'] = units
    hdr['DSITER'] = (info['iterations'], 'CG iterations')
    hdr['DSCONV'] = (info['converged'], 'Gradient norm below tolerance')
    hdr['DSBINX'] = (store.bin_x, 'Grid px per run along a row')
    hdr['DSRIDGE'] = (info['ridge'], 'Ridge lambda (0 = none)')
    hdr['COMMENT'] = 'Row offsets subtracted from each input SCA (ImDestripe)'
    cols = fits.ColDefs([
        fits.Column(name='visit_id', format='19A',
                    array=[it['row']['visit_id'] for it in store.items]),
        fits.Column(name='exposure', format='J',
                    array=[it['row']['exposure'] for it in store.items]),
        fits.Column(name='sca', format='J',
                    array=[it['row']['in_sca'] for it in store.items])])
    fits.HDUList([fits.PrimaryHDU(p.astype(np.float32), header=hdr),
                  fits.BinTableHDU.from_columns(cols, name='INPUTS')]
                 ).writeto(path, overwrite=True)


def destripe_mosaic(store: StripeStore, acc, *, out_dir=None, units='',
                    corrections=None, bin_x=DEFAULT_BIN_X,
                    maxiter=DEFAULT_MAXITER, rtol=DEFAULT_RTOL,
                    ridge=DEFAULT_RIDGE):
    """Fit and apply; updates each input's row (stripe_rms, stripe_rows)
    and writes STRIPES_FITS to `out_dir`. Returns the fit info."""
    from roman_mast import _log
    n = len(store.items)
    if not n:
        return dict(n_inputs=0)
    if store.max_smear > 0.5:
        _log(f"destripe: rows drift up to {store.max_smear:.2f} rows along a "
             f"{store.bin_x}-px run (rolled inputs or --north-up); "
             f"--destripe-bin 1 avoids the smearing")
    p, info = fit(store, acc.grid, bin_x=bin_x, maxiter=maxiter, rtol=rtol,
                  ridge=ridge, corrections=corrections)
    for k, it in enumerate(store.items):
        fitted = p[k] != 0
        it['row'].update(
            stripe_rms=round(float(np.std(p[k][fitted])), 7)
            if fitted.any() else 0.0,
            stripe_rows=int(fitted.sum()))
    apply(store, acc, p)
    _log(f"destripe (ImDestripe): {n} input(s), {info['rows_fitted']} "
         f"row offsets fitted, rms {info['offset_rms']:.3g} {units}; CG "
         f"{info['iterations']} iteration(s), gradient "
         f"{info['norm'] / info['norm0'] if info['norm0'] else 0:.1e} of "
         f"initial ({'converged' if info['converged'] else 'NOT converged'})"
         f" [{info['seconds']:.0f} s]")
    if out_dir:
        write_offsets(os.path.join(out_dir, STRIPES_FITS), store, p, info,
                      units)
    for it in store.items:
        try:
            os.remove(it['path'])
        except OSError:
            pass
    return info


STRIPES_FITS = 'mosaic_stripes.fits'
