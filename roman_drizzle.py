"""Sub-pixel dither stacks on an oversampled grid (drizzle), for
`roman-fits --stack --stack-oversample N`.

Roman's 0.11" pixels undersample the PSF (FWHM ≈ 1 px at F146, under 1 px
in the blue filters). Exposures dithered by fractions of a pixel sample the
same sky at different pixel phases, so together they can be combined onto a
finer grid. This module does that with the drizzle algorithm (Fruchter &
Hook 2002): every input pixel is shrunk by `pixfrac`, mapped onto the
output grid and spread over the output pixels it overlaps, weighted by the
overlap area.

Grid
----
The output is the reference exposure's own SCA grid (the one
`roman_stack.stack_exposures_reproject` builds, padding included) with
every native pixel split into N × N sub-pixels, optionally cut to a box.
Native output-grid coordinate X (0-based, pixel centres at integers) and
fine pixel K are related by K = (X - x0 + 0.5) · N - 0.5, with x0 the
box's first native column.

Mapping and registration
------------------------
Input pixel → sky through the input's gwcs → reference pixel through the
reference gwcs.invert, evaluated on a 32-px grid and bilinearly upsampled
(as in roman_stack). The registration correction roman_stack measures for
the pair (a `_Shift`: the input's stars sit at X + d(X) after the WCS
mapping) is removed here: X ← X - d(X).

Kernel
------
The "turbo" square kernel: the shrunken input pixel is treated as an
axis-aligned square of side pixfrac · N · s fine pixels (s = the input's
pixel size on the output grid, ≈ 1 for the same detector), and its overlap
with output pixel (i, j) is the product of the 1-D overlaps. This ignores
the small roll between dithers of one visit (≪ 0.01°) and the change of
pixel shape across the SCA (≈ 1 %), and is what DrizzlePac uses by default.

Values
------
SCI = Σ w a d / Σ w a, with a the overlap area, d the input value (DN/s)
and w = W · m, W the input's scalar weight (`roman_stack._reduce_dm`) and m
its pixel mask (0 for bad-pixel DQ bits, `roman_fits.STACK_BAD_BITS`).

JUMP_DET pixels are used at full weight here, unlike the native stack's
1e-10 tie-break. On 1055 SCA 2 (M13) the flag is set on 44 % of pixels at
50-200 DN/s and 82 % at 200-1000 DN/s, i.e. on most star pixels, and
whether it fires depends on where the star falls in the pixel. With the
tie-break, each output pixel was built from a phase-dependent subset of
the inputs: lumpy stars, a weight map varying by 92 % (p5-p95) and
aperture fluxes 16 % off. The L2 ramp fit already splits the ramp at a
detected jump, so the flagged slope is usable.

SCI is a surface brightness in DN/s per *native* pixel area, so
the numbers match the native stack; sum over an aperture and divide by N²
for DN/s. ERR = sqrt(Σ (w a)² var) / Σ w a (correlated noise between
neighbouring output pixels not included). WHT = Σ w a, NEXP = exposures
touching the pixel, DQ = DO_NOT_USE where nothing landed.
"""

from __future__ import annotations

import csv
import math
import os
from typing import Optional

import numpy as np
from astropy.io import fits

from roman_mast import _log

_DO_NOT_USE = 1
_STRIP_ROWS = 64        # input rows per scatter block (bounds temp memory)


def _overlap(c: np.ndarray, h: float, i: np.ndarray) -> np.ndarray:
    """1-D overlap of [c - h, c + h] with pixel i = [i - 0.5, i + 0.5]."""
    return np.clip(np.minimum(c + h, i + 0.5) - np.maximum(c - h, i - 0.5),
                   0.0, None)


def scale_sip_header(hdr: fits.Header, scale: int, x0: float = 0.0,
                     y0: float = 0.0) -> fits.Header:
    """FITS SIP header of a grid whose pixel K is native pixel
    (K + 0.5) / scale - 0.5 + x0 (same for y).

    With u = scale · u_native about the reference pixel: CD / scale, SIP
    A_p_q · scale^(1-p-q) (and the same for B, AP, BP), CRPIX moved.
    """
    h = hdr.copy()
    for ax, off in ((1, x0), (2, y0)):
        c = float(h[f'CRPIX{ax}'])
        h[f'CRPIX{ax}'] = (c - 1.0 - off + 0.5) * scale - 0.5 + 1.0
    if 'CD1_1' in h:
        for k in ('CD1_1', 'CD1_2', 'CD2_1', 'CD2_2'):
            if k in h:
                h[k] = float(h[k]) / scale
    else:
        for ax in (1, 2):
            if f'CDELT{ax}' in h:
                h[f'CDELT{ax}'] = float(h[f'CDELT{ax}']) / scale
    for pre in ('A', 'B', 'AP', 'BP'):
        order = h.get(f'{pre}_ORDER')
        if order is None:
            continue
        for p in range(int(order) + 1):
            for q in range(int(order) + 1 - p):
                k = f'{pre}_{p}_{q}'
                if k in h:
                    h[k] = float(h[k]) * scale ** (1 - p - q)
    for k in ('PIXAR_SR', 'PIXAR_A2'):
        if k in h:
            try:
                h[k] = float(h[k]) / scale ** 2
            except (TypeError, ValueError):
                pass
    return h


class Drizzle:
    """Oversampled accumulators for one output SCA (`roman_stack._Output`),
    memory-mapped in the stack's scratch dir.

    `box` = (x0, x1, y0, y1) in output-grid pixels (padding included,
    end-exclusive); None = the whole grid.
    """

    def __init__(self, out, scale: int, pixfrac: float, scratch: str,
                 box=None):
        self.out = out
        self.s = int(scale)
        self.pixfrac = float(pixfrac)
        if box is None:
            box = (0, out.n, 0, out.n)
        x0, x1, y0, y1 = (int(v) for v in box)
        x0, y0 = max(x0, 0), max(y0, 0)
        x1, y1 = min(x1, out.n), min(y1, out.n)
        if x1 <= x0 or y1 <= y0:
            raise ValueError(f"box {box} misses the {out.n}-px grid")
        self.box = (x0, x1, y0, y1)
        self.nx = (x1 - x0) * self.s
        self.ny = (y1 - y0) * self.s
        shape = (self.ny, self.nx)

        def mm(name, dtype):
            return np.lib.format.open_memmap(
                os.path.join(scratch, f'drz{out.sca:02d}_{name}.npy'),
                mode='w+', dtype=dtype, shape=shape)

        self._mm = mm
        self._scratch = scratch

        self.sum_wa = mm('sum_wa', np.float32)
        self.sum_wad = mm('sum_wad', np.float32)
        self.sum_w2a2v = mm('sum_w2a2v', np.float32)
        self.nexp = mm('nexp', np.int16)
        self.rows: list = []

    # -- mapping -----------------------------------------------------------

    def _coarse(self, inp, shift, identity):
        """(cx, cy, X, Y): coarse sample positions in the input array and
        their native output-grid coordinates, registration removed."""
        from roman_stack import _axis_samples

        ny, nx = inp.data.shape
        cx, cy = _axis_samples(0, nx), _axis_samples(0, ny)
        gx, gy = np.meshgrid(cx, cy)
        if identity:
            return cx, cy, gx + self.out.pad, gy + self.out.pad
        ra, dec = inp.gwcs(gx + inp.origin[0], gy + inp.origin[1],
                           with_bounding_box=False)
        X, Y = self.out.gwcs.invert(ra, dec, with_bounding_box=False)
        X = np.asarray(X, float) + self.out.pad
        Y = np.asarray(Y, float) + self.out.pad
        if shift is not None:
            # Stars of this input sit at X + d(X) on the WCS map; solve
            # Xc + d(Xc) = X (d is affine with a tiny gradient).
            Xc, Yc = X.copy(), Y.copy()
            for _ in range(3):
                dx, dy = shift(Xc, Yc)
                Xc, Yc = X - dx, Y - dy
            X, Y = Xc, Yc
        return cx, cy, X, Y

    # -- scatter -----------------------------------------------------------

    def add(self, inp, shift=None, identity=False) -> Optional[dict]:
        """Drizzle one input (`roman_stack._Input`, full or cropped) onto the
        grid. `shift` is the registration correction roman_stack applied to
        the pair; `identity` marks the reference exposure's own SCA.
        Returns the row written to drizzle_inputs.csv, or None if the input
        misses the box."""
        from roman_stack import _lin_matrix

        s = self.s
        x0, x1, y0, y1 = self.box
        cx, cy, X, Y = self._coarse(inp, shift, identity)

        # Pixel size of the input on the output grid (native units).
        if identity:
            size = 1.0
        else:
            jx = np.diff(X, axis=1) / np.diff(cx)[None, :]
            jy = np.diff(Y, axis=0) / np.diff(cy)[:, None]
            kx = np.diff(X, axis=0) / np.diff(cy)[:, None]
            ky = np.diff(Y, axis=1) / np.diff(cx)[None, :]
            det = jx[:-1, :] * jy[:, :-1] - kx[:, :-1] * ky[:-1, :]
            size = float(np.sqrt(np.median(np.abs(det))))
        h = 0.5 * self.pixfrac * s * size          # drop half-width, fine px
        reach = int(math.ceil(h + 0.5))

        # Coarse rows / columns that land on the box (one coarse cell of
        # margin so the upsampled map covers every pixel that can reach it).
        m = 2.0
        on = ((X > x0 - m) & (X < x1 + m) & (Y > y0 - m) & (Y < y1 + m))
        if not on.any():
            return None
        rws = np.where(on.any(axis=1))[0]
        cls = np.where(on.any(axis=0))[0]
        r0, r1 = max(rws[0] - 1, 0), min(rws[-1] + 1, len(cy) - 1)
        c0, c1 = max(cls[0] - 1, 0), min(cls[-1] + 1, len(cx) - 1)
        ia0, ia1 = int(cx[c0]), int(cx[c1]) + 1
        mx = _lin_matrix(np.arange(ia0, ia1, dtype=float), cx[c0:c1 + 1])
        Xc, Yc = X[r0:r1 + 1, c0:c1 + 1], Y[r0:r1 + 1, c0:c1 + 1]
        cyc = cy[r0:r1 + 1]

        touched = np.zeros((self.ny, self.nx), dtype=bool)
        n_used = 0
        W = float(inp.weight)
        for ja in range(int(cy[r0]), int(cy[r1]) + 1, _STRIP_ROWS):
            jb = min(ja + _STRIP_ROWS, int(cy[r1]) + 1)
            my = _lin_matrix(np.arange(ja, jb, dtype=float), cyc)
            K = ((my @ Xc @ mx.T) - x0 + 0.5) * s - 0.5
            L = ((my @ Yc @ mx.T) - y0 + 0.5) * s - 0.5
            w = W * inp.mask[ja:jb, ia0:ia1]
            ok = ((w > 0) & (K > -h - 0.5) & (K < self.nx - 0.5 + h)
                  & (L > -h - 0.5) & (L < self.ny - 0.5 + h))
            if not ok.any():
                continue
            K, L, w = K[ok], L[ok], w[ok]
            d = inp.data[ja:jb, ia0:ia1][ok].astype(np.float64)
            v = inp.var[ja:jb, ia0:ia1][ok].astype(np.float64)
            n_used += int(ok.sum())
            ci = np.rint(K).astype(np.int64)
            cj = np.rint(L).astype(np.int64)
            lo = max(int(cj.min()) - reach, 0)
            hi = min(int(cj.max()) + reach + 1, self.ny)
            size_win = (hi - lo) * self.nx
            acc_wa = np.zeros(size_win)
            acc_wad = np.zeros(size_win)
            acc_v = np.zeros(size_win)
            for dj in range(-reach, reach + 1):
                jj = cj + dj
                oy = _overlap(L, h, jj)
                iny = (oy > 0) & (jj >= lo) & (jj < hi)
                if not iny.any():
                    continue
                for di in range(-reach, reach + 1):
                    ii = ci + di
                    a = _overlap(K, h, ii) * oy
                    sel = iny & (a > 0) & (ii >= 0) & (ii < self.nx)
                    if not sel.any():
                        continue
                    idx = (jj[sel] - lo) * self.nx + ii[sel]
                    wa = w[sel] * a[sel]
                    acc_wa += np.bincount(idx, wa, size_win)
                    acc_wad += np.bincount(idx, wa * d[sel], size_win)
                    acc_v += np.bincount(idx, wa * wa * v[sel], size_win)
            shp = (hi - lo, self.nx)
            self.sum_wa[lo:hi] += acc_wa.reshape(shp).astype(np.float32)
            self.sum_wad[lo:hi] += acc_wad.reshape(shp).astype(np.float32)
            self.sum_w2a2v[lo:hi] += acc_v.reshape(shp).astype(np.float32)
            touched[lo:hi] |= acc_wa.reshape(shp) > 0
        if not n_used:
            return None
        self.nexp[...] += touched
        del touched

        # Pixel phase at the box centre: where an input pixel centre lands
        # within the native output pixel (0 = centred).
        xc, yc = (x0 + x1 - 1) / 2.0, (y0 + y1 - 1) / 2.0
        k = np.unravel_index(np.argmin(np.hypot(X - xc, Y - yc)), X.shape)
        px = float(X[k] - np.rint(X[k]))
        py = float(Y[k] - np.rint(Y[k]))
        row = dict(visit_id=inp.exp.visit_id, exposure=inp.exp.exposure,
                   in_sca=inp.sca, out_sca=self.out.sca,
                   phase_x=round(px, 4), phase_y=round(py, 4),
                   registered=shift is not None,
                   pixel_size=round(size, 5), n_pixels=n_used)
        self.rows.append(row)
        return row

    # -- output ------------------------------------------------------------

    def summary(self) -> dict:
        """Phase cells filled, holes, weight-map ripple over the box."""
        s = self.s
        cells = set()
        for r in self.rows:
            # Cells centred on the ideal phases k / s (0, ±1/2 for s = 2).
            cells.add((int(np.rint(r['phase_x'] * s)) % s,
                       int(np.rint(r['phase_y'] * s)) % s))
        # Ignore a 2-native-pixel frame (input edges, dither-shift slivers).
        e = 2 * s
        core = self.sum_wa[e:-e or None, e:-e or None]
        n_hole, vals = 0, []
        for j in range(0, core.shape[0], 512):
            blk = np.asarray(core[j:j + 512])
            n_hole += int((blk <= 0).sum())
            vals.append(blk[blk > 0][::7])
        vals = np.concatenate(vals) if vals else np.zeros(0)
        rel = np.nan
        if vals.size:
            med = float(np.median(vals))
            if med > 0:
                p5, p95 = np.percentile(vals, [5, 95])
                rel = float((p95 - p5) / med)
        return dict(n_inputs=len(self.rows), phase_cells=len(cells),
                    phase_cells_total=s * s,
                    hole_frac=n_hole / core.size if core.size else np.nan,
                    wht_p5_p95_over_median=rel)

    def write(self, path: str, header: fits.Header, *, compress=False,
              overwrite=True, extra=()) -> dict:
        import shutil

        x0, x1, y0, y1 = self.box
        # In row blocks onto scratch memmaps: a whole SCA at x2 is 67 Mpx,
        # and five full-size arrays at once would not fit in a few GB.
        sci, err = self._mm('sci', np.float32), self._mm('err', np.float32)
        dq = self._mm('dq', np.uint8)
        wht = self.sum_wa
        for j in range(0, self.ny, 512):
            w = np.asarray(wht[j:j + 512])
            ok = w > 0
            with np.errstate(divide='ignore', invalid='ignore'):
                sci[j:j + 512] = np.where(ok, self.sum_wad[j:j + 512] / w, np.nan)
                err[j:j + 512] = np.where(
                    ok, np.sqrt(self.sum_w2a2v[j:j + 512]) / w, np.nan)
            dq[j:j + 512] = np.where(ok, 0, _DO_NOT_USE)
        nexp = self.nexp
        info = self.summary()

        hdr = scale_sip_header(header, self.s, x0, y0)
        for k, v, c in extra:
            hdr[k] = (v, c)
        hdr['STKMETH'] = ('drizzle', 'roman-fits --stack method')
        hdr['OVERSAMP'] = (self.s, 'Fine pixels per native pixel (each axis)')
        hdr['PIXFRAC'] = (self.pixfrac, 'Drizzle drop size / input pixel')
        hdr['DRZKERN'] = ('turbo', 'Drizzle kernel (axis-aligned square)')
        pad = self.out.pad
        hdr['DRZBOX'] = (f'{x0 - pad}:{x1 - pad},{y0 - pad}:{y1 - pad}',
                         'Box x0:x1,y0:y1 in reference SCA pixels')
        hdr['BUNIT'] = ('DN/s', 'per native pixel area (surface brightness)')
        hdr['PHASECEL'] = (info['phase_cells'],
                           f"of {self.s * self.s} sub-pixel phase cells hit")
        hdr['NEXPMAX'] = (int(nexp.max()) if nexp.size else 0,
                          'Most exposures on any pixel')
        kw = dict(compression_type='RICE_1', tile_shape=(256, 256))
        if compress:
            hdul = fits.HDUList([
                fits.PrimaryHDU(),
                fits.CompImageHDU(data=sci, header=hdr, **kw),
                fits.CompImageHDU(data=err, name='ERR', **kw),
                fits.CompImageHDU(data=dq, name='DQ'),
                fits.CompImageHDU(data=nexp, name='NEXP'),
                fits.CompImageHDU(data=wht, name='WHT', **kw),
            ])
        else:
            hdul = fits.HDUList([
                fits.PrimaryHDU(data=sci, header=hdr),
                fits.ImageHDU(data=err, name='ERR'),
                fits.ImageHDU(data=dq, name='DQ'),
                fits.ImageHDU(data=nexp, name='NEXP'),
                fits.ImageHDU(data=wht, name='WHT'),
            ])
        # Not roman_fits._write_hdulist: it serialises the file in RAM
        # (1.2 GB for a whole SCA at x2). astropy streams from the memmaps
        # into scratch; the copy is still one sequential open/write/close,
        # which is what S3-mounted output dirs need.
        if os.path.exists(path) and not overwrite:
            raise FileExistsError(f"{path} exists (overwrite=False)")
        tmp = os.path.join(self._scratch, f'drz{self.out.sca:02d}_out.fits')
        hdul.writeto(tmp, overwrite=True)
        hdul.close()
        if os.path.exists(path):
            os.remove(path)
        shutil.copyfile(tmp, path)
        os.remove(tmp)
        _log(f"  SCA {self.out.sca:02d}: wrote {path}  ({self.nx}x{self.ny}, "
             f"x{self.s}, pixfrac {self.pixfrac:g}; phase cells "
             f"{info['phase_cells']}/{self.s * self.s}, holes "
             f"{info['hole_frac'] * 100:.2f}%, weight p5-p95 "
             f"{info['wht_p5_p95_over_median'] * 100:.0f}% of median)")
        return info


def write_inputs_csv(path: str, rows) -> None:
    rows = list(rows)
    if not rows:
        return
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def plot_phases(path: str, rows, scale: int, title: str = '') -> None:
    """Where each input's pixel centres land inside a native pixel (at the
    box centre), with the N × N sub-pixel cells drawn, each centred on an
    ideal phase k / N (cells wrap around the ±0.5 edges). Empty cells are
    where the oversampled grid has no direct measurement."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    rows = list(rows)
    if not rows:
        return
    fig, ax = plt.subplots(figsize=(4.6, 4.6), dpi=130)
    # Cell edges, half-way between ideal phases.
    for v in ((np.arange(scale) + 0.5) / scale + 0.5) % 1.0 - 0.5:
        ax.axvline(v, color='0.85', lw=0.8, zorder=0)
        ax.axhline(v, color='0.85', lw=0.8, zorder=0)
    reg = [r for r in rows if r['registered']]
    wcs = [r for r in rows if not r['registered']]
    if reg:
        ax.scatter([r['phase_x'] for r in reg], [r['phase_y'] for r in reg],
                   s=28, color='#2a6fdb', edgecolor='white', linewidth=0.8,
                   label=f'registered ({len(reg)})', zorder=3)
    if wcs:
        ax.scatter([r['phase_x'] for r in wcs], [r['phase_y'] for r in wcs],
                   s=28, facecolor='none', edgecolor='#2a6fdb', linewidth=1.2,
                   label=f'reference / WCS only ({len(wcs)})', zorder=3)
    ax.set_xlim(-0.5, 0.5)
    ax.set_ylim(-0.5, 0.5)
    ax.set_aspect('equal')
    ax.set_xlabel('x phase (native px)')
    ax.set_ylabel('y phase (native px)')
    ax.set_title(title, fontsize=9)
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.14), ncol=2,
              fontsize=8, frameon=False)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
