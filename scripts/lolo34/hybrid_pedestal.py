"""Hybrid pedestal shape for a pass without dithers (1024 pass 27): the pass 34
3-dither lamp shape (fine structure, no sky holes) times a smooth quadratic
refitted on this pass's own sky, per LED level.

Input: a roman-lolo run made with --pedestal-shape-file <pass 34 shape>, whose
delta_minus_pedestal_counts<N>.fits = Delta - amp*shape34. Per level:
  q(x,y) = robust quadratic fit of  resid / (P_median * shape34)  on 64-px cell medians
  shape_new = shape34 * (1 + q)
Writes a file in export_pedestal.py's format (SHAPE, LEVEL_SHAPES with LEVELS),
so it goes straight back into roman-lolo --pedestal-shape-file.
usage: python scripts/lolo34/hybrid_pedestal.py RUN_PED34 PEDREF34 OUT_DIR SCA"""
import glob, json, os, sys
import numpy as np
from astropy.io import fits

run, ref, out, sca = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
os.makedirs(out, exist_ok=True)
src = f'{ref}/lamp_shape_F106_LED3_sca{sca:02d}.fits'
h = fits.open(src)
shape34 = h['SHAPE'].data.astype(np.float64)
lev34 = dict(zip([int(c) for c in h['LEVEL_SHAPES'].header['LEVELS'].split(',')],
                 h['LEVEL_SHAPES'].data.astype(np.float64)))
n = h['SHAPE_CELLS'].data.shape[0]; cell = shape34.shape[0] // n
cc = (np.arange(n) + 0.5) * cell - 0.5
Y, X = np.meshgrid(cc, cc, indexing='ij')
u, v = X / 2044 - 1, Y / 2044 - 1           # -1..1
basis = lambda u, v: np.stack([np.ones_like(u), u, v, u * u, v * v, u * v], -1)
fitj = json.load(open(glob.glob(f'{run}/*/sca_{sca:02d}/fit.json')[0]))
Pmed = {l['counts']: l['P_median'] for l in fitj['levels']}

new_lev, info = {}, {}
for c in sorted(Pmed):
    r = fits.getdata(glob.glob(f'{run}/*/sca_{sca:02d}/delta_minus_pedestal_counts{c}.fits')[0]).astype(np.float64)
    rc = np.nanmedian(r[:n * cell, :n * cell].reshape(n, cell, n, cell), axis=(1, 3))
    sc = lev34.get(c, h['SHAPE_CELLS'].data.astype(np.float64))
    y = rc / (Pmed[c] * sc)
    ok = np.isfinite(y)
    A = basis(u, v)
    for _ in range(5):                       # 3-sigma clipped least squares
        co = np.linalg.lstsq(A[ok], y[ok], rcond=None)[0]
        res = y - A @ co
        s = 1.4826 * np.nanmedian(np.abs(res[ok]))
        ok = np.isfinite(y) & (np.abs(res) < 3 * s)
    q = A @ co
    new_lev[c] = sc * (1 + q)
    info[c] = (100 * np.nanstd(y), 100 * np.nanstd(y - q), ok.mean())
    print(f'SCA {sca:02d} LED {c}: residual rms {info[c][0]:.3f} % of P -> {info[c][1]:.3f} % '
          f'after quadratic (kept {100 * info[c][2]:.0f} % of cells), coeffs {np.round(100 * co, 3)} %')

# full-res SHAPE: pass 34 SHAPE times the LED-1200 correction (highest level here)
cmax = max(new_lev)
yy = (np.arange(shape34.shape[0]) / 2044 - 1)
U, V = np.meshgrid(yy, yy)                   # U = x, V = y
r = fits.getdata(glob.glob(f'{run}/*/sca_{sca:02d}/delta_minus_pedestal_counts{cmax}.fits')[0])
cof = np.linalg.lstsq(basis(u, v).reshape(-1, 6),
                      (new_lev[cmax] / lev34.get(cmax, h['SHAPE_CELLS'].data) - 1).ravel(),
                      rcond=None)[0]
full = shape34 * (1 + basis(U, V) @ cof)
lv = sorted(new_lev)
ph = fits.PrimaryHDU()
ph.header['ORIGIN'] = 'roman-mast-tools scripts/lolo34/hybrid_pedestal.py'
ph.header['SRC34'] = os.path.basename(src)
for c in lv:
    ph.header[f'RMS{c}'] = (round(info[c][0], 4), '% resid/P with pass-34 shape alone')
    ph.header[f'RMSQ{c}'] = (round(info[c][1], 4), '% resid/P after quadratic')
hl = fits.HDUList([ph, fits.ImageHDU(full.astype(np.float32), name='SHAPE'),
                   fits.ImageHDU(np.array([new_lev[c] for c in lv], np.float32), name='LEVEL_SHAPES')])
hl['LEVEL_SHAPES'].header['LEVELS'] = ','.join(map(str, lv))
hl.writeto(f'{out}/lamp_shape_F106_LED3_sca{sca:02d}.fits', overwrite=True)
