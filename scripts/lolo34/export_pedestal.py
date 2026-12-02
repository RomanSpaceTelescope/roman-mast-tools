"""Reference lamp-pedestal shape per SCA (1024 pass 34, F106, LED 3) from all 3 dithers.
Per (level, pointing): Δ = mean(on) − mean(off), sources of THAT pointing masked, 64-px cell
medians, ÷ median → shape. Per level: median over pointings. Combined: weighted mean over
levels (weight ∝ pedestal, i.e. 1/variance of the normalized shape). Full-res = bilinear.
usage: python scripts/lolo34/export_pedestal.py RUN_DIR OUT_DIR SCA"""
import os, sys
import numpy as np
from astropy.io import fits
from scipy import ndimage
sys.path.insert(0, os.getcwd())
import roman_lolo_fit as L

run, od, SCA = sys.argv[1], sys.argv[2], int(sys.argv[3])
CELL = 64; NC = 4088 // CELL; LEV = [60, 300, 600, 1200, 3000]
os.makedirs(od, exist_ok=True)
infos = L.read_inventory(f'{run}/lolo_files.csv')
sets = {s.label: s for s in L.find_sets(infos)}
rd = lambda f: L.read_arrays(f, None, 'data')

def cells(img, mask):
    a = np.where(mask, np.nan, img)[:NC * CELL, :NC * CELL].reshape(NC, CELL, NC, CELL).transpose(0, 2, 1, 3).reshape(NC, NC, -1)
    n = np.isfinite(a).sum(-1)
    with np.errstate(all='ignore'):
        m = np.nanmedian(a, -1)
    m[n < 0.3 * CELL * CELL] = np.nan
    return m, n

def fill(c):
    bad = ~np.isfinite(c)
    if not bad.any(): return c
    idx = ndimage.distance_transform_edt(bad, return_distances=False, return_indices=True)
    return c[tuple(idx)]

def up(c):
    # bilinear between cell centres; edges held flat
    yc = (np.arange(NC) + 0.5) * CELL - 0.5
    pix = np.arange(4088)
    fy = np.clip(np.interp(pix, yc, np.arange(NC)), 0, NC - 1)
    Y, X = np.meshgrid(fy, fy, indexing='ij')
    return ndimage.map_coordinates(fill(c), [Y, X], order=1, mode='nearest').astype(np.float32)

shape = {c: [] for c in LEV}; Pmed = {c: [] for c in LEV}; nmask = {}
for p in (1, 2, 3):
    ls = sets[f'0102406034001002001_f106_p{p}']
    O = [rd(f) for f in ls.exposures(ls.off_visit, SCA)]
    Om = (O[0][0] + O[1][0]) / 2; Oe = np.hypot(O[0][1], O[1][1]) / 2
    bad = L.bad_mask(O[0][2], O[1][2]) | ~np.isfinite(Om)
    src, sky = L.source_mask(Om, Oe, bad, nsig=3.0, grow=4)
    nmask[p] = float((src | bad).mean())
    for v in ls.on_visits:
        fl = ls.exposures(v, SCA)
        if len(fl) < 2 or fl[0].counts not in LEV: continue
        N = [rd(f) for f in fl]
        D = (N[0][0] + N[1][0]) / 2 - Om
        m = src | bad | L.bad_mask(N[0][2], N[1][2]) | ~np.isfinite(D)
        cc, _ = cells(D, m); med = np.nanmedian(cc)
        shape[fl[0].counts].append(cc / med); Pmed[fl[0].counts].append(med)
        del N, D
    del O
lev_shape = np.stack([np.nanmedian(np.stack(shape[c]), 0) for c in LEV])           # (5, NC, NC)
w = np.array([np.mean(Pmed[c]) for c in LEV])
W = np.where(np.isfinite(lev_shape), w[:, None, None], 0)
comb = np.nansum(np.nan_to_num(lev_shape) * W, 0) / np.where(W.sum(0) > 0, W.sum(0), np.nan)
comb /= np.nanmedian(comb)
# uncertainty of the combined cells: scatter of the 15 (level, pointing) shapes, weighted
allS = np.stack([s / np.nanmedian(comb * 0 + s) for c in LEV for s in shape[c]])
allW = np.array([Pmed_c for c in LEV for Pmed_c in Pmed[c]])
res = allS - comb[None]
var = np.nansum(allW[:, None, None] * res ** 2, 0) / np.nansum(np.where(np.isfinite(res), allW[:, None, None], 0), 0)
neff = np.sum(np.isfinite(res), 0)
err = np.sqrt(var / np.maximum(neff - 1, 1))
lev_dev = [100 * float(np.nanstd(lev_shape[i] / comb - 1)) for i in range(len(LEV))]

h = fits.Header()
h['TELESCOP'] = 'ROMAN'; h['INSTRUME'] = 'WFI'; h['DETECTOR'] = f'WFI{SCA:02d}'; h['SCA'] = SCA
h['FILTER'] = 'F106'; h['LED'] = '3'; h['PROGRAM'] = '01024'; h['PASS'] = 34
h['CONTENT'] = ('LAMP_SHAPE', 'RCS lamp pedestal shape, median = 1')
h['CELL'] = (CELL, 'px, cell size of the measurement grid')
h['NPOINT'] = (3, 'telescope pointings combined (sources masked per pointing)')
h['METHOD'] = '64px cell median of on-off, /median, median over pointings, P-weighted mean over levels'
h['INPUT'] = 'archive romancal L2 (data), 0102406034001002001..007001'
for c, pm in zip(LEV, w):
    h[f'PED{c}'] = (round(float(pm), 4), f'DN/s median pedestal, LED counts {c}')
for c, d in zip(LEV, lev_dev):
    h[f'DEV{c}'] = (round(d, 4), f'% rms of level-{c} shape / combined - 1')
for p in (1, 2, 3):
    h[f'MASKP{p}'] = (round(nmask[p], 4), f'masked fraction, pointing {p}')
h['NEMPTY'] = (int(np.sum(~np.isfinite(comb))), 'cells with no sky at any pointing (filled nearest)')
h['DATE'] = '2026-11-20'; h['ORIGIN'] = 'roman-mast-tools scripts/lolo34/export_pedestal.py'
h['COMMENT'] = 'Pedestal model for LED counts N: PED<N> * SHAPE (DN/s). Full-res = bilinear between cell centres.'
hl = fits.HDUList([fits.PrimaryHDU(header=h),
                   fits.ImageHDU(up(comb), name='SHAPE'),
                   fits.ImageHDU(comb.astype(np.float32), name='SHAPE_CELLS'),
                   fits.ImageHDU(err.astype(np.float32), name='ERR_CELLS'),
                   fits.ImageHDU((neff).astype(np.int16), name='N_CELLS'),
                   fits.ImageHDU(lev_shape.astype(np.float32), name='LEVEL_SHAPES')])
hl['LEVEL_SHAPES'].header['LEVELS'] = ','.join(map(str, LEV))
out = f'{od}/lamp_shape_F106_LED3_sca{SCA:02d}.fits'
hl.writeto(out, overwrite=True)
print(f'SCA {SCA:02d}: wrote {out}; median err {100 * np.nanmedian(err):.4f} %, level dev {np.round(lev_dev, 4)} %, '
      f'empty cells {h["NEMPTY"]}, ped {np.round(w, 2)}')
