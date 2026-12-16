"""Paste romancal skycell coadds of one projection region into a single FITS (no resampling).

Skycells of one projection region (e.g. 261p72) share a tangent plane and pixel scale, so each cell is a
sub-array of one big grid: its offset is found by sending its pixel (0, 0) through the reference cell's
inverse WCS, and must come out whole (checked). Overlaps between neighbouring cells are weight-averaged.

usage: python paste_cells.py RC_DIR OUT.fits [--cells a,b,...]
Writes HDUs SCI (MJy/sr), WHT (summed drizzle weight), ERR, with the reference cell's TAN(-SIP) WCS shifted.
"""
import argparse, glob, numpy as np, roman_datamodels as rdm
from astropy.io import fits
from astropy.wcs import WCS

ap = argparse.ArgumentParser(); ap.add_argument("rc"); ap.add_argument("out"); ap.add_argument("--cells")
a = ap.parse_args()
files = sorted(glob.glob(f"{a.rc}/*/*_coadd.asdf"))
if a.cells:
    want = set(a.cells.split(",")); files = [f for f in files if f.split("/")[-2] in want]
print(f"{len(files)} cells")

# pass 1: offsets on the reference cell's grid
offs, shapes, ref = [], [], None
for f in files:
    with rdm.open(f) as m:
        if ref is None:
            ref = m.meta.wcs; hdr = m.meta.wcs.to_fits_sip()
        ra, dec = m.meta.wcs(0.0, 0.0, with_bounding_box=False)
        ox, oy = ref.invert(ra, dec, with_bounding_box=False)  # other cells lie outside ref's box
        shapes.append(m.data.shape)
    frac = max(abs(ox - round(ox)), abs(oy - round(oy)))
    print(f"{f.split('/')[-2]}: offset ({ox:.4f}, {oy:.4f}) frac {frac:.4f}")
    assert frac < 0.02, "cells are not on one pixel grid; resample instead"
    offs.append((int(round(ox)), int(round(oy))))
x0 = min(o[0] for o in offs); y0 = min(o[1] for o in offs)
nx = max(o[0] - x0 + s[1] for o, s in zip(offs, shapes)); ny = max(o[1] - y0 + s[0] for o, s in zip(offs, shapes))
print(f"canvas {nx} x {ny}")

S = np.zeros((ny, nx), np.float64); W = np.zeros((ny, nx), np.float64); V = np.zeros((ny, nx), np.float64)
for f, (ox, oy) in zip(files, offs):
    with rdm.open(f) as m:
        d = np.asarray(m.data, np.float64); w = np.asarray(m.weight, np.float64); e = np.asarray(m.err, np.float64)
    ok = (w > 0) & np.isfinite(d) & np.isfinite(e)
    w = np.where(ok, w, 0); d = np.where(ok, d, 0); e = np.where(ok, e, 0)
    sl = (slice(oy - y0, oy - y0 + d.shape[0]), slice(ox - x0, ox - x0 + d.shape[1]))
    S[sl] += w * d; W[sl] += w; V[sl] += (w * e) ** 2
with np.errstate(invalid="ignore", divide="ignore"):
    sci = np.where(W > 0, S / W, np.nan).astype(np.float32)
    err = np.where(W > 0, np.sqrt(V) / W, np.nan).astype(np.float32)

h = WCS(hdr); h.wcs.crpix = h.wcs.crpix - [x0, y0]
if h.sip is not None:  # SIP is relative to CRPIX, shift it too
    h.sip.crpix[0] -= x0; h.sip.crpix[1] -= y0
H = h.to_header(relax=True); H["BUNIT"] = "MJy/sr"; H["NCELLS"] = len(files)
fits.HDUList([fits.PrimaryHDU(sci, H, name="SCI"), fits.ImageHDU(W.astype(np.float32), H, name="WHT"),
              fits.ImageHDU(err, H, name="ERR")]).writeto(a.out, overwrite=True)
print("wrote", a.out)
