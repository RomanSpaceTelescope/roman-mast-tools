"""Quick unsharp-mask test on one roman-mosaic tile (1084 F158).
Recipe from notes/orion1083_gigaviewer_color_match_2026-12-07.md §6:
display L -> L' = L + a*(L - G_sigma L), applied after the stretch."""
import sys, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from astropy.io import fits
from scipy.ndimage import gaussian_filter
plt.rcParams["font.family"] = "serif"
tile, out = sys.argv[1], sys.argv[2]
with fits.open(tile) as h:
    hdu = next(x for x in h if x.data is not None and x.data.ndim == 2)
    d = hdu.data.astype(np.float32)
ok = np.isfinite(d) & (d != 0)
print("tile", tile, d.shape, "valid frac", ok.mean())
sky = np.median(d[ok]); rms = 1.4826*np.median(np.abs(d[ok]-sky))
x = np.where(ok, d - sky, 0) / rms
L = np.arcsinh(x/3) / np.arcsinh(2000/3)            # display luminance, sky ~0
L = np.clip(L, -0.02, 1)

def usm(L, s, a):
    w = gaussian_filter(ok.astype(np.float32), s)   # normalised blur ignores gaps
    g = gaussian_filter(np.where(ok, L, 0), s) / np.maximum(w, 1e-3)
    return np.clip(L + a*(L - g), 0, 1)

variants = [("stretch only", L), ("USM σ=200 px (22″), a=1", usm(L, 200, 1.0)),
            ("USM σ=25 px (2.7″), a=1", usm(L, 25, 1.0))]
ny, nx = L.shape
# zoom on brightest extended-ish region: max of smoothed image
sm = gaussian_filter(L, 30); cy, cx = np.unravel_index(np.argmax(sm), sm.shape)
z = 400; ys = slice(max(cy-z, 0), cy+z); xs = slice(max(cx-z, 0), cx+z)
fig, ax = plt.subplots(2, 3, figsize=(15, 10.5))
for i, (t, im) in enumerate(variants):
    ax[0, i].imshow(im, origin="lower", cmap="gray", vmin=0, vmax=0.6)
    ax[0, i].set_title(t); ax[0, i].add_patch(plt.Rectangle((xs.start, ys.start), 2*z, 2*z, fill=False, ec="r"))
    ax[1, i].imshow(im[ys, xs], origin="lower", cmap="gray", vmin=0, vmax=0.6,
                    extent=(xs.start, xs.stop, ys.start, ys.stop))
    ax[1, i].set_title("zoom (800×800 px)")
fig.suptitle(f"1084 F158 tile {tile.split('/')[-1]}  (asinh stretch, then unsharp mask on display luminance)")
fig.tight_layout(); fig.savefig(out, dpi=110); print("wrote", out)
