"""Quick look of an l3deep mosaic: keep vs tilesky, hard stretch, + nvis. usage: quicklook.py BASE OUT.png [BIN]"""
import sys, numpy as np
from astropy.io import fits
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.size': 9})
base, out = sys.argv[1:3]; b = int(sys.argv[3]) if len(sys.argv) > 3 else 16
def rd(k):
    a = fits.getdata(f'{base}_{k}.fits', memmap=True)
    H, W = (a.shape[0] // b) * b, (a.shape[1] // b) * b
    rows = []
    for r in range(0, H, b * 64):
        blk = np.asarray(a[r:min(r + b * 64, H), :W], np.float32)
        rows.append(np.nanmedian(blk.reshape(-1, b, W // b, b), axis=(1, 3)))
    return np.vstack(rows)
k, t, n = rd('keep'), rd('tilesky'), rd('nvis')
fig, ax = plt.subplots(1, 3, figsize=(17, 5.6), constrained_layout=True)
for a_, img, ttl in [(ax[0], k, 'keep (MAST sky)'), (ax[1], t, 'tilesky (visit sky levels removed)')]:
    s = np.nanmedian(img); sig = 1.4826 * np.nanmedian(np.abs(img - s))
    a_.imshow(img, origin='lower', cmap='gray', vmin=s - 3 * sig, vmax=s + 8 * sig)
    a_.set_title(f'{ttl}\nmedian {s:.4f} MJy/sr, block-median spread {sig * 1e3:.2f}e-3 ({100 * sig / s:.2f} %)')
im = ax[2].imshow(n, origin='lower', cmap='viridis'); ax[2].set_title('visits per pixel'); fig.colorbar(im, ax=ax[2], shrink=0.8)
for a_ in ax: a_.set_xticks([]); a_.set_yticks([])
fig.suptitle(f'{base.split("/")[-1]}  (bin {b} of 0.11"/px, hard stretch −3…+8σ of {b}-px block medians)')
fig.savefig(out, dpi=100); print(out)
