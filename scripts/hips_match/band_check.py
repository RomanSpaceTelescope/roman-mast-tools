"""North-up per-filter sky view of our HiPS (HM_CFG), stretched around the sky, to find
which filter makes banding / colour gradients in a colour composite.
usage: band_check.py RA DEC FOV_DEG NPX ORDER OUT.png"""
import sys, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, 'scripts/hips_match'); import common as C
ra0, de0, fov, npx = map(float, sys.argv[1:5]); o = int(sys.argv[5]); out = sys.argv[6]
r, d, w = C.tan_grid(ra0, de0, fov, int(npx))
S = C.sample(r, d, o, {f: (lambda o, n, f=f: C.read_ours(f, o, n)) for f in C.OURS})
plt.rcParams['font.family'] = 'serif'
fs = list(C.OURS); fig, ax = plt.subplots(1, len(fs), figsize=(4.6*len(fs), 5.4))
for a, f in zip(ax, fs):
    im = S[f]; sky = np.nanmedian(im); mad = 1.4826*np.nanmedian(np.abs(im - sky))
    from scipy.ndimage import median_filter
    sm = median_filter(np.nan_to_num(im, nan=sky), 9); sm[~np.isfinite(im)] = np.nan
    m = a.imshow(100*(sm/sky - 1), origin='lower', cmap='RdBu_r', vmin=-6, vmax=6)
    a.set_title(f'{f}: sky {sky:.3f} MJy/sr'); a.set_xticks([]); a.set_yticks([])
    plt.colorbar(m, ax=a, fraction=.046, label='% from median sky (9-px median)')
fig.suptitle(f'{C.CFG["name"] if hasattr(C, "CFG") else ""}  north up, east left, {fov*60:.0f}′, HiPS order {o}')
fig.tight_layout(); fig.savefig(out, dpi=90); print(out)
