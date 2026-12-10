"""Old (basic) vs strong-mask selfcal patterns, side by side, per SCA.

usage: compare_patterns.py BASIC_DIR STRONG_DIR OUT.png [SCA,...]
Rows: SCAs; columns: basic pattern, strong pattern, basic − strong (what the mask
change removed: leaked sources show up here), pointings used per pixel (strong).
"""
import sys, os
import numpy as np
from astropy.io import fits
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.size': 9})

a, b, out = sys.argv[1:4]
scas = [int(s) for s in sys.argv[4].split(',')] if len(sys.argv) > 4 else \
    sorted(int(f[11:13]) for f in os.listdir(b) if f.startswith('pattern_sca'))


def blk(p, n=16):
    h = (p.shape[0] // n) * n
    v = p[:h, :h].reshape(h // n, n, h // n, n)
    with np.errstate(all='ignore'):
        import warnings; warnings.simplefilter('ignore')
        return np.nanmedian(v, axis=(1, 3))


fig, ax = plt.subplots(len(scas), 4, figsize=(12, 3 * len(scas)), constrained_layout=True,
                       squeeze=False)
for i, s in enumerate(scas):
    pa = fits.getdata(f'{a}/pattern_sca{s:02d}.fits').astype(np.float32)
    with fits.open(f'{b}/pattern_sca{s:02d}.fits') as h:
        pb = h[0].data.astype(np.float32); nu = h['NUSE'].data
    A, B = blk(pa), blk(pb)
    for j, (img, t) in enumerate([(A, 'basic'), (B, 'strong'), (A - B, 'basic − strong')]):
        im = ax[i, j].imshow(img, origin='lower', cmap='RdBu_r', vmin=-0.02, vmax=0.02)
        ax[i, j].set_title(f'WFI{s:02d} {t}  rms {np.nanstd(img):.4f}')
    im2 = ax[i, 3].imshow(blk(nu.astype(np.float32)), origin='lower', cmap='viridis')
    ax[i, 3].set_title(f'pointings used (strong), median {np.median(nu):.0f}')
    fig.colorbar(im2, ax=ax[i, 3], shrink=0.8)
    for x in ax[i]:
        x.set_xticks([]); x.set_yticks([])
fig.colorbar(im, ax=ax[:, :3], shrink=0.4, label='DN/s (16-px medians)')
fig.savefig(out, dpi=95)
print(out)
