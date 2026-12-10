"""Hard-stretch bin-8 view of a crop mosaic with a coordinate grid (mosaic px),
plus row profiles in x bands, to locate thin horizontal features."""
import sys
import numpy as np
from astropy.io import fits
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.size': 9})
f, out = sys.argv[1:3]
a = fits.getdata(f).astype(np.float32)
b = 8; ny, nx = a.shape[0] // b, a.shape[1] // b
m = np.nanmedian(a[:ny*b, :nx*b].reshape(ny, b, nx, b), axis=(1, 3))
sky = np.nanmedian(m); s = 1.4826 * np.nanmedian(np.abs(m - sky))
np.save(out + '/bin8_med.npy', m)
fig, ax = plt.subplots(figsize=(11, 11))
ax.imshow(m, origin='lower', cmap='gray', vmin=sky - 3 * s, vmax=sky + 3 * s,
          extent=[0, nx * b, 0, ny * b])
ax.set_xticks(range(0, nx * b, 1000)); ax.set_yticks(range(0, ny * b, 500)); ax.grid(alpha=0.3, color='c')
ax.set_title(f'bin-8 medians, sky ± 3σ (σ = {s/sky*100:.2f} % of sky); mosaic px')
fig.savefig(out + '/bin8_hard.png', dpi=110, bbox_inches='tight')
# row profiles in 4 x bands
fig, ax = plt.subplots(4, 1, figsize=(12, 9), sharex=True)
for i in range(4):
    p = np.nanmedian(m[:, i * nx // 4:(i + 1) * nx // 4], axis=1)
    ax[i].plot(np.arange(ny) * b, (p - sky) / sky * 100, lw=0.7)
    ax[i].set_ylabel(f'x {i*nx*b//4}-{(i+1)*nx*b//4}\n% of sky'); ax[i].set_ylim(-0.5, 0.5)
ax[-1].set_xlabel('mosaic y (px)')
fig.savefig(out + '/row_profiles.png', dpi=100, bbox_inches='tight')
