"""Gallery of clean, blank-reference, positive SNR>8 detections of one tile (diagnosis of the
real-data false-positive excess).  python scripts/sn1084/inspect_blank_pos.py x03y04"""
import sys, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'serif'
tile = sys.argv[1]; R = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/transients/diff/detect'
z = np.load(f'{R}/{tile}.npz'); si = np.full(len(z['snr']), -1); si[z['has_stamp']] = np.arange(z['has_stamp'].sum())
sel = np.nonzero((z['snr'] > 8) & (z['ref_snr'] < 3) & (z['nexp'] >= 2) & (z['dipole'] <= .4) & (si >= 0))[0]
neg = np.nonzero((z['snr'] < -8) & (z['ref_snr'] < 3) & (z['nexp'] >= 2) & (si >= 0))[0]
print(tile, 'blank pos', len(sel), 'blank neg', len(neg))
rng = np.random.default_rng(1); pick = rng.choice(sel, min(8, len(sel)), replace=False)
f, ax = plt.subplots(len(pick), 4, figsize=(8, 2 * len(pick)))
for r, i in enumerate(pick):
    st = z['stamps'][si[i]].astype(float)
    for k, t in enumerate(['epoch', 'reference', 'difference']):
        v = np.nanpercentile(st[2], 99.5); ax[r, k].imshow(st[k] - np.nanmedian(st[k]), vmin=-v, vmax=v, cmap='RdBu_r', origin='lower')
        ax[r, k].set_xticks([]); ax[r, k].set_yticks([]); ax[0, k].set_title(t)
    ax[r, 3].plot(st[2][10], 'k.-'); ax[r, 3].plot(st[2][:, 10], 'r.-')
    ax[r, 0].set_ylabel(f"plan {z['plan'][i]}\nSNR {z['snr'][i]:.0f} n{z['nexp'][i]}", fontsize=8)
ax[0, 3].set_title('row / col cut')
plt.tight_layout(); plt.savefig(f'notes/figures/sn1084/real/blank_pos_{tile}.png', dpi=90)
