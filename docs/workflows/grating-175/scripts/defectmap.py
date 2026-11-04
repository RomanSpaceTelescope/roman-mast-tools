"""Detector-fixed pattern on SCA 18 near the B arms, from SCA 18 files where 11 UMi is NOT centred (visits != 005-007).
Per file: image / running median along y (41 px) per column, in a box around the arms; median over files.
usage: defectmap.py L2_DIR OUT_PREFIX"""
import sys, glob, os, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.ndimage import median_filter
import roman_mast, roman_psf_grating as g
l2, out = sys.argv[1:3]
X0, X1, Y0, Y1 = 1200, 2900, 1960, 2140
files = sorted(p for p in glob.glob(os.path.join(l2, '**', '*_wfi18_f087_cal.asdf'), recursive=True) if '.tmp-' not in p)
use = [p for p in files if not any(v in p for v in ('005001', '006001', '007001'))]
star = [p for p in files if any(v in p for v in ('006001', '007001'))]
bad = g._bad_bits()


def ratio(p):
    fn = os.path.basename(p)
    data, dq, _ = g.read_arrays(roman_mast.LocalMissions({fn: p}), fn)
    d = data[Y0:Y1, X0:X1].astype(float); q = dq[Y0:Y1, X0:X1]
    d[(q & bad) != 0] = np.nan; d[~np.isfinite(d)] = np.nan
    sm = median_filter(np.where(np.isfinite(d), d, np.nanmedian(d)), size=(41, 1), mode='nearest')
    return d / sm, np.nanmedian(d)


R, lev = [], []
for p in use:
    try:
        rr, l = ratio(p); R.append(rr); lev.append(l); print(os.path.basename(p), f'level {l:.3f}', flush=True)
    except Exception as e:
        print('skip', p, e)
M = np.nanmedian(np.array(R), axis=0)
S = [ratio(p)[0] for p in star]
np.savez_compressed(out + '.npz', M=M, box=(X0, X1, Y0, Y1), files=np.array(use))
y = np.arange(Y0, Y1)
fig, axs = plt.subplots(3, 1, figsize=(16, 11))
axs[0].imshow(M, origin='lower', extent=(X0, X1, Y0, Y1), aspect='auto', vmin=0.9, vmax=1.05, cmap='gray')
axs[0].set_title(f'median over {len(R)} SCA18 F087 files without 11 UMi centred: image / 41-px running median along y')
for x, ax in ((2700, axs[1]), (1380, axs[2])):
    sl = slice(x - X0 - 20, x - X0 + 20)
    ax.plot(y, np.nanmedian(M[:, sl], axis=1), 'k', lw=1.2, label=f'no-star median, x {x}±20')
    for p, s in zip(star, S):
        ax.plot(y, np.nanmedian(s[:, sl], axis=1), lw=0.7, label=os.path.basename(p)[1:26])
    ax.axhline(1, color='0.6', lw=0.5); ax.set_ylim(0.6, 1.4); ax.legend(fontsize=7); ax.set_xlabel('detector y')
fig.tight_layout(); fig.savefig(out + '.png', dpi=70)
for x in (2700, 1380):
    sl = slice(x - X0 - 20, x - X0 + 20); prof = np.nanmedian(M[:, sl], axis=1)
    j = np.argmin(prof[10:-10]) + 10
    print(f'x {x}: min ratio {prof[j]:.3f} at y {y[j]}')
