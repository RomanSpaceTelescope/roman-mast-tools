"""WFI01 F146 exp 1: roman_0104 image, roman_0077 image, and their ratio, full SCA + a zoom.
usage: python -I show_sca.py A_cal B_cal OUT.png"""
import sys, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
import roman_datamodels as rd
plt.rcParams['font.family'] = 'serif'
mA, mB = rd.open(sys.argv[1]), rd.open(sys.argv[2])
A, B = np.asarray(mA.data, float), np.asarray(mB.data, float)
lo, hi = np.nanpercentile(A[::4, ::4], [1, 99.5])
st = lambda x: np.arcsinh((x - lo) / (hi - lo) * 10) / np.arcsinh(10)
with np.errstate(all='ignore'): R = A / B
fig, ax = plt.subplots(2, 3, figsize=(15, 10), constrained_layout=True)
z = (slice(2000, 2400), slice(2000, 2400))
for r, (s, tag) in enumerate([((slice(None), slice(None)), 'full SCA'), (z, 'zoom 400 × 400 px at (2000, 2000)')]):
    ax[r, 0].imshow(st(A[s]), origin='lower', cmap='gray', vmin=0, vmax=1); ax[r, 0].set_title(f'roman_0104 ({tag})')
    ax[r, 1].imshow(st(B[s]), origin='lower', cmap='gray', vmin=0, vmax=1); ax[r, 1].set_title(f'roman_0077 ({tag})')
    im = ax[r, 2].imshow(R[s], origin='lower', cmap='RdBu_r', vmin=0.85, vmax=0.925); ax[r, 2].set_title(f'0104 / 0077 ({tag})')
    fig.colorbar(im, ax=ax[r, 2], shrink=0.8, label='ratio')
fig.suptitle('PID 1054 EP2 visit 006, WFI01 F146 exp 1, romancal 1.2.0 (same asinh stretch for both)')
fig.savefig(sys.argv[3], dpi=110)
