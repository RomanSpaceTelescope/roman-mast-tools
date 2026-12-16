"""Money plot: GigaViewer vs V0+fill vs V0+fill+unsharp mask (sigma, amount) on the display luminance."""
import sys, numpy as np; from scipy.ndimage import gaussian_filter
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
OD = sys.argv[1]; s, b = float(sys.argv[2]), float(sys.argv[3])
Z = np.load(f'{OD}/spectral_zoom.npz'); P = Z['pro'].astype(float); X = Z['V0+fill'].astype(float)
LU = np.array([.2126, .7152, .0722]); L = X @ LU
U = np.clip(X + (b * (L - gaussian_filter(L, s, mode='nearest')))[..., None], 0, 255)
plt.rcParams['font.family'] = 'serif'
crops = {'Trapezium': np.s_[1000:1600, 700:1300], 'north lanes': np.s_[1300:1900, 600:1200], 'full zoom (2000² bin8 px)': np.s_[:, :]}
fig, ax = plt.subplots(3, 3, figsize=(13.5, 13.5))
for i, (cn, c) in enumerate(crops.items()):
    for j, (t, im) in enumerate([('GigaViewer', P), ('ours: curve + core fill', X), (f'+ unsharp mask σ={s:g} px, amount {b:g}', U)]):
        a = ax[i, j]; a.imshow(im[c].astype(np.uint8), origin='lower'); a.set_xticks([]); a.set_yticks([])
        a.set_title(f'{t} — {cn}' + ('' if j == 0 else f"\nmedian |Δ| {np.median(np.abs(im[c] - P[c]), (0, 1)).round(1)}"), fontsize=10)
fig.tight_layout(); fig.savefig(f'{OD}/usm_moneyplot.png', dpi=100); print('ok')
