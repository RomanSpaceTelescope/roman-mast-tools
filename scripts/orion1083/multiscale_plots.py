"""Figures from multiscale.py: crops pro|V0..V3, power-spectrum ratio, fitted beta per scale."""
import sys, json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
OD = sys.argv[1]; Z = np.load(f'{OD}/multiscale_zoom.npz'); J = json.load(open(f'{OD}/multiscale.json'))
plt.rcParams['font.family'] = 'serif'; V = [k for k in ['V0', 'V1', 'V2', 'V3'] if k in Z]
lab = {'V0': 'V0 global curve', 'V1': 'V1 shared multi-scale', 'V2': 'V2 per-filter multi-scale', 'V3': 'V3 CLAHE luminance'}
crops = {'Trapezium / core': np.s_[700:1300, 700:1300], 'north (OMC-1 / lanes)': np.s_[1300:1900, 600:1200]}
fig, ax = plt.subplots(len(crops), 1 + len(V), figsize=(4 * (1 + len(V)), 4.2 * len(crops)))
for i, (name, s) in enumerate(crops.items()):
    for j, k in enumerate(['pro'] + V):
        a = ax[i, j]; a.imshow(Z[k][s], origin='lower'); a.set_xticks([]); a.set_yticks([])
        if k == 'pro': a.set_title(f'GigaViewer\n{name}')
        else:
            d = np.median(np.abs(Z[k][s].astype(float) - Z['pro'][s]), (0, 1))
            a.set_title(f'{lab[k]}\nmedian |Δ| {d.round(1)}')
fig.tight_layout(); fig.savefig(f'{OD}/multiscale_crops.png', dpi=110)
L = lambda im: im[..., :3].astype(float) @ [0.2126, 0.7152, 0.0722]
def ps(im):
    l = L(im); l = l - l.mean(); P = np.abs(np.fft.fftshift(np.fft.fft2(l * np.hanning(l.shape[0])[:, None] * np.hanning(l.shape[1]))))**2
    n = l.shape[0]; yy, xx = np.indices(P.shape) - n // 2; r = np.hypot(yy, xx).astype(int)
    return np.bincount(r.ravel(), P.ravel()) / np.bincount(r.ravel())
pp = ps(Z['pro']); n = Z['pro'].shape[0]; kk = np.arange(len(pp)); per = n / np.maximum(kk, 1)
fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
for k in V: ax[0].semilogx(per[2:n//2], np.sqrt(ps(Z[k])[2:n//2] / pp[2:n//2]), label=lab[k])
ax[0].axhline(1, c='k', lw=.8); ax[0].set_xlabel('scale (bin8 px, 0.88″)'); ax[0].set_ylabel('amplitude ratio ours / GigaViewer'); ax[0].invert_xaxis()
ax[0].set_title('luminance power spectrum ratio (Trapezium zoom)'); ax[0].legend()
SC = J['scales']; fs = J['filters']; K = len(fs)
for k in ['V1', 'V2']:
    if k not in J['variants']: continue
    b = np.array(J['variants'][k]['params'][3*K+2:])
    if k == 'V1': ax[1].semilogx(SC, b, 'k-o', lw=2.5, label='V1 shared')
    else:
        for i, f in enumerate(fs): ax[1].semilogx(SC, b.reshape(K, -1)[i], '--o', ms=3, label=f'V2 {f}')
ax[1].axhline(0, c='k', lw=.8); ax[1].set_xlabel('Gaussian σ (bin8 px)'); ax[1].set_ylabel('fitted boost β'); ax[1].legend(fontsize=8)
ax[1].set_title('detail boost per scale: y′ = y + Σ β (y − G_σ y)')
fig.tight_layout(); fig.savefig(f'{OD}/multiscale_spectrum_beta.png', dpi=110); print('ok')
