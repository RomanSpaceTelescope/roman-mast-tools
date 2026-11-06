"""Before/after RGB (B=F062 G=F158 R=F213) of the 16x binned mosaics with a flatten_fit model removed."""
import sys, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.ndimage import zoom
D = '/mnt/roman-science-east-2/mrizzo/scratch3/mosaics/flatten_test'
fit = np.load(f'{D}/{sys.argv[1]}.npz', allow_pickle=True)
F = ['F062', 'F106', 'F146', 'F158', 'F213']
nt = len(fit['terms'])
import json
amp = json.load(open(f'{D}/{sys.argv[1]}.json'))
chan = dict(B='F062', G='F158', R='F213')
def stretch(im, sky, hi):
    x = (im - sky) / (hi - sky)
    return np.clip(np.arcsinh(10 * np.clip(x, -0.05, None)) / np.arcsinh(10), 0, 1)
rgb = {}
for tag in ('before', 'after'):
    ch = []
    for c in 'RGB':
        f = chan[c]; b = np.load(f'{D}/blocks_{f}.npz'); img = b['img']; s = np.nanmedian(b['sky'])
        if tag == 'after':
            P = zoom(fit['P'], 8, order=1)[:img.shape[0], :img.shape[1]]
            img = img - s * amp[f]['amp'] * np.pad(P, ((0, img.shape[0] - P.shape[0]), (0, img.shape[1] - P.shape[1])), mode='edge')
        if tag == 'before': rgb.setdefault('lim', {})[c] = (s, np.nanpercentile(img, 99.5))
        lo, hi = rgb['lim'][c]
        ch.append(stretch(img, lo - 0.04 * (hi - lo), hi))
    rgb[tag] = np.nan_to_num(np.dstack(ch))
fig, ax = plt.subplots(1, 2, figsize=(20, 7), facecolor='k')
for a, t in zip(ax, ('before', 'after')):
    a.imshow(rgb[t], origin='lower'); a.set_title(t, color='w'); a.axis('off')
plt.tight_layout(); plt.savefig(f'{D}/{sys.argv[1]}_rgb.png', dpi=70, facecolor='k')
