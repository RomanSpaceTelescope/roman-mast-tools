"""Proposed order-3 model: shared P (per-filter amplitude) + per-filter order-3 correction Q_f, Q_f damped to 0
inside the cluster core (smoothstep from r_out to r_in blocks). Saves models + before/after RGB (B=F062 G=F158 R=F213)."""
import sys, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.ndimage import zoom
sys.argv = sys.argv[:1]
exec(open(__file__.replace('flatten_proposed.py', 'flatten_cv.py')).read().split('cell = ')[0])
r_in, r_out = 25, 40
A = B(3); sh = fit_shared(A, w)
rr = np.hypot(xx - 0.47*nx, yy - 0.30*ny); t = np.clip((rr - r_in) / (r_out - r_in), 0, 1); t = t*t*(3 - 2*t)
model = {}
for f in F:
    Q = fit_own(A, f, w) - sh[f]
    Q -= np.mean(Q[w])
    model[f] = sh[f] + t * Q
    model[f] -= np.mean(model[f][w])          # keep the mean sky
    print(f, 'held-in rms before %.2f after %.2f %%' % (100*np.std(r[f][w]), 100*np.std((r[f] - model[f])[w])))
np.savez(f'{D}/proposed_deg3.npz', **model)
chan = dict(R='F213', G='F158', B='F062')
def stretch(im, lo, hi):
    x = np.clip((im - lo) / (hi - lo), 0, None); return np.clip(np.arcsinh(10*x) / np.arcsinh(10), 0, 1)
out = {}
lim = {}
for tag in ('before', 'after'):
    ch = []
    for c in 'RGB':
        f = chan[c]; b = np.load(f'{D}/blocks_{f}.npz'); img = b['img'].copy(); s = np.nanmedian(b['sky'])
        if tag == 'after':
            M = zoom(model[f], 8, order=1)
            M = np.pad(M, ((0, max(0, img.shape[0]-M.shape[0])), (0, max(0, img.shape[1]-M.shape[1]))), mode='edge')[:img.shape[0], :img.shape[1]]
            img -= s * M
        if c not in lim: lim[c] = (s, np.nanpercentile(img, 99.5))
        lo, hi = lim[c]; ch.append(stretch(img, lo - 0.04*(hi - lo), hi))
    out[tag] = np.nan_to_num(np.dstack(ch))
fig, ax = plt.subplots(2, 1, figsize=(14, 18.5), facecolor='k')
for a, tg in zip(ax, ('before', 'after')):
    a.imshow(out[tg], origin='lower'); a.set_title(f'1061 overlap_lflat  {tg}' + ('  (order-3 shared + per-filter, core damped)' if tg == 'after' else ''), color='w', fontsize=14); a.axis('off')
plt.tight_layout(); plt.savefig(f'{D}/proposed_deg3_rgb.png', dpi=60, facecolor='k')
for tg in out: plt.imsave(f'{D}/proposed_deg3_{tg}.png', out[tg][::-1])
