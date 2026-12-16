"""Pixel Clarity colour file -> chromatic variant. Keeps each filter's lo/hi/curve; replaces
the fitted near-grey RGB mix by a hue ramp in wavelength order (bluest -> blue, reddest -> red),
balanced on the data: each filter weighted by 1/(its median stretched value on bright pixels),
then per-R/G/B gains so those pixels come out white, then one overall gain so their brightness
equals the fitted file's.
usage: chromatic.py IN.json SCATTER.npz OUT.json [--sat S] [--floor F]"""
import json, colorsys, argparse, numpy as np
ap = argparse.ArgumentParser(); ap.add_argument('inp'); ap.add_argument('npz'); ap.add_argument('out')
ap.add_argument('--sat', type=float, default=1.6); ap.add_argument('--floor', type=float, default=0.08)
ap.add_argument('--lo-pct', type=float, default=3); ap.add_argument('--hi-pct', type=float, default=99.7); ap.add_argument('--a', type=float, default=100)
ap.add_argument('--keep-limits', action='store_true'); A = ap.parse_args()
d = json.load(open(A.inp)); ch = d['channels']; n = len(ch); z = np.load(A.npz)
if not A.keep_limits:      # per-filter limits from the data: black just below sky, white at hi-pct
    for c in ch:
        x = z[c['filter']]; x = x[np.isfinite(x)]; lo, hi = np.percentile(x, [A.lo_pct, A.hi_pct])
        c['lo'], c['hi'] = float(lo), float(hi); c['stretch'] = dict(name='log', formula=f'log10({A.a:g}*x + 1) / log10({A.a:g})', exp=A.a)
        t = np.linspace(0, 1, 1024); c['curve'] = [round(float(v), 5) for v in np.log10(A.a * t + 1) / np.log10(A.a)]
        print(c['filter'], 'lo', round(lo, 4), 'hi', round(hi, 4))
def stretch(c, x):
    a = c['stretch']['exp']; t = np.clip((x - c['lo']) / (c['hi'] - c['lo']), 0, 1); return np.log10(a * t + 1) / np.log10(a)
V = np.stack([stretch(c, z[c['filter']]) for c in ch], 1)        # (pix, filter)
V = V[np.isfinite(V).all(1)]; old = np.array([c['mix'] for c in ch])
Y = (V @ old).mean(1); sel = (Y > np.percentile(Y, 90)) & (Y < np.percentile(Y, 99.5))  # bright, not saturated
vb = np.median(V[sel], 0); yb = np.median(Y[sel])
vb = np.maximum(vb, 0.25 * vb.max())        # cap weights: a filter clipped by its fitted black level (1060 F062) must not blow up
order = np.argsort([int(c['filter'][1:]) for c in ch]); hues = np.linspace(240, 0, n)
H = np.zeros((n, 3))
for rank, k in enumerate(order): H[k] = colorsys.hsv_to_rgb(hues[rank] / 360, 1, 1); ch[k]['hue'] = float(hues[rank])
M = H / vb[:, None]                                               # equal contribution per filter
M /= (vb @ M)[None, :]                                            # white balance: each RGB = 1 at vb
M *= yb                                                           # same brightness as the fit
for k, c in enumerate(ch): c['mix'] = [round(float(x), 5) for x in M[k]]
d['look'] = dict(saturation=A.sat, floor=(d.get('look', {}).get('floor', A.floor) if A.keep_limits else A.floor)); d['generator'] += ' + chromatic.py (hue ramp, data-balanced)'
json.dump(d, open(A.out, 'w'), indent=1)
print('median stretched value on bright pixels', dict(zip([c['filter'] for c in ch], vb.round(3))), 'Y', round(yb, 3))
for c in ch: print(c['filter'], c['hue'], c['mix'])
