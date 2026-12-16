"""Rewrite a fit2 JSON so every channel's hi is <= its 99.99th percentile, keeping the curve.
log10(a x + 1)/log10(a), x=(v-lo)/(hi-lo), depends on v only through a/(hi-lo): set hi' = p, a' = a (p-lo)/(hi-lo),
and multiply the channel's mix by log10(a')/log10(a) (exact below hi', clipped above).
usage: rescale_fit.py fit.json pair.npz out.json"""
import sys, json, numpy as np
f = json.load(open(sys.argv[1])); D = np.load(sys.argv[2])
for k, flt in enumerate(f['filters']):
    p = float(np.percentile(D[flt], 99.99)); lo, hi, a = f['lo'][k], f['hi'][k], f['a'][k]
    if hi <= p: continue
    a2 = a * (p - lo) / (hi - lo)   # a x = a2 x' with x' = (v-lo)/(p-lo)
    s = np.log10(a2) / np.log10(a)   # y_old = log10(a2 x'+1)/log10(a) = y_new * s
    for m in f['M']: m[k] *= s
    print(f'{flt}: hi {hi:.4g} -> {p:.4g}, a {a:.4g} -> {a2:.4g}, mix x{s:.3f}')
    f['hi'][k] = p; f['a'][k] = a2
json.dump(f, open(sys.argv[3], 'w'), indent=1)
