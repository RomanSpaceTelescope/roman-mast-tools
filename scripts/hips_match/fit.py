"""Fit a Pixel Clarity colour model to the pro composite.
model: y_k = log10(a_k x' + 1)/log10(a_k), x' = clip((x_k - lo_k)/(hi_k - lo_k), 0, 1)
       RGB_c = clip(sum_k M_ck y_k, 0, 1) * 255
Least squares (soft_l1) on a random subsample of order-9 pixels (scatter_o9.npz)."""
import sys, json, numpy as np
from scipy.optimize import least_squares
npz, out = sys.argv[1], sys.argv[2]
filters = sys.argv[3].split(',') if len(sys.argv) > 3 else ['F062', 'F146', 'F158', 'F213']
D = np.load(npz); P = D['pro'] / 255.
rng = np.random.default_rng(1); s = rng.choice(len(P), 300000, replace=False)
X = np.stack([D[f][s] for f in filters], 1); Y = P[s]
K = len(filters)
sky = np.median(X, 0); p99 = np.percentile(X, 99.9, 0)
def unpack(t):
    lo = t[:K]; lhi = t[K:2*K]; la = t[2*K:3*K]; M = t[3*K:].reshape(3, K)
    return lo, lo + np.exp(lhi), np.exp(la), M
def g(X, lo, hi, a):
    x = np.clip((X - lo) / (hi - lo), 0, 1)
    return np.log10(a * x + 1) / np.log10(a)
def model(t, X):
    lo, hi, a, M = unpack(t)
    return np.clip(g(X, lo, hi, a) @ M.T, 0, 1)
t0 = np.r_[sky, np.log(p99 - sky), np.log(np.full(K, 1000.)), np.full(3*K, 1./K)]
lb = np.r_[sky - 5*np.abs(sky), np.full(K, -10), np.full(K, np.log(1.5)), np.zeros(3*K)]
ub = np.r_[sky + 5*np.abs(sky) + 1, np.full(K, 12), np.full(K, np.log(1e6)), np.full(3*K, 3.)]
r = least_squares(lambda t: (model(t, X) - Y).ravel(), t0, bounds=(lb, ub), loss='soft_l1', f_scale=0.05, x_scale='jac')
lo, hi, a, M = unpack(r.x)
res = (model(r.x, X) - Y) * 255
print('filters', filters)
for k, f in enumerate(filters): print(f'{f}: lo={lo[k]:.4g} hi={hi[k]:.4g} a={a[k]:.4g}  mix RGB={M[:, k].round(3)}  sky={sky[k]:.4g}')
print('residual (8-bit) median |r| per RGB', np.median(np.abs(res), 0).round(2), 'rms', np.sqrt((res**2).mean(0)).round(2))
json.dump(dict(filters=filters, lo=lo.tolist(), hi=hi.tolist(), a=a.tolist(), M=M.tolist(),
               med_abs=np.median(np.abs(res), 0).tolist()), open(out, 'w'), indent=1)
