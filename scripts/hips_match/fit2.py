"""fit.py + optional Pixel Clarity `look` saturation (--sat) and a smooth
quadratic sky per filter (--bg, subtracted before the stretch; diagnostic of
background differences, not part of a colour file).
usage: fit2.py scatter.npz out.json [--sat] [--bg] [--filters F062,F146,F158,F213]"""
import sys, json, argparse, numpy as np
from scipy.optimize import least_squares
ap = argparse.ArgumentParser(); ap.add_argument('npz'); ap.add_argument('out')
ap.add_argument('--sat', action='store_true'); ap.add_argument('--bg', action='store_true')
ap.add_argument('--filters', default='F062,F146,F158,F213'); ap.add_argument('--init', default=None); ap.add_argument('--center', default='50.6817,-37.2472'); A = ap.parse_args()
fs = A.filters.split(','); K = len(fs)
D = np.load(A.npz); rng = np.random.default_rng(1); s = rng.choice(len(D['pro']), 300000, replace=False)
X = np.stack([D[f][s] for f in fs], 1); Y = D['pro'][s] / 255.
ra0, de0 = map(float, A.center.split(','))
u = (D['ra'][s] - ra0) * np.cos(np.radians(de0)) / 0.5; v = (D['dec'][s] - de0) / 0.5
B = np.stack([u, v, u*u, u*v, v*v], 1)          # constant is lo
LUMA = np.array([0.2126, 0.7152, 0.0722])
def look(c, sat, floor):
    Yl = c @ LUMA; t = np.clip((Yl - floor) / 0.15, 0, 1); sv = 1 + (sat - 1) * t*t*(3 - 2*t)
    d = sv[:, None] * (c - Yl[:, None])
    with np.errstate(divide='ignore', invalid='ignore'):
        room = np.where(d > 0, (1 - Yl[:, None]) / d, np.where(d < 0, -Yl[:, None] / d, np.inf))
    k = np.minimum(1, room.min(1))[:, None]; return np.clip(Yl[:, None] + k * d, 0, 1)
nb = 5 * K if A.bg else 0
def unpack(t):
    lo = t[:K]; hi = lo + np.exp(t[K:2*K]); a = np.exp(t[2*K:3*K]); M = t[3*K:6*K].reshape(3, K)
    i = 6*K; bg = t[i:i+nb].reshape(K, 5) if A.bg else np.zeros((K, 5)); i += nb
    sat, floor = (t[i], t[i+1]) if A.sat else (1., 0.); return lo, hi, a, M, bg, sat, floor
def model(t):
    lo, hi, a, M, bg, sat, floor = unpack(t)
    x = np.clip((X - B @ bg.T - lo) / (hi - lo), 0, 1); y = np.log10(a * x + 1) / np.log10(a)
    c = np.clip(y @ M.T, 0, 1); return look(c, sat, floor) if A.sat else c
f0 = json.load(open(A.init)) if A.init else None
sky = np.median(X, 0); p99 = np.percentile(X, 99.9, 0)
t0 = (np.r_[f0['lo'], np.log(np.array(f0['hi']) - f0['lo']), np.log(f0['a']), np.ravel(f0['M'])] if f0 else
      np.r_[sky, np.log(p99 - sky), np.log(np.full(K, 1e3)), np.full(3*K, 1/K)])
lb = np.r_[sky - 1, np.full(K, -10), np.full(K, np.log(1.5)), np.zeros(3*K)]
ub = np.r_[sky + 1, np.full(K, 12), np.full(K, np.log(1e7)), np.full(3*K, 3.)]
if A.bg: t0 = np.r_[t0, np.zeros(nb)]; lb = np.r_[lb, np.full(nb, -1)]; ub = np.r_[ub, np.full(nb, 1)]
if A.sat: t0 = np.r_[t0, 1.5, 0.05]; lb = np.r_[lb, 0.5, 0]; ub = np.r_[ub, 5, 0.5]
r = least_squares(lambda t: (model(t) - Y).ravel(), t0, bounds=(lb, ub), loss='soft_l1', f_scale=0.05, x_scale='jac')
lo, hi, a, M, bg, sat, floor = unpack(r.x); res = (model(r.x) - Y) * 255
for k, f in enumerate(fs): print(f'{f}: lo={lo[k]:.4g} hi={hi[k]:.4g} a={a[k]:.4g} mix RGB={M[:, k].round(3)}' + (f' bg={bg[k].round(4)}' if A.bg else ''))
print(f'sat={sat:.3f} floor={floor:.3f}  median|r| RGB', np.median(np.abs(res), 0).round(2), 'rms', np.sqrt((res**2).mean(0)).round(2))
json.dump(dict(filters=fs, lo=lo.tolist(), hi=hi.tolist(), a=a.tolist(), M=M.tolist(), bg=bg.tolist(),
               sat=float(sat), floor=float(floor), med_abs=np.median(np.abs(res), 0).tolist()), open(A.out, 'w'), indent=1)
