"""Multi-scale (HDR) colour model fitted to the pro composite on a few zoom regions.
per filter k:  l_k  = asinh((x_k - lo_k) / s_k)              (global stretch)
               l'_k = l_k - beta * G_sigma(l_k)               (remove beta of the large-scale light)
per colour c:  RGB_c = look(clip(sum_k M_ck l'_k + b_c, 0, 1), sat)
M, b by linear least squares inside; lo, s, beta, sigma, sat by Nelder-Mead / grid outside.
beta = 0 is the plain global stretch (the reference)."""
import sys, json, numpy as np; sys.path.insert(0, '/home/mrizzo/roman-mast-tools/scripts/hips_match')
from common import *
from fit_look import look
from scipy.ndimage import gaussian_filter
from scipy.optimize import minimize
out = sys.argv[1]
REG = [('core', 50.6738, -37.2083, 0.12, 10), ('n1317', 50.6845, -37.1033, 0.06, 11),
       ('field', 50.56, -37.40, 0.06, 11), ('shell', 50.80, -37.30, 0.12, 10)]
fs = list(OURS); data = {}
SKY = {}
if len(sys.argv) > 2:   # smooth-sky json pattern, e.g. notes/figures/hips_match/sky_{f}_deg2.json
    import os
    for f in fs:
        p = sys.argv[2].format(f=f)
        if os.path.exists(p): SKY[f] = json.load(open(p))
    print('sky-corrected:', list(SKY))
def sky_at(f, ra, de):
    j = SKY[f]; u = (ra - j['ra0']) * np.cos(np.radians(j['dec0'])) / j['scale_deg']; v = (de - j['dec0']) / j['scale_deg']
    return sum(c * u**i * v**k for (i, k), c in zip(j['terms'], j['coef']))
for name, ra, de, fov, o in REG:
    r, d, w = tan_grid(ra, de, fov, 800)
    S = sample(r, d, o, {'pro': read_pro, **{f: (lambda f: lambda o, n: read_ours(f, o, n))(f) for f in fs}})
    X = np.stack([S[f] - (sky_at(f, r, d) if f in SKY else 0) for f in fs], 0); P = np.nan_to_num(S['pro'])
    ok = np.all(np.isfinite(X), 0) & (P[..., 3] == 255)
    data[name] = (np.nan_to_num(X), P[..., :3] / 255, ok); print(name, ok.mean(), flush=True)
np.savez_compressed(out.replace('.json', '_samples.npz'), **{f'{n}_{i}': v for n, t in data.items() for i, v in enumerate(t)})
sky = np.array([np.median(np.concatenate([data[n][0][k][data[n][2]] for n in data])) for k in range(len(fs))])
def feats(th, beta, sig):
    lo = sky + th[:4] * 0.01; s = np.exp(th[4:8])
    F, Y = [], []
    for n, (X, P, ok) in data.items():
        l = np.arcsinh((X - lo[:, None, None]) / s[:, None, None])
        if beta: l = l - beta * np.stack([gaussian_filter(li, sig) for li in l])
        F.append(l[:, ok].T); Y.append(P[ok])
    return np.concatenate(F), np.concatenate(Y)
def solve(th, beta, sig, sat, ret=False):
    F, Y = feats(th, beta, sig); A = np.c_[F, np.ones(len(F))]
    A = np.nan_to_num(A, nan=0, posinf=0, neginf=0); sub = slice(None, None, 7)
    try: coef = np.linalg.lstsq(A[sub], Y[sub], rcond=None)[0]
    except np.linalg.LinAlgError: return (1e3, None, None, None) if ret else 1e3
    pred = np.clip(A @ coef, 0, 1)
    if sat != 1: pred = look(pred, sat, 0.05)
    res = np.median(np.abs(pred - Y)) * 255
    return (res, coef, pred, Y) if ret else res
results = {}
for beta, sig in [(0, 0)] + [(b, s) for s in (8, 25, 80) for b in (0.3, 0.6, 0.85)]:
    best = None
    for sat in (1.0, 1.6, 2.4):
        th0 = np.r_[np.zeros(4), np.log([0.01, 0.01, 0.01, 0.05])]
        m = minimize(lambda t: solve(t, beta, sig, sat), th0, method='Nelder-Mead', options=dict(maxiter=250, xatol=1e-3, fatol=1e-3))
        if best is None or m.fun < best[0]: best = (m.fun, m.x, sat)
    results[f'{beta}_{sig}'] = dict(beta=beta, sigma_px=sig, sat=best[2], med_abs=float(best[0]), th=best[1].tolist())
    print(f'beta={beta} sigma={sig}px sat={best[2]}: median|Δ| = {best[0]:.2f}', flush=True)
k = min(results, key=lambda k: results[k]['med_abs']); R = results[k]
res, coef, pred, Y = solve(np.array(R['th']), R['beta'], R['sigma_px'], R['sat'], ret=True)
R['coef'] = coef.tolist(); R['filters'] = fs; R['sky'] = sky.tolist()
json.dump(dict(best=R, all=results), open(out, 'w'), indent=1); print('best', k, R['med_abs'])
