"""Sharper features / local contrast vs the GigaViewer composite, on the 1083 bin8 grid.
y_k = log stretch (fitsat_r.json); detail layers D_ks = y_k - G_s*y_k (NaN-aware, pyramid for big s).
V0 global refit; V1 y' = y + sum_s b_s D_s (shared); V2 b_ks per filter; V3 CLAHE on luminance (grid).
Fit: soft-L1 on 300k random px; score on 2M others + Trapezium zoom.
usage: multiscale.py FIT.json OUTDIR"""
import sys, json, time; sys.path.insert(0, '/home/mrizzo/roman-mast-tools/scripts/orion1083')
from common_o import *
from scipy.ndimage import gaussian_filter, zoom
from scipy.optimize import least_squares
from roman_pixclarity import apply_look
fitj, OD = sys.argv[1:3]; F = json.load(open(fitj)); fs = F['filters']; K = len(fs)
SC = [1, 2, 4, 8, 16, 32, 64, 128, 256]; S = len(SC)
ZB = (2640, 4640, 2625, 4625)              # zoom rows y0,y1, cols x0,x1 (Trapezium)
t0 = time.time(); B = load_bin8(); shp = B['F158'][0].shape
pro = pro_on_grid(B['F158'][1], shp); print('pro sampled', round(time.time()-t0), 's', flush=True)
def stretch(v, k):
    x = np.clip((v - F['lo'][k]) / (F['hi'][k] - F['lo'][k]), 0, 1); a = F['a'][k]
    return (np.log10(a * x + 1) / np.log10(a)).astype(np.float32)
def blur(y, w, s):
    """NaN-aware Gaussian (normalised convolution); s >= 16 via block-mean pyramid."""
    if s < 16:
        return gaussian_filter(y * w, s, mode='nearest') / np.maximum(gaussian_filter(w, s, mode='nearest'), 1e-6)
    f = s // 4; ny, nx = (np.array(y.shape) + f - 1) // f
    pad = lambda a: np.pad(a, ((0, ny*f - a.shape[0]), (0, nx*f - a.shape[1])))
    yw = pad(y * w).reshape(ny, f, nx, f).sum((1, 3)); ww = pad(w).reshape(ny, f, nx, f).sum((1, 3))
    g = gaussian_filter(yw, 4, mode='nearest') / np.maximum(gaussian_filter(ww, 4, mode='nearest'), 1e-6)
    return zoom(g, f, order=1)[:y.shape[0], :y.shape[1]]
ok = (pro[..., 3] == 255) & np.all([np.isfinite(B[f][0]) for f in fs], 0)
idx = np.flatnonzero(ok.ravel()); rng = np.random.default_rng(2); rng.shuffle(idx)
fit_i, ev_i = idx[:300000], idx[300000:2300000]
y0, y1, x0, x1 = ZB; zs = np.s_[y0:y1, x0:x1]
Y = {}; Dfit = np.zeros((300000, K, S), np.float32); Dev = np.zeros((len(ev_i), K, S), np.float32)
Dz = np.zeros((y1-y0, x1-x0, K, S), np.float32); Yz = np.zeros((y1-y0, x1-x0, K), np.float32)
Yfit = np.zeros((300000, K), np.float32); Yev = np.zeros((len(ev_i), K), np.float32)
for k, f in enumerate(fs):
    v = B[f][0]; w = np.isfinite(v).astype(np.float32); y = np.where(w > 0, stretch(np.nan_to_num(v), k), 0).astype(np.float32)
    Yfit[:, k] = y.ravel()[fit_i]; Yev[:, k] = y.ravel()[ev_i]; Yz[..., k] = y[zs]
    for j, s in enumerate(SC):
        d = (y - blur(y, w, s)).astype(np.float32)
        Dfit[:, k, j] = d.ravel()[fit_i]; Dev[:, k, j] = d.ravel()[ev_i]; Dz[..., k, j] = d[zs]
    print(f, 'layers done', round(time.time()-t0), 's', flush=True)
Pfit = pro.reshape(-1, 4)[fit_i, :3] / 255.; Pev = pro.reshape(-1, 4)[ev_i, :3]; Pz = pro[zs]
LUMA = np.array([0.2126, 0.7152, 0.0722])
def look(c, sat, floor):
    L = c @ LUMA; t = np.clip((L - floor) / 0.15, 0, 1); sv = 1 + (sat - 1) * t*t*(3 - 2*t)
    d = sv[..., None] * (c - L[..., None])
    with np.errstate(divide='ignore', invalid='ignore'):
        room = np.where(d > 0, (1 - L[..., None]) / d, np.where(d < 0, -L[..., None] / d, np.inf))
    return np.clip(L[..., None] + np.minimum(1, room.min(-1))[..., None] * d, 0, 1)
def rgb(t, Yy, D, mode):
    M = t[:3*K].reshape(3, K); sat, floor = t[3*K], t[3*K+1]; b = t[3*K+2:]
    if mode == 1: Yy = Yy + D @ b
    elif mode == 2: Yy = Yy + (D * b.reshape(K, S)).sum(-1)
    return look(np.clip(Yy @ M.T, 0, 1), sat, floor)
res = {}
p0 = np.r_[np.ravel(F['M']), F.get('sat', 1.5), F.get('floor', .05)]
lb0 = np.r_[np.full(3*K, -1.), 0.5, 0.]; ub0 = np.r_[np.full(3*K, 3.), 8., 0.5]
for mode, nb in [(0, 0), (1, S), (2, K*S)]:
    p = np.r_[p0, np.zeros(nb)]; lb = np.r_[lb0, np.full(nb, -1.)]; ub = np.r_[ub0, np.full(nb, 6.)]
    r = least_squares(lambda t: (rgb(t, Yfit, Dfit, mode) - Pfit).ravel(), p, bounds=(lb, ub),
                      loss='soft_l1', f_scale=0.05, x_scale='jac', max_nfev=200)
    res[mode] = r.x; print(f'V{mode} fitted ({round(time.time()-t0)} s): sat={r.x[3*K]:.2f}', 'b=', r.x[3*K+2:].round(2).tolist(), flush=True)
def hf(im, s=2):
    L = im[..., :3] @ LUMA; return np.std(L - gaussian_filter(L, s))
out = {'scales': SC, 'filters': fs, 'variants': {}}
pz_hf = hf(Pz.astype(float))
imgs = {}
for mode in res:
    ev = rgb(res[mode], Yev, Dev, mode) * 255; z = rgb(res[mode], Yz, Dz, mode) * 255; imgs[f'V{mode}'] = z
    m_ev = np.median(np.abs(ev - Pev), 0); m_z = np.median(np.abs(z - Pz[..., :3]), (0, 1))
    out['variants'][f'V{mode}'] = dict(params=res[mode].tolist(), med_ev=m_ev.tolist(), med_zoom=m_z.tolist(), hf_ratio=hf(z)/pz_hf)
    print(f'V{mode}: eval median|r| {m_ev.round(2)}  zoom {m_z.round(2)}  HF ratio ours/pro {hf(z)/pz_hf:.2f}', flush=True)
# V3: CLAHE on luminance of V0 (zoom only, grid search)
from skimage.exposure import equalize_adapthist
z0 = imgs['V0'] / 255.; L0 = z0 @ LUMA; best = None
for ks in [32, 64, 128, 256]:
    for cl in [0.002, 0.005, 0.01, 0.02]:
        for mix in [0.3, 0.6, 1.0]:
            L1 = equalize_adapthist(np.clip(L0, 0, 1), kernel_size=ks, clip_limit=cl)
            L2 = (1 - mix) * L0 + mix * L1; z = np.clip(z0 * (L2 / np.maximum(L0, 1e-4))[..., None], 0, 1) * 255
            m = np.median(np.abs(z - Pz[..., :3]), (0, 1)); sc = m.mean()
            if best is None or sc < best[0]: best = (sc, ks, cl, mix, m, z)
sc, ks, cl, mix, m, z = best; imgs['V3'] = z
out['variants']['V3'] = dict(kernel=ks, clip=cl, mix=mix, med_zoom=m.tolist(), hf_ratio=hf(z)/pz_hf)
print(f'V3 CLAHE best kernel={ks} clip={cl} mix={mix}: zoom {m.round(2)}  HF ratio {hf(z)/pz_hf:.2f}', flush=True)
json.dump(out, open(f'{OD}/multiscale.json', 'w'), indent=1)
np.savez_compressed(f'{OD}/multiscale_zoom.npz', pro=Pz[..., :3].astype(np.uint8), **{k: np.clip(v, 0, 255).astype(np.uint8) for k, v in imgs.items()})
print('done', round(time.time()-t0), 's')
