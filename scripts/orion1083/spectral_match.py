"""Star-core hole fill + spectrum-matched local contrast on the Trapezium zoom (bin8).
T(k) = |FFT L_pro| / |FFT L_ours| (radial, smoothed, capped) measured on the SOUTH half, scored on the NORTH half.
usage: spectral_match.py OUTDIR [cap]"""
import sys, json; sys.path.insert(0, '/home/mrizzo/roman-mast-tools/scripts/orion1083')
from common_o import *
from skimage.morphology import reconstruction
from scipy.ndimage import gaussian_filter1d
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
OD = sys.argv[1]; CAP = float(sys.argv[2]) if len(sys.argv) > 2 else 3.
J = json.load(open(f'{OD}/multiscale.json')); F = json.load(open(f'{OD}/fitsat_r.json')); fs = F['filters']; K = len(fs)
p = np.array(J['variants']['V0']['params']); M = p[:3*K].reshape(3, K); sat, floor = p[3*K], p[3*K+1]
y0, y1, x0, x1 = 2640, 4640, 2625, 4625; N = y1 - y0
B = load_bin8(); pro = pro_on_grid(B['F158'][1], B['F158'][0].shape)[y0:y1, x0:x1]
LUMA = np.array([0.2126, 0.7152, 0.0722])
def look(c):
    L = c @ LUMA; t = np.clip((L - floor) / 0.15, 0, 1); sv = 1 + (sat - 1) * t*t*(3 - 2*t); d = sv[..., None] * (c - L[..., None])
    with np.errstate(divide='ignore', invalid='ignore'):
        room = np.where(d > 0, (1 - L[..., None]) / d, np.where(d < 0, -L[..., None] / d, np.inf))
    return np.clip(L[..., None] + np.minimum(1, room.min(-1))[..., None] * d, 0, 1)
def fill(v):
    """Fill local holes inside bright plateaus (display only)."""
    v = np.nan_to_num(v, nan=np.nanmedian(v)); seed = v.copy(); seed[1:-1, 1:-1] = v.max()
    f = reconstruction(seed, v, method='erosion'); m = (f > 500) & (f > 2 * v)
    out = v.copy(); out[m] = f[m]; return out, m.sum()
def render(dofill):
    acc = 0
    for k, f in enumerate(fs):
        v = B[f][0][y0:y1, x0:x1].astype(float)
        if dofill: v, n = fill(v); print(f, 'filled px', n)
        x = np.clip((v - F['lo'][k]) / (F['hi'][k] - F['lo'][k]), 0, 1); a = F['a'][k]
        acc = acc + (np.log10(a * x + 1) / np.log10(a))[..., None] * M[:, k]
    return look(np.clip(acc, 0, 1)) * 255
def radial(im):
    l = im - im.mean(); n = l.shape[0]; w = np.hanning(n)[:, None] * np.hanning(l.shape[1])
    A = np.abs(np.fft.fft2(l * w)); ky = np.fft.fftfreq(n)[:, None]; kx = np.fft.fftfreq(l.shape[1])
    r = np.minimum((np.hypot(ky, kx) * n).astype(int), n // 2)
    return np.bincount(r.ravel(), A.ravel()) / np.maximum(np.bincount(r.ravel()), 1)
def spec_filter(rgb, T, n):
    L = rgb @ LUMA; ky = np.fft.fftfreq(L.shape[0])[:, None]; kx = np.fft.fftfreq(L.shape[1])
    r = np.minimum((np.hypot(ky, kx) * n).astype(int), len(T) - 1)
    Lf = np.real(np.fft.ifft2(np.fft.fft2(L - L.mean()) * T[r])) + L.mean()
    return np.clip(rgb + (Lf - L)[..., None], 0, 255)
S, Nn = np.s_[:N//2], np.s_[N//2:]          # south (train), north (test)
res = {}; ims = {}
for name, dofill in [('V0', False), ('V0+fill', True)]:
    im = render(dofill); ims[name] = im
    Lp = pro[S][..., :3] @ LUMA; Lo = im[S] @ LUMA
    T = radial(Lp) / np.maximum(radial(Lo), 1e-9); T[0] = 1
    T = np.exp(gaussian_filter1d(np.log(np.clip(T, 1 / CAP, CAP)), 3)); T[0] = 1
    # T is measured on an (N/2 x N) half; rescale its index to the full-image radius
    Tn = np.interp(np.arange(N // 2 + 1) / 2., np.arange(len(T)), T)
    imf = spec_filter(im, Tn, N); ims[name + '+spec'] = imf
    for nm, x in [(name, im), (name + '+spec', imf)]:
        m = np.median(np.abs(x[Nn] - pro[Nn][..., :3]), (0, 1))
        hfr = np.std((x[Nn] @ LUMA) - gaussian_filter1d(gaussian_filter1d(x[Nn] @ LUMA, 2, 0), 2, 1)) / \
              np.std((pro[Nn][..., :3] @ LUMA) - gaussian_filter1d(gaussian_filter1d(pro[Nn][..., :3] @ LUMA, 2, 0), 2, 1))
        res[nm] = dict(med_north=m.tolist(), hf_ratio_north=float(hfr)); print(nm, 'north median|Δ|', m.round(2), 'HF ratio', round(hfr, 2))
    res[name + '_T'] = Tn.tolist()
json.dump(res, open(f'{OD}/spectral_match.json', 'w'), indent=1)
np.savez_compressed(f'{OD}/spectral_zoom.npz', pro=pro[..., :3].astype(np.uint8), **{k: v.astype(np.uint8) for k, v in ims.items()})
plt.rcParams['font.family'] = 'serif'
keys = ['pro', 'V0', 'V0+fill', 'V0+fill+spec']; lab = {'pro': 'GigaViewer', 'V0': 'V0 global curve', 'V0+fill': '+ star-core fill', 'V0+fill+spec': '+ spectrum-matched contrast'}
crops = {'Trapezium (test half)': np.s_[1000:1600, 700:1300], 'north lanes (test half)': np.s_[1300:1900, 600:1200]}
fig, ax = plt.subplots(2, 4, figsize=(17, 8.6))
for i, (cn, s) in enumerate(crops.items()):
    for j, k in enumerate(keys):
        a = ax[i, j]; im = pro[..., :3] if k == 'pro' else ims[k]; a.imshow(im[s].astype(np.uint8), origin='lower'); a.set_xticks([]); a.set_yticks([])
        a.set_title(lab[k] + (f'\n{cn}' if k == 'pro' else f"\nmedian |Δ| {np.median(np.abs(im[s] - pro[s][..., :3]), (0, 1)).round(1)}"))
fig.tight_layout(); fig.savefig(f'{OD}/spectral_crops.png', dpi=110)
fig, a = plt.subplots(figsize=(7, 4.5)); k = np.arange(N // 2 + 1); per = N / np.maximum(k, 1)
a.semilogx(per[1:], res['V0+fill_T'][1:], 'k'); a.axhline(1, c='gray', lw=.8); a.invert_xaxis()
a.set_xlabel('scale (bin8 px, 0.88″)'); a.set_ylabel('T = |pro| / |ours| (luminance)'); a.set_title('spectrum-matching filter (south half)')
fig.tight_layout(); fig.savefig(f'{OD}/spectral_T.png', dpi=110); print('ok')
