# %% setup
import os, sys, warnings, time
from pathlib import Path
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
import asdf
from astropy.io import fits
from astropy.table import Table
from scipy.ndimage import map_coordinates, convolve1d, gaussian_filter
from scipy.stats import binned_statistic_2d
from photutils.detection import find_peaks
from photutils.psf import ImagePSF, PSFPhotometry
from photutils.background import LocalBackground, MMMBackground
warnings.filterwarnings('ignore')

REPO = Path('/home/mrizzo/roman-mast-tools')
sys.path.insert(0, str(REPO))
import roman_crowdphot as rcp

OUT = Path(os.environ.get('M13_OUT', '/home/mrizzo/m13_work/out'))
OUT.mkdir(parents=True, exist_ok=True)
STACK = REPO / 's3-nexus/01055/exposures/v0105501001001004001_prog01055_filter_F146_dither01_stack720'
NAT, DRZ = STACK / 'sca_02.fits', STACK / 'drizzle_x4' / 'sca_02.fits'
DETECTOR, FILTER, START = 'WFI02', 'F146', '2026-10-02T04:01:42.454'   # exposure 004001_0001
CORE = (1900, 2000)        # cluster core, native px
R_MIN = 1100               # stars at least this far from the core (native px)
SPEC, DEFOCUS = 'G2V', 0
OS, UP = 4, 4              # drizzle px per native px; model samples per drizzle px
F = OS * UP                # fine samples per native px
SIGMA0 = 1.5               # extra Gaussian, drizzle px
HALF = 40                  # model half-size, drizzle px

# %% CRDS optical PSF
epsf_path = rcp.crds_references(DETECTOR, FILTER, START, reftypes=('epsf',))['epsf']
af = asdf.open(epsf_path)
meta = af['roman']['meta']
cube = np.asarray(af['roman']['psf'][list(meta['defocus']).index(DEFOCUS),
                                     list(meta['spectral_type']).index(SPEC)], np.float64)
px, py = np.array(meta['pixel_x']), np.array(meta['pixel_y'])
gx, gy = np.unique(px), np.unique(py)
print(Path(epsf_path).name, cube.shape, 'stamp sums', cube.sum((1, 2)).round(4))

def optical_psf(x_nat, y_nat):
    """Bilinear between the 3x3 CRDS nodes (node positions = science px + 4)."""
    xc, yc = x_nat + 4, y_nat + 4
    i = np.clip(np.searchsorted(gx, xc) - 1, 0, len(gx) - 2)
    j = np.clip(np.searchsorted(gy, yc) - 1, 0, len(gy) - 2)
    tx = np.clip((xc - gx[i]) / (gx[i + 1] - gx[i]), 0, 1)
    ty = np.clip((yc - gy[j]) / (gy[j + 1] - gy[j]), 0, 1)
    node = lambda X, Y: cube[np.flatnonzero((px == X) & (py == Y))[0]]
    return ((1 - tx) * (1 - ty) * node(gx[i], gy[j]) + tx * (1 - ty) * node(gx[i + 1], gy[j])
            + (1 - tx) * ty * node(gx[i], gy[j + 1]) + tx * ty * node(gx[i + 1], gy[j + 1]))

def box_kernel(w):
    n = int(np.ceil(w / 2 + 0.5))
    k = np.arange(-n, n + 1)
    ker = np.clip(np.minimum(k + .5, w / 2) - np.maximum(k - .5, -w / 2), 0, None)
    return ker / ker.sum()

def upsample(opt, half_fine):
    """CRDS stamp (4 samples per native px) -> F samples per native px, centre on a sample."""
    c = (opt.shape[0] - 1) / 2            # CRDS centre (odd stamp: on a sample)
    t = np.arange(-half_fine, half_fine + 1) / (F / 4) + c
    a = map_coordinates(opt, np.meshgrid(t, t, indexing='ij'), order=3, mode='constant')
    return a * opt.sum() / a.sum()

def drizzle_model(opt, sigma=SIGMA0, pixfrac=0.7):
    """Fine model (UP samples per drz px), sum = 1 before the 0.98 truncation factor."""
    a = upsample(opt, (HALF + 8) * UP)
    for w in (F, pixfrac * OS * UP, UP):          # native px, drop, output px
        k = box_kernel(w)
        a = convolve1d(convolve1d(a, k, axis=0), k, axis=1)
    if sigma:
        a = gaussian_filter(a, sigma * UP)
    c = a.shape[0] // 2
    a = a[c - HALF * UP:c + HALF * UP + 1, c - HALF * UP:c + HALF * UP + 1]
    return a / a.sum()

def as_psf(fine):
    # ImagePSF sums to 1 at drz sampling with oversampling UP when fine sums to UP**2
    return ImagePSF(fine * UP**2 * opt_sum, oversampling=UP)

opt_sum = cube.sum((1, 2)).mean()
o = optical_psf(2048, 2048)
print('optical stamp', o.shape, 'sum', o.sum().round(4))
t0 = time.time(); m = drizzle_model(o); print('model', m.shape, f'{time.time()-t0:.1f}s',
      'peak at', np.unravel_index(m.argmax(), m.shape), 'centre', m.shape[0] // 2)
# centroid check
yy, xx = np.mgrid[:m.shape[0], :m.shape[1]]
print('centroid offset (fine samples)', ((m * xx).sum() - m.shape[0] // 2).round(4),
      ((m * yy).sum() - m.shape[0] // 2).round(4))

# %% bright isolated stars on the native stack
with fits.open(NAT, memmap=False) as h:
    nat = np.array(h[0].data, np.float64); ndq = np.array(h['DQ'].data); nexp = np.array(h['NEXP'].data)
img = np.nan_to_num(nat)
allpk = find_peaks(img, threshold=np.nanmedian(nat) + 5, box_size=3)
apx, apy, apv = (np.asarray(allpk[k], float) for k in ('x_peak', 'y_peak', 'peak_value'))
from scipy.spatial import cKDTree
tree = cKDTree(np.c_[apx, apy])
sel = []
cand = np.flatnonzero((apv >= 150) & (apv <= 20000) & (np.hypot(apx - CORE[0], apy - CORE[1]) > R_MIN)
                      & (apx > 30) & (apx < 4058) & (apy > 30) & (apy < 4058))
for k in cand:
    nb = tree.query_ball_point((apx[k], apy[k]), 10)
    if any(apv[n] > 0.03 * apv[k] for n in nb if n != k):
        continue
    x, y = int(apx[k]), int(apy[k])
    if (ndq[y - 3:y + 4, x - 3:x + 4] & rcp.BAD_DQ_BITS).any() or (nexp[y - 3:y + 4, x - 3:x + 4] == 0).any():
        continue
    sel.append(k)
stars = Table([apx[sel], apy[sel], apv[sel]], names=('x', 'y', 'peak'))
print(f'{len(allpk)} peaks, {len(cand)} candidates, {len(stars)} bright isolated stars')
stars.write(OUT / 'psf_stars.csv', overwrite=True)

fig, ax = plt.subplots(figsize=(7, 7))
ax.imshow(np.arcsinh(img / 2), origin='lower', cmap='gray', vmin=0, vmax=6)
ax.plot(stars['x'], stars['y'], 'o', mfc='none', mec='r', ms=4)
ax.set_title(f'{len(stars)} PSF stars on the native 720 stack')
fig.savefig(OUT / 'psf_stars.png', dpi=100); plt.close(fig)

# %% drizzle cutouts (cached)
H = 40                                       # cutout half-size, drz px
cache = OUT / 'psf_cutouts.npz'
xd = (np.asarray(stars['x']) + 0.5) * OS - 0.5
yd = (np.asarray(stars['y']) + 0.5) * OS - 0.5
if cache.exists():
    z = np.load(cache); cut, cerr, cbad = z['cut'], z['err'], z['bad']
else:
    from concurrent.futures import ThreadPoolExecutor
    hd = fits.open(DRZ, memmap=False, lazy_load_hdus=True)
    def one(k):
        i, j = int(round(yd[k])), int(round(xd[k]))
        s = np.s_[i - H:i + H + 1, j - H:j + H + 1]
        with fits.open(DRZ) as h:
            return (np.array(h[0].section[s], np.float32), np.array(h['ERR'].section[s], np.float32),
                    (np.array(h['DQ'].section[s]) > 0) | (np.array(h['NEXP'].section[s]) == 0))
    t0 = time.time()
    with ThreadPoolExecutor(16) as ex:
        r = list(ex.map(one, range(len(stars))))
    cut, cerr, cbad = (np.array([q[n] for q in r]) for n in range(3))
    np.savez(cache, cut=cut, err=cerr, bad=cbad)
    print(f'cutouts {cut.shape} in {time.time() - t0:.0f}s')
ci = np.round(yd).astype(int) - H; cj = np.round(xd).astype(int) - H   # cutout origin
print('bad px fraction', cbad.mean().round(4))

# %% fit with a model (+ correction), collect residuals
yy, xx = np.mgrid[-H:H + 1, -H:H + 1].astype(float)
local = [None] * len(stars)
def local_model(k):
    if local[k] is None:
        local[k] = drizzle_model(optical_psf(stars['x'][k], stars['y'][k])) * UP**2 * opt_sum
    return local[k]

RCORR = 20                                 # drz px: correction radius
NC = RCORR * UP                            # correction half-size, fine samples
def fit_all(corr=None):
    rows, dxs, dys, vals = [], [], [], []
    for k in range(len(stars)):
        A = local_model(k)
        if corr is not None:
            c0 = A.shape[0] // 2
            A = A.copy(); A[c0 - NC:c0 + NC + 1, c0 - NC:c0 + NC + 1] += corr
            A *= local_model(k).sum() / A.sum()           # keep the stamp total (flux scale)
        psf = ImagePSF(A, oversampling=UP)
        d = cut[k].astype(float); e = cerr[k].astype(float); m = cbad[k] | ~np.isfinite(d)
        x0, y0 = xd[k] - cj[k], yd[k] - ci[k]
        phot = PSFPhotometry(psf, fit_shape=(17, 17), aperture_radius=6,
                             localbkg_estimator=LocalBackground(30, 40, MMMBackground()))
        try:
            r = phot(d, error=e, mask=m, init_params=Table({'x': [x0], 'y': [y0]}))
        except Exception:
            continue
        xf, yf, f, b = float(r['x_fit'][0]), float(r['y_fit'][0]), float(r['flux_fit'][0]), float(r['local_bkg'][0])
        if not (f > 0) or abs(xf - x0) > 2 or abs(yf - y0) > 2:
            continue
        mod = psf.evaluate(xx + H, yy + H, flux=f, x_0=xf, y_0=yf)
        res = (d - b - mod) / f
        rr = np.hypot(xx + H - xf, yy + H - yf)
        core = (rr <= 8) & ~m
        rows.append((k, xf + cj[k], yf + ci[k], f, b, np.nansum(np.abs(res[core])),
                     float(r['qfit'][0]), int(r['flags'][0])))
        use = (rr <= RCORR) & ~m & np.isfinite(res)
        dxs.append((xx + H - xf)[use]); dys.append((yy + H - yf)[use]); vals.append(res[use])
    t = Table(rows=rows, names=('k', 'x_drz', 'y_drz', 'flux', 'bkg', 'core_resid', 'qfit', 'flags'))
    return t, np.concatenate(dxs), np.concatenate(dys), np.concatenate(vals)

edges = (np.arange(-NC, NC + 2) - 0.5) / UP
def correction(dx, dy, v, smooth=1.0):
    med = binned_statistic_2d(dy, dx, v, 'median', bins=[edges, edges]).statistic
    med = np.nan_to_num(med)
    med = gaussian_filter(med, smooth) if smooth else med
    r = np.hypot(*np.meshgrid(edges[:-1] + .5 / UP, edges[:-1] + .5 / UP))
    med -= np.median(med[(r > 15) & (r <= RCORR)])       # flat floor = sky / neighbours, not PSF
    return med * np.clip((RCORR - r) / 5, 0, 1)          # taper to 0 over the last 5 drz px

ITER = int(os.environ.get('M13_ITER', 3))
corr, hist = None, []
for it in range(ITER + 1):
    t0 = time.time()
    t, dx, dy, v = fit_all(corr)
    good = t[t['flags'] == 0]
    score = np.median(good['core_resid']); bright = good[good['flux'] > np.quantile(good['flux'], .75)]
    hist.append((it, len(good), score, np.median(bright['core_resid'])))
    print(f'  corr flux {0 if corr is None else corr.sum() / UP**2:+.4f}, median flux {np.median(good["flux"]):.1f}')
    print(f'iter {it}: {len(good)} stars, core resid median {score:.4f}, '
          f'bright quartile {np.median(bright["core_resid"]):.4f}  ({time.time() - t0:.0f}s)', flush=True)
    dcorr = correction(dx, dy, v)
    corr = dcorr if corr is None else corr + dcorr
    np.save(OUT / f'psf_corr_iter{it}.npy', corr)
t.write(OUT / 'psf_fits_last.csv', overwrite=True)
