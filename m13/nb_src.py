# %% [markdown]
# # M13 (1055) F146 SCA 2 time series: PSF for the master list
#
# Plan (`notebooks/m13_timeseries_next_steps.md`): one master star list from the deep ×4 drizzle of the
# 720 small-dither exposures (observations 4–13) → CrowdPhot fluxes at fixed positions on each
# exposure → relative zeropoints → light curves.
#
# This notebook is step 2: the PSF model for the drizzle (reference grid = exposure
# `0105501001001004001_0001`'s SCA02 pixels; drizzle px → native px: `x_nat = (x_drz + 0.5)/4 − 0.5`).
#
# Model = CRDS optical PSF (`roman_wfi_epsf`, 1/4 native px, not pixel-integrated, sum 0.98),
# bilinear between the 3×3 grid nodes, upsampled to 1/16 native px with the centre on a sample,
# ⊛ native pixel (16 samples) ⊛ drizzle drop (PIXFRAC 0.7 → 11.2) ⊛ output pixel (4)
# ⊛ Gaussian σ = 1.5 drz px (the earlier notebook `drizzle_epsf_m13_sca02.ipynb` found the CRDS PSF too sharp),
# **plus an empirical correction**: the median residual / flux of ~1400 bright isolated stars on the
# 1/4-drz-px grid, iterated. The corrected model is rescaled to the same total as the
# uncorrected one (0.98 of the flux inside the 81×81 drz px stamp), so the fitted flux keeps its meaning:
# summed drizzle flux, native flux = flux / 16.

# %%
import os, time, warnings
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
import asdf
from astropy.io import fits
from astropy.table import Table, join
from scipy.ndimage import map_coordinates, convolve1d, gaussian_filter
from scipy.spatial import cKDTree
from scipy.stats import binned_statistic_2d
from photutils.detection import find_peaks
from photutils.psf import ImagePSF, PSFPhotometry
from photutils.background import LocalBackground, MMMBackground
warnings.filterwarnings('ignore', module='photutils')

if Path.cwd().name == 'notebooks':
    os.chdir('..')
import roman_crowdphot as rcp

STACK = Path('s3-nexus/01055/exposures/v0105501001001004001_prog01055_filter_F146_dither01_stack720')
NAT, DRZ = STACK / 'sca_02.fits', STACK / 'drizzle_x4' / 'sca_02.fits'
OUT = Path('s3-nexus/01055/analysis/m13_timeseries_sca02')   # PSF products for steps 3-4
OUT.mkdir(parents=True, exist_ok=True)
DETECTOR, FILTER, START = 'WFI02', 'F146', '2026-10-02T04:01:42.454'   # exposure 004001_0001, for CRDS
CORE = (1900, 2000)   # cluster core, native px
R_MIN = 1100          # PSF stars at least this far from the core (native px)
SPEC, DEFOCUS = 'G2V', 0
OS, UP = 4, 4         # drizzle px per native px; model samples per drizzle px
F = OS * UP           # model samples per native px
SIGMA0 = 1.5          # extra Gaussian, drizzle px
HALF = 40             # model half-size, drizzle px
H = 40                # star cutout half-size, drizzle px
RCORR = 20            # correction radius, drizzle px
N_ITER = 3

# %% [markdown]
# ## 1. Model

# %%
epsf_path = rcp.crds_references(DETECTOR, FILTER, START, reftypes=('epsf',))['epsf']
af = asdf.open(epsf_path)
meta = af['roman']['meta']
cube = np.asarray(af['roman']['psf'][list(meta['defocus']).index(DEFOCUS),
                                     list(meta['spectral_type']).index(SPEC)], np.float64)
px, py = np.array(meta['pixel_x']), np.array(meta['pixel_y'])
gx, gy = np.unique(px), np.unique(py)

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
    """Unit-sum 1-D kernel: overlap of a width-w box with each unit sample."""
    n = int(np.ceil(w / 2 + 0.5))
    k = np.arange(-n, n + 1)
    ker = np.clip(np.minimum(k + .5, w / 2) - np.maximum(k - .5, -w / 2), 0, None)
    return ker / ker.sum()

def upsample(opt, half_fine, per_native=F):
    """CRDS stamp (4 samples per native px) -> per_native samples per native px, centre on a sample."""
    c = (opt.shape[0] - 1) / 2
    t = np.arange(-half_fine, half_fine + 1) / (per_native / 4) + c
    a = map_coordinates(opt, np.meshgrid(t, t, indexing='ij'), order=3, mode='constant')
    return a * opt.sum() / a.sum()

def drizzle_model(opt, sigma=SIGMA0, pixfrac=0.7):
    """ImagePSF array (UP samples per drz px, sum = UP**2 x stamp sum 0.98), no correction."""
    a = upsample(opt, (HALF + 8) * UP)
    for w in (F, pixfrac * OS * UP, UP):          # native px, drop, output px
        k = box_kernel(w)
        a = convolve1d(convolve1d(a, k, axis=0), k, axis=1)
    if sigma:
        a = gaussian_filter(a, sigma * UP)
    c = a.shape[0] // 2
    a = a[c - HALF * UP:c + HALF * UP + 1, c - HALF * UP:c + HALF * UP + 1]
    return a / a.sum() * UP**2 * opt.sum()

NC = RCORR * UP
def corrected(A, corr):
    """Add the correction to the centre of a model array, keep its total."""
    if corr is None:
        return A
    c0 = A.shape[0] // 2
    B = A.copy()
    B[c0 - NC:c0 + NC + 1, c0 - NC:c0 + NC + 1] += corr
    return B * A.sum() / B.sum()

o = optical_psf(2048, 2048)
n = o.shape[0]; yy0, xx0 = np.mgrid[:n, :n]; c = (n - 1) / 2
print(Path(epsf_path).name, SPEC, f'defocus {DEFOCUS}; stamp {o.shape}, sum {o.sum():.4f}; '
      f'centroid {((o * xx0).sum() / o.sum() - c) / 4:+.3f}, {((o * yy0).sum() / o.sum() - c) / 4:+.3f} native px '
      '(asymmetric wings; the fits absorb it)')

# %% [markdown]
# ## 2. Bright isolated stars (native 720 stack)
#
# Peak 150–20000 DN/s, no other peak > 3 % of theirs within 10 native px, no bad DQ / zero NEXP in
# the central 7×7 px, > 1100 px from the core.

# %%
with fits.open(NAT, memmap=False) as h:      # NEXP has BZERO: no memmap
    nat = np.array(h[0].data, np.float64); ndq = np.array(h['DQ'].data); nexp = np.array(h['NEXP'].data)
img = np.nan_to_num(nat)
allpk = find_peaks(img, threshold=np.nanmedian(nat) + 5, box_size=3)
apx, apy, apv = (np.asarray(allpk[k], float) for k in ('x_peak', 'y_peak', 'peak_value'))
tree = cKDTree(np.c_[apx, apy])
cand = np.flatnonzero((apv >= 150) & (apv <= 20000) & (np.hypot(apx - CORE[0], apy - CORE[1]) > R_MIN)
                      & (apx > 30) & (apx < 4058) & (apy > 30) & (apy < 4058))
sel = []
for k in cand:
    if any(apv[m] > 0.03 * apv[k] for m in tree.query_ball_point((apx[k], apy[k]), 10) if m != k):
        continue
    x, y = int(apx[k]), int(apy[k])
    if (ndq[y - 3:y + 4, x - 3:x + 4] & rcp.BAD_DQ_BITS).any() or (nexp[y - 3:y + 4, x - 3:x + 4] == 0).any():
        continue
    sel.append(k)
stars = Table([apx[sel], apy[sel], apv[sel]], names=('x', 'y', 'peak'))
print(f'{len(allpk)} peaks, {len(cand)} candidates, {len(stars)} bright isolated stars')

fig, ax = plt.subplots(figsize=(7, 7))
ax.imshow(np.arcsinh(img / 2), origin='lower', cmap='gray', vmin=0, vmax=6)
ax.plot(stars['x'], stars['y'], 'o', mfc='none', mec='r', ms=4)
ax.set_title(f'{len(stars)} PSF stars on the native 720 stack')
plt.show()

# %% [markdown]
# ## 3. Drizzle cutouts (81×81 drz px, cached in OUT)

# %%
from concurrent.futures import ThreadPoolExecutor
xd = (np.asarray(stars['x']) + 0.5) * OS - 0.5
yd = (np.asarray(stars['y']) + 0.5) * OS - 0.5
ci, cj = np.round(yd).astype(int) - H, np.round(xd).astype(int) - H     # cutout origins
cache = OUT / 'psf_cutouts.npz'
if cache.exists() and np.array_equal(np.load(cache)['ci'], ci):
    z = np.load(cache); cut, cerr, cbad = z['cut'], z['err'], z['bad']
else:
    def one(k):
        s = np.s_[ci[k]:ci[k] + 2 * H + 1, cj[k]:cj[k] + 2 * H + 1]
        with fits.open(DRZ) as h:              # 4 GB per extension: .section only
            return (np.array(h[0].section[s], np.float32), np.array(h['ERR'].section[s], np.float32),
                    (np.array(h['DQ'].section[s]) > 0) | (np.array(h['NEXP'].section[s]) == 0))
    t0 = time.time()
    with ThreadPoolExecutor(16) as ex:
        r = list(ex.map(one, range(len(stars))))
    cut, cerr, cbad = (np.array([q[i] for q in r]) for i in range(3))
    np.savez(cache, cut=cut, err=cerr, bad=cbad, ci=ci, cj=cj)
    print(f'read {len(stars)} cutouts in {time.time() - t0:.0f} s')
print(cut.shape, f'bad px {cbad.mean():.1e}')

# %% [markdown]
# ## 4. Fit, stack the residuals, iterate
#
# Each star: its local model (+ correction), photutils `PSFPhotometry` 17×17 drz px, local sky 30–40 drz px.
# Residual / flux of every pixel within 20 drz px goes into a median on the model grid (1/4 drz px) by its
# offset from the fitted centre; smoothed (σ 1 sample), a flat floor (median at 15–20 drz px: sky and
# neighbours) removed, tapered to 0 over the last 5 drz px, added to the correction. Score = median over
# stars of Σ|residual| / flux within r ≤ 8 drz px (2 native px).

# %%
yy, xx = np.mgrid[-H:H + 1, -H:H + 1].astype(float)
_local = {}
def local_model(k):
    if k not in _local:
        _local[k] = drizzle_model(optical_psf(stars['x'][k], stars['y'][k]))
    return _local[k]

def fit_all(corr=None):
    rows, dxs, dys, vals = [], [], [], []
    for k in range(len(stars)):
        psf = ImagePSF(corrected(local_model(k), corr), oversampling=UP)
        d = cut[k].astype(float); e = cerr[k].astype(float); m = cbad[k] | ~np.isfinite(d)
        x0, y0 = xd[k] - cj[k], yd[k] - ci[k]
        phot = PSFPhotometry(psf, fit_shape=(17, 17), aperture_radius=6,
                             localbkg_estimator=LocalBackground(30, 40, MMMBackground()))
        try:
            r = phot(d, error=e, mask=m, init_params=Table({'x': [x0], 'y': [y0]}))
        except Exception:
            continue
        xf, yf, f, b = (float(r[c][0]) for c in ('x_fit', 'y_fit', 'flux_fit', 'local_bkg'))
        if not (f > 0) or abs(xf - x0) > 2 or abs(yf - y0) > 2:
            continue
        mod = psf.evaluate(xx + H, yy + H, flux=f, x_0=xf, y_0=yf)
        res = (d - b - mod) / f
        rr = np.hypot(xx + H - xf, yy + H - yf)
        ap = np.nansum((d - b)[(rr <= 20) & ~m]) / np.nansum(mod[(rr <= 20) & ~m])
        rows.append((k, xf + cj[k], yf + ci[k], f, b, np.nansum(np.abs(res[(rr <= 8) & ~m])), ap,
                     int(r['flags'][0])))
        use = (rr <= RCORR) & ~m & np.isfinite(res)
        dxs.append((xx + H - xf)[use]); dys.append((yy + H - yf)[use]); vals.append(res[use])
    t = Table(rows=rows, names=('k', 'x_drz', 'y_drz', 'flux', 'bkg', 'core_resid', 'ap_over_model', 'flags'))
    return t, np.concatenate(dxs), np.concatenate(dys), np.concatenate(vals)

edges = (np.arange(-NC, NC + 2) - 0.5) / UP
rc = np.hypot(*np.meshgrid(edges[:-1] + .5 / UP, edges[:-1] + .5 / UP))
def correction(dx, dy, v, smooth=1.0):
    med = np.nan_to_num(binned_statistic_2d(dy, dx, v, 'median', bins=[edges, edges]).statistic)
    med = gaussian_filter(med, smooth)
    med -= np.median(med[(rc > 15) & (rc <= RCORR)])
    return med * np.clip((RCORR - rc) / 5, 0, 1)

corr, hist, fits_it = None, [], {}
for it in range(N_ITER + 1):
    t0 = time.time()
    t, dx, dy, v = fit_all(corr)
    g = t[t['flags'] == 0]
    bq = g['flux'] > np.quantile(g['flux'], .75)
    hist.append((it, len(g), np.median(g['core_resid']), np.median(g['core_resid'][bq]),
                 np.median(g['ap_over_model']), np.median(g['flux'])))
    fits_it[it] = (g, dx, dy, v)
    print(f'iter {it}: {len(g)} stars, core resid {hist[-1][2]:.4f} (bright quartile {hist[-1][3]:.4f}), '
          f'aperture/model {hist[-1][4]:.4f}, median flux {hist[-1][5]:.0f}  ({time.time() - t0:.0f} s)')
    if it < N_ITER:
        dc = correction(dx, dy, v)
        corr = dc if corr is None else corr + dc
hist = Table(rows=hist, names=('iter', 'n', 'core_resid', 'core_resid_bright', 'ap_over_model', 'median_flux'))

# %% [markdown]
# ## 5. Checks: stacked residual, correction, field dependence

# %%
def stacked(dx, dy, v, half=12):
    b = np.arange(-half - .5, half + 1)
    return binned_statistic_2d(dy, dx, v, 'median', bins=[b, b]).statistic

S0, S1 = stacked(*fits_it[0][1:]), stacked(*fits_it[N_ITER][1:])
lim = np.nanmax(np.abs(S0))
fig, ax = plt.subplots(1, 3, figsize=(16, 4.8))
for a, s, ttl in ((ax[0], S0, f'nominal + σ {SIGMA0}'), (ax[1], S1, f'corrected (iter {N_ITER})')):
    im = a.imshow(s, origin='lower', cmap='RdBu_r', vmin=-lim, vmax=lim, extent=(-12.5, 12.5, -12.5, 12.5))
    a.set_title(f'median residual / flux per drz px\n{ttl}'); a.set_xlabel('drz px')
    plt.colorbar(im, ax=a, fraction=0.046)
im = ax[2].imshow(corr, origin='lower', cmap='RdBu_r', extent=(-RCORR, RCORR, -RCORR, RCORR))
ax[2].set_title('correction (model grid, ImagePSF units)'); plt.colorbar(im, ax=ax[2], fraction=0.046)
plt.tight_layout(); plt.show()

g0, g1 = fits_it[0][0], fits_it[N_ITER][0]
for name, g in (('nominal', g0), ('corrected', g1)):
    xn, yn = (g['x_drz'] + .5) / OS - .5, (g['y_drz'] + .5) / OS - .5
    q = [f'{np.median(g["core_resid"][((xn > 2048) == sx) & ((yn > 2048) == sy)]):.3f}'
         for sy in (False, True) for sx in (False, True)]
    print(f'{name:9s} core resid by quadrant (x<,y<  x>,y<  x<,y>  x>,y>): {"  ".join(q)}')
j = join(g0['k', 'flux'], g1['k', 'flux'], keys='k')
print(f'flux corrected / nominal: median {np.median(j["flux_2"] / j["flux_1"]):.4f}')

fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
xn, yn = (g1['x_drz'] + .5) / OS - .5, (g1['y_drz'] + .5) / OS - .5
sc = ax[0].scatter(xn, yn, c=g1['core_resid'], s=6, vmin=0, vmax=0.08, cmap='viridis')
ax[0].set(aspect='equal', title='core residual per star (corrected)', xlabel='x native', ylabel='y native')
plt.colorbar(sc, ax=ax[0])
ax[1].semilogx(g0['flux'] / 16, g0['ap_over_model'], '.', ms=2, label='nominal')
ax[1].semilogx(g1['flux'] / 16, g1['ap_over_model'], '.', ms=2, label='corrected')
ax[1].axhline(1, c='k', lw=.5)
ax[1].set(ylim=(0.9, 1.15), xlabel='native flux (DN/s)', ylabel='aperture (r 5 native px) / model')
ax[1].legend(); plt.tight_layout(); plt.show()

# %% [markdown]
# ## 6. Save
#
# `psf_corr_drz.npy` = correction on the model grid (161×161, 4 samples per drz px, centre = centre sample);
# use `corrected(drizzle_model(optical_psf(x_nat, y_nat)), corr)` as the CrowdPhot / photutils stamp
# (oversampling 4 in drz px). Fitted flux / 16 = native flux.

# %%
np.save(OUT / 'psf_corr_drz.npy', corr)
hist.write(OUT / 'psf_iterations.csv', overwrite=True)
g1.write(OUT / 'psf_star_fits.csv', overwrite=True)
print('wrote', *(OUT / n for n in ('psf_corr_drz.npy', 'psf_iterations.csv', 'psf_star_fits.csv')))
print(hist)
