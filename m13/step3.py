# %% setup: reuse the step-2 notebook's model (cells up to and including the model section)
import json, os, sys, time
nb = json.load(open('/home/mrizzo/roman-mast-tools/notebooks/m13_timeseries_sca02.ipynb'))
code = [''.join(c['source']) for c in nb['cells'] if c['cell_type'] == 'code']
os.chdir('/home/mrizzo/roman-mast-tools/notebooks')
exec(code[0]); exec(code[1])                     # imports/constants, model functions
corr = np.load(OUT / 'psf_corr_drz.npy')
WORK = Path(os.environ.get('M13_WORK', '/home/mrizzo/roman-mast-tools/s3-nexus/01055/analysis/m13_work/step3'))
WORK.mkdir(parents=True, exist_ok=True)

HALF = int(os.environ.get('M13_HALF', 160))      # model half-size, drz px (CRDS stamp reaches 180)
ALPHA = float(os.environ.get('M13_ALPHA', 0.01))   # fractional model-error term in the fit errors
FLOOR = float(os.environ.get('M13_FLOOR', 0.05))   # DN/s floor added to ERR (crowding / PSF limit)
TAG = os.environ.get('M13_TAG', 'v4')
BOX = (2300, 2812, 1800, 2312)                   # native x0, x1, y0, y1
X0, X1, Y0, Y1 = [OS * v for v in BOX]
xc, yc = (BOX[0] + BOX[1]) / 2, (BOX[2] + BOX[3]) / 2
A = corrected(drizzle_model(optical_psf(xc, yc)), corr)      # ImagePSF units: sum = 16 x 0.98
if os.environ.get('M13_PSF') == 'full':                     # step-2 core + empirical outer PSF
    A = np.load(OUT / 'psf_drz_full.npy').astype(np.float64)
FIT = dict(fit_type='simultaneous', fit_rad=8.0, kernel_rad=12, bkg_box_size=100, min_separation=2.0,
           detect_sigma=5.0, max_iter=4, blend_threshold=0.25, blend_threshold_initial=0.5,
           blend_passes=2, min_iter=1, few_sources=100, max_step=1.0)

# %% synthetic flux-scale test: same stamp, known fluxes, noise like the box
rng = np.random.default_rng(1)
n = 400
syn = np.zeros((1024, 1024)); psf = ImagePSF(A, oversampling=UP)
tx, ty = rng.uniform(40, 984, n), rng.uniform(40, 984, n)
tf = 10 ** rng.uniform(4, 6, n)
yy, xx = np.mgrid[:1024, :1024]
for x, y, f in zip(tx, ty, tf):
    i, j = int(y), int(x)
    s = np.s_[max(i - HALF, 0):i + HALF + 1, max(j - HALF, 0):j + HALF + 1]
    syn[s] += psf.evaluate(xx[s], yy[s], flux=f, x_0=x, y_0=y)
syn += 50 + rng.normal(0, 2.0, syn.shape)
serr = np.sqrt(2.0**2 + (ALPHA * np.clip(syn - 50, 0, None))**2)
cat, run = rcp.run_psf_job(syn, serr, np.zeros(syn.shape, np.uint8), A, UP, fit=FIT, jobdir=WORK / f'synthetic_{TAG}')
print('synthetic:', len(cat), 'found of', n, run.get('t_fit'), 's; columns', cat.colnames)
d, k = cKDTree(np.c_[cat['x'], cat['y']]).query(np.c_[tx, ty])
ok = d < 0.5
r = np.asarray(cat['flux'])[k[ok]] / tf[ok]
print(f'synthetic: matched {ok.sum()}, flux out/in median {np.median(r):.4f} '
      f'(bright half {np.median(r[tf[ok] > 1e5]):.4f}), pos rms {np.sqrt(np.mean(d[ok]**2)):.3f} drz px')
FLUX_SCALE = 1 / np.median(r[tf[ok] > 1e5])
print(f'synthetic spurious (> 0.5 drz px from any input): {(cKDTree(np.c_[tx, ty]).query(np.c_[cat["x"], cat["y"]])[0] > 0.5).sum()}')

# %% real box
with fits.open(DRZ) as h:
    s = np.s_[Y0:Y1, X0:X1]
    data = np.array(h[0].section[s], np.float64); err = np.array(h['ERR'].section[s], np.float64)
    bad = ((np.array(h['DQ'].section[s]) > 0) | (np.array(h['NEXP'].section[s]) == 0) | ~np.isfinite(data)
           | ~np.isfinite(err) | (err <= 0))
print(f'box {data.shape}, bad {bad.mean():.2e}, median {np.nanmedian(data):.2f}, median err {np.nanmedian(err):.4f}')
from scipy import ndimage
from photutils.background import Background2D
blk = np.nanpercentile(data.reshape(16, 128, 16, 128), 20, axis=(1, 3))   # 20th pct per 128-px block
sky = ndimage.zoom(ndimage.median_filter(blk, 3), 128, order=1)
err_fit = np.sqrt(err**2 + (ALPHA * np.clip(data - sky, 0, None))**2 + FLOOR**2)
# saturated stars: cores dropped from many exposures (NEXP well below its local value) bias the
# CrowdPhot core fit low and leave their wings and spikes behind. Fit them first on their wings only.
with fits.open(DRZ) as h:
    nexp_box = np.array(h['NEXP'].section[s], float)
loc = ndimage.zoom(ndimage.median_filter(nexp_box[::8, ::8], 9), 8, order=1)
rel = nexp_box / loc
satmask = ndimage.binary_dilation(rel < 0.9, iterations=2) | ~np.isfinite(data)
lab, nlab = ndimage.label(rel < 0.5)
sz = np.bincount(lab.ravel())[1:]
cy, cx = np.array(ndimage.center_of_mass(np.ones_like(lab), lab, range(1, nlab + 1))).T
keep = sz >= 4
cx, cy, sz = cx[keep], cy[keep], sz[keep]
psf_big = ImagePSF(A, oversampling=UP)
work = np.nan_to_num(data) - sky
HS = 60
yyb, xxb = np.mgrid[-HS:HS + 1, -HS:HS + 1]
sat_rows = []
for x, y in sorted(zip(cx, cy), key=lambda p: -sz[list(cx).index(p[0])]):
    i, j = int(round(y)), int(round(x))
    if i < HS or j < HS or i > data.shape[0] - HS - 1 or j > data.shape[1] - HS - 1:
        continue
    sl = np.s_[i - HS:i + HS + 1, j - HS:j + HS + 1]
    # robust flux: median of data / unit model on unmasked pixels 16-60 drz px out where the model is
    # bright (neighbours only add light, so a least-squares wing fit comes out high)
    unit = psf_big.evaluate(xxb + j, yyb + i, flux=1.0, x_0=x, y_0=y)
    rr = np.hypot(xxb + j - x, yyb + i - y)
    use = (~satmask[sl]) & (rr > 16) & (rr < HS) & (unit > np.percentile(unit[(rr > 16) & (rr < HS)], 75))
    if use.sum() < 50:
        continue
    f = float(np.median(work[sl][use] / unit[use]))
    ferr = float(1.4826 * np.median(np.abs(work[sl][use] / unit[use] - f)) / np.sqrt(use.sum()))
    xf, yf = x - j + HS, y - i + HS
    sl2 = np.s_[max(i - HALF, 0):min(i + HALF + 1, data.shape[0]), max(j - HALF, 0):min(j + HALF + 1, data.shape[1])]
    gy, gx = np.mgrid[sl2]
    work[sl2] -= psf_big.evaluate(gx, gy, flux=f, x_0=xf + j - HS, y_0=yf + i - HS)
    sat_rows.append((x, y, f, ferr))
sat = Table(rows=sat_rows, names=('x', 'y', 'flux', 'flux_err'))
print(f'{len(sat)} saturated stars fitted on their wings; native fluxes', np.round(np.sort(sat['flux'])[-5:] / 16))
data_cp = work + sky                     # saturated stars removed
bad = bad | satmask
t0 = time.time()
cat, run = rcp.run_psf_job(data_cp, err_fit, bad.astype(np.uint8), A, UP, fit=FIT,
                           jobdir=WORK / f'box_{TAG}', write_residual=True)
print('box run', {k: run[k] for k in ('n_sources', 'n_failed', 'n_passes', 'residual_median', 'residual_mad', 't_fit')},
      f'{time.time() - t0:.0f} s')
cat = cat['x', 'y', 'flux', 'flux_err', 'significance', 'qfit', 'crowding', 'pass_number']
cat['flux'] = np.asarray(cat['flux'], float) * FLUX_SCALE
cat['saturated'] = False
for c in ('significance', 'qfit', 'crowding', 'pass_number'):
    sat[c] = np.nan if c != 'pass_number' else 0
sat['saturated'] = True
from astropy.table import vstack
cat = vstack([cat, sat])
FLUX_SCALE_SAT = 1.0
cat['flux_err'] = np.asarray(cat['flux_err'], float) * np.where(cat['saturated'], 1.0, FLUX_SCALE)
cat['x_drz'] = cat['x'] + X0; cat['y_drz'] = cat['y'] + Y0
cat['x_nat'] = (cat['x_drz'] + 0.5) / OS - 0.5; cat['y_nat'] = (cat['y_drz'] + 0.5) / OS - 0.5
cat['flux_nat'] = cat['flux'] / OS**2
cat.write(WORK / f'master_box_{TAG}.csv', overwrite=True)
np.save(WORK / f'data_cp_{TAG}.npy', data_cp.astype(np.float32))
print(cat[:5])
