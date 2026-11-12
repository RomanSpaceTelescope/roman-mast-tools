# Step 4: forced CrowdPhot photometry of the master list on single L2 exposures
import os; os.environ.setdefault('M13_TAG', 'v5'); os.environ.setdefault('M13_PSF', 'full')
M13_DIR = '/home/mrizzo/roman-mast-tools/s3-nexus/01055/analysis/m13_work'
exec(open(M13_DIR + '/step3.py').read().split('# %% synthetic')[0])
from concurrent.futures import ThreadPoolExecutor
from photutils.psf import PSFPhotometry
L2 = REPO_L2 = Path('s3-nexus/01055/l2_mast/F146_wfi02')
WORK4 = Path(os.environ.get('M13_WORK4', M13_DIR + '/step4')); WORK4.mkdir(parents=True, exist_ok=True)
DUMO = os.environ.get('M13_DUMO') == '1'                 # add the L2 dumo array (corrects false jump splits)
MARGIN = 28                                              # native px around the box (dithers <= 6.2 px)
UPN = 4                                                  # native model samples per native px (CRDS sampling)
SIG_N = 0.375                                            # extra Gaussian, native px (drizzle_epsf notebook)

# %% master list (reference native px)
m = Table.read(OUT / 'master_box_x2300-2812_y1800-2312.csv')
for c in ('saturated', 'near_saturated'):
    m[c] = np.array([str(v) == 'True' for v in m[c]])
m['id'] = np.arange(len(m))
print(f'master: {len(m)} sources, {(~m["saturated"] & ~m["near_saturated"]).sum()} clean')

# %% native PSF: CRDS optical (+IPC) at 4 samples per native px ⊛ native pixel ⊛ Gaussian 0.375 px inside
# 4 native px; outside 5 px the empirical outer PSF of the drizzle (smooth there, same surface brightness)
opt = optical_psf(xc, yc)
NATIVE_PSF = os.environ.get('M13_NATIVE', 'corr')
if NATIVE_PSF == 'plain':
    k = box_kernel(UPN)
    core = convolve1d(convolve1d(opt, k, axis=0), k, axis=1)
    core = gaussian_filter(core, SIG_N * UPN)
else:
    # same as the drizzle model without the drop and output-pixel boxes, + the step-2 core correction,
    # at 16 samples per native px, then every 4th sample (centre on a sample)
    a16 = upsample(opt, (HALF + 8) * UP)
    kk = box_kernel(F)
    a16 = convolve1d(convolve1d(a16, kk, axis=0), kk, axis=1)
    a16 = gaussian_filter(a16, SIGMA0 * UP)
    cc = a16.shape[0] // 2
    a16 = a16[cc - HALF * UP:cc + HALF * UP + 1, cc - HALF * UP:cc + HALF * UP + 1]
    a16 = a16 / a16.sum() * UP**2 * opt.sum()
    a16 = corrected(a16, corr)
    core = a16[::4, ::4]                                      # 16 -> 4 samples per native px
    core *= opt.sum() / core.sum()                            # samples sum to the stamp total, as above
Afull = np.load(OUT / 'psf_drz_full.npy').astype(np.float64)     # 16 samples per native px, drz units
cf = Afull.shape[0] // 2
HN = 40                                                  # native half-size
outer = 16 * Afull[cf - HN * 16:cf + HN * 16 + 1:4, cf - HN * 16:cf + HN * 16 + 1:4]   # every 4th sample
c0 = core.shape[0] // 2
core = core[c0 - HN * UPN:c0 + HN * UPN + 1, c0 - HN * UPN:c0 + HN * UPN + 1]
core *= UPN**2                                           # ImagePSF units: sum/UPN^2 = fraction of flux
rN = np.hypot(*np.meshgrid(np.arange(-HN * UPN, HN * UPN + 1) / UPN, np.arange(-HN * UPN, HN * UPN + 1) / UPN))
ring = (rN >= 4) & (rN < 5)
print(f'native core vs drizzle outer at r 4-5 px: {core[ring].sum() / outer[ring].sum():.3f} (should be ~1)')
w = np.clip(rN - 4, 0, 1); w = w * w * (3 - 2 * w)
N = (1 - w) * core + w * outer
print(f'native PSF stamp {N.shape}, total {N.sum() / UPN**2:.4f} (drizzle full PSF {Afull.sum() / 16**2:.4f})')
if not os.environ.get('M13_ALL'): np.save(WORK4 / 'psf_native.npy', N.astype(np.float32))
psfN = ImagePSF(N, oversampling=UPN)

# %% exposures: ~10 spread over observations 4-13, plus a second exposure of the first visit
files = sorted(L2.glob('*_cal.asdf'))
pick = [f for f in files if f.name[17:20] == '001' and f.name[21:25] == '0001']        # visit 001, exposure 1 per obs
pick = [files[0], files[1]] + [f for f in pick if f != files[0]]
pick = pick[:int(os.environ.get('M13_NEXP', 11))]
if os.environ.get('M13_ALL'):                               # all 720: task K of N takes every N-th file
    K = int(os.environ.get('SLURM_ARRAY_TASK_ID', os.environ.get('M13_TASK', 0)))
    NT = int(os.environ.get('M13_NTASK', 1))
    pick = [f for f in files[K::NT] if not (WORK4 / 'parts' / f'{f.name[1:25]}.csv').exists()]
print('exposures:', [f.name[1:25] for f in pick])

ref_wcs = asdf.open(files[0], lazy_load=True)['roman']['meta']['wcs']
ra, dec = ref_wcs(np.asarray(m['x_nat'], float), np.asarray(m['y_nat'], float))
area_map = None

def load(f):
    af = asdf.open(f, lazy_load=True, memmap=False)
    r = af['roman']
    wcs = r['meta']['wcs']
    xp, yp = wcs.invert(ra, dec)
    x0, x1 = int(np.floor(np.nanmin(xp))) - MARGIN, int(np.ceil(np.nanmax(xp))) + MARGIN
    y0, y1 = int(np.floor(np.nanmin(yp))) - MARGIN, int(np.ceil(np.nanmax(yp))) + MARGIN
    x0, y0 = max(x0, 0), max(y0, 0); x1, y1 = min(x1, 4088), min(y1, 4088)
    s = np.s_[y0:y1, x0:x1]
    out = dict(name=f.name[1:25], start=str(r['meta']['exposure']['start_time']), x0=x0, y0=y0,
               xp=xp - x0, yp=yp - y0,
               data=np.array(r['data'][s], np.float64) + (np.array(r['dumo'][s], np.float64) if DUMO else 0), err=np.array(r['err'][s], np.float64),
               dq=np.array(r['dq'][s]))
    af.close()
    return out

# %% position refinement: free photutils fits of bright isolated clean stars -> affine per exposure
cl = ~m['saturated'] & ~m['near_saturated']
tr = cKDTree(np.c_[m['x_nat'], m['y_nat']])
iso = np.array([all(m['flux'][j] < 0.1 * m['flux'][i] for j in tr.query_ball_point((m['x_nat'][i], m['y_nat'][i]), 5) if j != i)
                for i in range(len(m))])
astro = np.flatnonzero(cl & iso & (m['flux_nat'] > 300) & (m['flux_nat'] < 20000))
print(f'{len(astro)} stars for the per-exposure astrometric correction')

def refine(e):
    d, er = e['data'], e['err']
    bad = ((e['dq'] & rcp.BAD_DQ_BITS) != 0) | ~np.isfinite(d) | ~np.isfinite(er) | (er <= 0)
    init = Table({'x': e['xp'][astro], 'y': e['yp'][astro], 'flux': np.asarray(m['flux_nat'])[astro]})
    phot = PSFPhotometry(psfN, fit_shape=(5, 5), aperture_radius=2,
                         localbkg_estimator=LocalBackground(8, 12, MMMBackground()))
    r = phot(np.where(bad, 0, d), error=np.where(bad, 1e10, er), mask=bad, init_params=init)
    dx, dy = np.asarray(r['x_fit']) - e['xp'][astro], np.asarray(r['y_fit']) - e['yp'][astro]
    ok = np.isfinite(dx) & np.isfinite(dy) & (np.hypot(dx, dy) < 1.5) & (np.asarray(r['flags']) == 0)
    X = np.c_[np.ones(len(astro)), e['xp'][astro], e['yp'][astro]]
    for it in range(4):
        cx_, *_ = np.linalg.lstsq(X[ok], dx[ok], rcond=None); cy_, *_ = np.linalg.lstsq(X[ok], dy[ok], rcond=None)
        rx, ry = dx - X @ cx_, dy - X @ cy_
        s = 1.4826 * np.median(np.hypot(rx, ry)[ok])
        ok &= np.hypot(rx, ry) < 3 * s
    X_all = np.c_[np.ones(len(m)), e['xp'], e['yp']]
    e['xp'] = e['xp'] + X_all @ cx_; e['yp'] = e['yp'] + X_all @ cy_
    e['astro'] = dict(n=int(ok.sum()), shift_x=float(np.median(dx[ok])), shift_y=float(np.median(dy[ok])),
                      rms_after=float(np.sqrt(np.mean(rx[ok]**2 + ry[ok]**2))), coef_x=cx_.tolist(), coef_y=cy_.tolist())
    return e

# %% forced CrowdPhot
FORCED = dict(min_separation=0.0, fit_type='simultaneous', fit_rad=float(os.environ.get('M13_FITRAD', 2.5)), kernel_rad=3, bkg_box_size=25,
              max_step=0.0, detect_sigma=1e9, prune=False, max_iter=1, min_iter=1,
              blend_threshold=0.25, blend_threshold_initial=0.5, blend_passes=2, few_sources=100)
def forced(e):
    from roman_crowdphot import crds_references
    area = asdf.open(crds_references('WFI02', 'F146', e['start'], ('area',))['area'])['roman']['data']
    a = np.asarray(area[e['y0']:e['y0'] + e['data'].shape[0], e['x0']:e['x0'] + e['data'].shape[1]], np.float64)
    d, er = e['data'] * a, e['err'] * a
    bad = ((e['dq'] & rcp.BAD_DQ_BITS) != 0) | ~np.isfinite(d) | ~np.isfinite(er) | (er <= 0)
    inside = (e['xp'] > 0) & (e['xp'] < d.shape[1] - 1) & (e['yp'] > 0) & (e['yp'] < d.shape[0] - 1)
    src = Table({'x': e['xp'][inside], 'y': e['yp'][inside], 'flux': np.asarray(m['flux_nat'])[inside]})
    cat, run = rcp.run_psf_job(np.where(bad, 0, d), np.where(bad, 1e10, er), bad.astype(np.uint8), N, UPN,
                               sources=src, fit=FORCED, jobdir=WORK4 / e['name'], write_residual=True)
    # output is Morton-sorted: match back by position
    dd, kk = cKDTree(np.c_[cat['x'], cat['y']]).query(np.c_[src['x'], src['y']])
    ids = np.asarray(m['id'])[inside]
    res = Table({'id': ids, 'exposure': [e['name']] * len(ids), 'x': src['x'] + e['x0'], 'y': src['y'] + e['y0'],
                 'flux': np.asarray(cat['flux'])[kk], 'flux_err': np.asarray(cat['flux_err'])[kk], 'match_dist': dd,
                 'start': [e['start']] * len(ids)})
    return res, run

if __name__ == '__main__' or True:
    t0 = time.time()
    with ThreadPoolExecutor(4) as ex:
        exps = list(ex.map(load, pick))
    print(f'loaded {len(exps)} cutouts in {time.time() - t0:.0f} s')
    for e in exps:
        refine(e)
        print(e['name'], 'astrometry', {k: (round(v, 4) if isinstance(v, float) else v) for k, v in e['astro'].items() if k in ('n', 'shift_x', 'shift_y', 'rms_after')})
    allres = []
    for e in exps:
        t1 = time.time()
        res, run = forced(e)
        allres.append(res)
        (WORK4 / 'parts').mkdir(exist_ok=True)
        res.write(WORK4 / 'parts' / f'{e["name"]}.csv', overwrite=True)
        json.dump(e['astro'], open(WORK4 / 'parts' / f'{e["name"]}_astro.json', 'w'))
        print(e['name'], f'forced: {len(res)} sources, max match dist {res["match_dist"].max():.1e} px, '
              f'residual MAD {run["residual_mad"]:.3f}, {time.time() - t1:.0f} s', flush=True)
    from astropy.table import vstack
    if os.environ.get('M13_ALL'):
        sys.exit(0)
    T = vstack(allres)
    T.write(WORK4 / 'forced_photometry.csv', overwrite=True)
    json.dump({e['name']: e['astro'] for e in exps}, open(WORK4 / 'astrometry.json', 'w'), indent=1)
