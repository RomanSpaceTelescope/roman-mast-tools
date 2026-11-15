# Empirical outer PSF (r > 4-6 native px) from the saturated stars of the whole SCA
import os; os.environ.setdefault('M13_TAG', 'outer')
exec(open('/home/mrizzo/m13_work/step3.py').read().split('# %% synthetic')[0])
from scipy import ndimage
from concurrent.futures import ThreadPoolExecutor

# 1. saturated stars on the native stack: NEXP well below its local value
with fits.open(NAT, memmap=False) as h:
    nat = np.array(h[0].data, np.float64); nexp = np.array(h['NEXP'].data, float)
loc = ndimage.zoom(ndimage.median_filter(nexp[::8, ::8], 9), 8, order=1)[:4088, :4088]
rel = nexp / np.maximum(loc, 1)
lab, nlab = ndimage.label(rel < 0.5)
sz = np.bincount(lab.ravel())[1:]
cyx = np.array(ndimage.center_of_mass(np.ones_like(lab), lab, range(1, nlab + 1)))
keep = (sz >= 1) & (cyx[:, 1] > 45) & (cyx[:, 1] < 4042) & (cyx[:, 0] > 45) & (cyx[:, 0] < 4042)
cyx, sz = cyx[keep], sz[keep]
# isolated from other saturated stars (their halos would not average out)
tr = cKDTree(cyx[:, ::-1])
iso = np.array([len(tr.query_ball_point(p, 30)) == 1 for p in cyx[:, ::-1]])
cyx, sz = cyx[iso], sz[iso]
r_sat = np.sqrt(sz / np.pi)                                     # native px
print(f'{nlab} saturated regions, {len(cyx)} usable (edge, isolated within 30 native px); '
      f'core radius native px pct 10/50/90 {np.percentile(r_sat, [10, 50, 90]).round(2)}')

# sky: 20th percentile in 32-native-px blocks of the native stack, in drz px values (same DN/s per native area)
blk = np.nanpercentile(np.where(rel > 0.9, nat, np.nan)[:4064, :4064].reshape(127, 32, 127, 32), 20, axis=(1, 3))
sky_nat = ndimage.zoom(ndimage.median_filter(blk, 5), 32, order=1)

# 2. drizzle stamps
HS = HALF                                                       # 160 drz px = 40 native
xd = (cyx[:, 1] + 0.5) * OS - 0.5; yd = (cyx[:, 0] + 0.5) * OS - 0.5
def one(k):
    i, j = int(round(yd[k])), int(round(xd[k]))
    sl = np.s_[i - HS:i + HS + 1, j - HS:j + HS + 1]
    with fits.open(DRZ) as h:
        d = np.array(h[0].section[sl], np.float32); ne = np.array(h['NEXP'].section[sl], np.float32)
    return d, ne
cache = WORK / 'outer_stamps.npz'
if cache.exists() and len(np.load(cache)['xd']) == len(xd):
    z = np.load(cache); D, NE = z['D'], z['NE']
else:
    t0 = time.time()
    with ThreadPoolExecutor(16) as ex:
        out = list(ex.map(one, range(len(xd))))
    D = np.array([o[0] for o in out]); NE = np.array([o[1] for o in out])
    np.savez(cache, D=D, NE=NE, xd=xd)
    print(f'{len(xd)} stamps in {time.time() - t0:.0f} s')
ok = np.array([d.shape == (2 * HS + 1, 2 * HS + 1) for d in D])

# 3. normalise by the first unsaturated ring with the step-2 model (good out to 5 native px)
psf = ImagePSF(A, oversampling=UP)
yy, xx = np.mgrid[-HS:HS + 1, -HS:HS + 1].astype(float)
NC0 = A.shape[0] // 2
ratio, rows = [], []
for k in np.flatnonzero(ok):
    i, j = int(round(yd[k])), int(round(xd[k]))
    dx, dy = xd[k] - j, yd[k] - i
    unit = psf.evaluate(xx, yy, flux=1.0, x_0=dx, y_0=dy)
    rr = np.hypot(xx - dx, yy - dy)
    sky = sky_nat[int(round(cyx[k, 0])), int(round(cyx[k, 1]))]
    d = D[k] - sky
    ne_ok = NE[k] > 0.9 * np.median(NE[k][rr > 100])
    r0 = max(OS * r_sat[k] + 4, 12)
    ring = (rr >= r0) & (rr < r0 + 8) & ne_ok
    if ring.sum() < 30 or r0 > 28:
        continue
    f = np.median(d[ring] / unit[ring])                       # median: neighbours only add light
    if not f > 0:
        continue
    ratio.append(np.where(ne_ok & (rr >= r0), d / f, np.nan))
    rows.append((k, cyx[k, 1], cyx[k, 0], f / 16, r0))
ratio = np.array(ratio)
stars = Table(rows=rows, names=('k', 'x_nat', 'y_nat', 'flux_nat', 'r_norm'))
print(f'{len(stars)} stars normalised; native flux pct 10/50/90 {np.percentile(stars["flux_nat"], [10, 50, 90]).round(0)}')

# 4. median stack on the drz grid (nearest pixel; the outer PSF is smooth on a 1-drz-px scale)
# median over the brightest third: the CRDS halo level is right to ~7 % for them at all radii, and
# leftover cluster light is smallest relative to their halo (fainter saturated stars sit in brighter light)
br = np.asarray(stars['flux_nat']) >= np.quantile(stars['flux_nat'], 2 / 3)
emp = np.nanmedian(ratio[br], axis=0)
nst = np.isfinite(ratio[br]).sum(0)
print(f'outer PSF from the {br.sum()} brightest (native flux > {stars["flux_nat"][br].min():.0f})')
emp = np.where(nst >= 10, emp, np.nan)
emp_median = emp
rr0 = np.hypot(xx, yy)
# radial: data vs step-2 model
Aup = psf.evaluate(xx, yy, flux=1.0, x_0=0, y_0=0)
for lo, hi in ((12, 16), (16, 24), (24, 40), (40, 80), (80, 120), (120, 160)):
    m = (rr0 >= lo) & (rr0 < hi) & np.isfinite(emp)
    print(f'r {lo / 4:5.1f}-{hi / 4:5.1f} native: empirical / model = {np.nanmean(emp[m]) / Aup[m].mean():.3f}, n stars {np.median(nst[m]):.0f}')

# 5. new model on the model grid: step-2 model inside 16 drz px, empirical outside 24, smoothstep between
emp_s = ndimage.gaussian_filter(np.nan_to_num(emp, nan=0.0), 1.0)
tt = np.arange(A.shape[0]) - NC0
coords = np.meshgrid(tt / UP + HS, tt / UP + HS, indexing='ij')
fine_emp = ndimage.map_coordinates(emp_s, coords, order=1, mode='constant')
rf = np.hypot(*np.meshgrid(tt / UP, tt / UP))
w = np.clip((rf - 16) / 8, 0, 1); w = w * w * (3 - 2 * w)
A_new = (1 - w) * A + w * fine_emp
A_new = np.where(rf > HS - 2, 0, A_new)
np.save(OUT / 'psf_drz_full.npy', A_new.astype(np.float32))
print(f'model total: step 2 {A.sum() / UP**2:.4f}, with empirical halo {A_new.sum() / UP**2:.4f} (x flux)')

fig, ax = plt.subplots(1, 3, figsize=(17, 5.2))
v = 1e-6
for a, img, t in ((ax[0], np.arcsinh(emp / v), 'empirical (median of saturated stars)'),
                  (ax[1], np.arcsinh(Aup / v), 'step-2 model (CRDS + core correction)')):
    a.imshow(img, origin='lower', cmap='gray', extent=(-40, 40, -40, 40), vmin=0, vmax=np.arcsinh(1e-3 / v))
    a.set_title(t); a.set_xlabel('native px')
rb = np.arange(4, 160, 2)
pe = [np.nanmean(emp[(rr0 >= r) & (rr0 < r + 2)]) for r in rb]
pm = [Aup[(rr0 >= r) & (rr0 < r + 2)].mean() for r in rb]
ax[2].semilogy(rb / 4, pe, label='empirical'); ax[2].semilogy(rb / 4, pm, label='step-2 model')
ax[2].set(xlabel='radius (native px)', ylabel='per drz px / flux', title=f'{len(stars)} saturated stars'); ax[2].legend()
plt.tight_layout(); fig.savefig(WORK / 'outer_psf.png', dpi=70)
stars.write(OUT / 'psf_outer_stars.csv', overwrite=True)

