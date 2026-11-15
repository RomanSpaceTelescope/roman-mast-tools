exec(open('step3.py').read().split('# %% synthetic')[0])
from astropy.table import Table
with fits.open(DRZ) as h:
    data = np.array(h[0].section[Y0:Y1, X0:X1], np.float64)
res = np.fromfile(WORK / 'box_v2' / 'residual.f32', np.float32).reshape(data.shape)
m = Table.read(WORK / 'master_box_v2.csv')
print('residual NaN', np.isnan(res).sum(), ' data NaN', np.isnan(data).sum())
lab, nlab = __import__('scipy.ndimage', fromlist=['x']).label(np.isnan(data))
from scipy import ndimage
cy, cx = np.array(ndimage.center_of_mass(np.ones_like(lab), lab, range(1, nlab + 1))).T
d, _ = cKDTree(np.c_[m['x'], m['y']]).query(np.c_[cx, cy])
print(f'{nlab} holes: fitted source within 3 drz px of {np.sum(d < 3)}; fluxes of nearest', np.round(np.asarray(m["flux_nat"])[_[:5]]))
i = np.argmax(m['flux']); x0, y0, f0 = m['x'][i], m['y'][i], m['flux'][i]
print('brightest', x0, y0, f0 / 16, 'native DN/s')
psf = ImagePSF(A, oversampling=UP)
yy, xx = np.mgrid[:data.shape[0], :data.shape[1]]
s = np.s_[int(y0) - 160:int(y0) + 161, int(x0) - 160:int(x0) + 161]
mod = psf.evaluate(xx[s], yy[s], flux=f0, x_0=x0, y_0=y0)
dd = data[s] - np.nanpercentile(data[s], 10)
r = np.hypot(xx[s] - x0, yy[s] - y0); th = np.degrees(np.arctan2(yy[s] - y0, xx[s] - x0)) % 360
ann = (r > 60) & (r < 150)
bins = np.arange(0, 361, 5)
dm = np.array([np.nanmedian(dd[ann & (th >= a) & (th < a + 5)]) for a in bins[:-1]])
mm = np.array([np.median(mod[ann & (th >= a) & (th < a + 5)]) for a in bins[:-1]])
fig, ax = plt.subplots(1, 3, figsize=(16, 4.8))
ax[0].plot(bins[:-1], dm / f0 * 1e6, label='data'); ax[0].plot(bins[:-1], mm / f0 * 1e6, label='model')
ax[0].set(xlabel='angle (deg, from +x)', ylabel='median per px / flux x1e6 (r 15-37 native px)'); ax[0].legend()
lim = np.nanpercentile(dd, 99)
ax[1].imshow(np.arcsinh(dd / (lim / 50)), origin='lower', cmap='gray'); ax[1].set_title('data')
ax[2].imshow(np.arcsinh(mod / (lim / 50)), origin='lower', cmap='gray'); ax[2].set_title('model')
fig.savefig(WORK / 'spikes.png', dpi=70)
print('spike angles data (top 6 bins):', bins[np.argsort(dm)[-6:]], ' model:', bins[np.argsort(mm)[-6:]])
print('ratio data/model in annulus (median over angles):', np.median(dm / mm).round(2), ' at model spike peaks:', np.median((dm / mm)[np.argsort(mm)[-6:]]).round(2))
