"""Old (pixel-count) vs contour FWHM on the 744 WFI02 CrowdPhot ePSFs, the 8 means and STPSF."""
import glob, json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits
from scipy.ndimage import gaussian_filter
import roman_epsf as r
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif'})
ROOT = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/experiments/lflat_1006_cp59/dumo/01006/exposures'
OUT = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/experiments/epsf1006_wfi02'
F = ['F062', 'F087', 'F106', 'F129', 'F146', 'F158', 'F184', 'F213']
LAM = json.load(open(f'{OUT}/stpsf_ee50.json'))['lam']
# narrow-Gaussian test (undersampled regime)
y, x = np.mgrid[:101, :101]; test = []
for s in np.linspace(0.3, 0.9, 25):
    m = r.epsf_metrics(np.exp(-((x-50.2)**2+(y-49.9)**2)/(2*(4*s)**2)), 4)
    test.append((2.3548*s, m['fwhm_pix'], m['fwhm_contour_pix']))
test = np.array(test)
per = {f: [] for f in F}
for p in sorted(glob.glob(f'{ROOT}/*/*_sca02_epsf.fits')):
    d = fits.getdata(p).astype(float); f = fits.getheader(p)['FILTER'].strip()
    m = r.epsf_metrics(d, 4); per[f].append((m['fwhm_pix'], m['fwhm_contour_pix']))
res = {}
for f in F:
    a = np.array(per[f]); mean = fits.getdata(f'{OUT}/wfi02_{f}_mean_epsf.fits').astype(float)
    st = np.load(f'{OUT}/stpsf_{f}_det_epix.npy'); mm, ms = r.epsf_metrics(mean, 4), r.epsf_metrics(st, 4)
    res[f] = dict(n_unique_old=len(np.unique(a[:, 0].round(6))), n_unique_new=len(np.unique(a[:, 1].round(6))),
                  old_med=float(np.median(a[:, 0])), new_med=float(np.median(a[:, 1])), new_std=float(np.std(a[:, 1])),
                  mean_old=mm['fwhm_pix'], mean_new=mm['fwhm_contour_pix'],
                  stpsf_old=ms['fwhm_pix'], stpsf_new=ms['fwhm_contour_pix'])
    print(f, {k: round(v, 3) if isinstance(v, float) else v for k, v in res[f].items()})
print('gaussian test max |err| old %.3f new %.4f' % (np.abs(test[:, 1]-test[:, 0]).max(), np.abs(test[:, 2]-test[:, 0]).max()))
json.dump(res, open(f'{OUT}/fwhm_contour.json', 'w'), indent=1)
fig, ax = plt.subplots(1, 3, figsize=(17, 4.8), constrained_layout=True)
a = ax[0]; a.plot(test[:, 0], test[:, 1] - test[:, 0], 's-', label='pixel count (fwhm_pix)')
a.plot(test[:, 0], test[:, 2] - test[:, 0], 'o-', label='contour (fwhm_contour_pix)')
a.axhline(0, c='0.5'); a.set_xlabel('true Gaussian FWHM [native px]'); a.set_ylabel('measured − true [px]')
a.set_title('Undersampled Gaussian test, 4× oversampled'); a.legend()
a = ax[1]
for i, f in enumerate(F):
    d = np.array(per[f]); j = np.random.uniform(-.15, .15, len(d))
    a.scatter(i - .2 + j*.5, d[:, 0], s=6, c='C0', alpha=.5); a.scatter(i + .2 + j*.5, d[:, 1], s=6, c='C1', alpha=.5)
a.scatter([], [], c='C0', label='pixel count'); a.scatter([], [], c='C1', label='contour')
a.set_xticks(range(8), F); a.set_ylabel('FWHM [native px]'); a.legend(); a.set_title('744 WFI02 CrowdPhot ePSFs (1006)')
a = ax[2]; l = [LAM[f] for f in F]
a.plot(l, [res[f]['mean_new'] for f in F], 'ko-', lw=2, label='measured mean ePSF, contour')
a.plot(l, [res[f]['mean_old'] for f in F], 'k^:', mfc='none', label='measured mean ePSF, pixel count')
a.plot(l, [res[f]['stpsf_new'] for f in F], 's-', c='C2', label='STPSF+pixel+detector, contour')
a.plot(l, 1.03 * np.array(l) * 1e-6 / 2.36 * 206265 / .11, ':', c='0.5', label='1.03 λ/D')
a.set_xlabel('wavelength [µm]'); a.set_ylabel('FWHM [native px]'); a.legend(fontsize=9); a.set_title('FWHM vs wavelength')
fig.savefig(f'{OUT}/fwhm_contour_check.png', dpi=150)
