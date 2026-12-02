"""Money plot: contour FWHM and ellipticity of the 744 WFI02 CrowdPhot ePSFs (1006 cp59), per filter and per epoch."""
import glob, json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits
import roman_epsf as r
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif'})
ROOT = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/experiments/lflat_1006_cp59/dumo/01006/exposures'
OUT = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/experiments/epsf1006_wfi02'
FIG = 'notes/figures/psf_fwhm_ellip'
F = ['F062', 'F087', 'F106', 'F129', 'F146', 'F158', 'F184', 'F213']
LAM = json.load(open(f'{OUT}/stpsf_ee50.json'))['lam']
rows = []
for p in sorted(glob.glob(f'{ROOT}/*/*_sca02_epsf.fits')):
    h = fits.getheader(p)
    if h.get('EPSFSRC') != 'crowdphot': continue
    m = r.epsf_metrics(fits.getdata(p).astype(float), 4)
    rows.append((h['FILTER'].strip(), h['EXPOSURE'], m['fwhm_contour_pix'], m['ellipticity'], m['ee50_pix'] if 'ee50_pix' in m else h['EE50']))
st = {f: r.epsf_metrics(np.load(f'{OUT}/stpsf_{f}_det_epix.npy'), 4) for f in F}
res = {}
fig, ax = plt.subplots(2, 3, figsize=(20, 9), constrained_layout=True)
cm = plt.get_cmap('turbo')
for i, f in enumerate(F):
    d = [x for x in rows if x[0] == f]; fw = np.array([x[2] for x in d]); el = np.array([x[3] for x in d])
    lam = LAM[f] if isinstance(LAM, dict) else LAM[i]; c = cm(i / 7)
    res[f] = dict(n=len(d), lam_um=lam, fwhm_med=float(np.median(fw)), fwhm_p16_84=list(np.percentile(fw, [16, 84])),
                  ell_med=float(np.median(el)), ell_p16_84=list(np.percentile(el, [16, 84])),
                  stpsf_fwhm=st[f]['fwhm_contour_pix'], stpsf_ell=st[f]['ellipticity'])
    j = np.random.default_rng(i).uniform(-.012, .012, len(d)) * 4
    ax[0, 0].scatter(lam + j * .05, fw, s=6, color=c, alpha=.4)
    ax[0, 0].errorbar(lam, np.median(fw), yerr=np.std(fw), fmt='o', color='k', ms=6, zorder=5)
    ax[0, 0].plot(lam, st[f]['fwhm_contour_pix'], 'D', mfc='none', mec='r', ms=9, zorder=6)
    ax[0, 1].scatter(lam + j * .05, el, s=6, color=c, alpha=.4)
    ax[0, 1].errorbar(lam, np.median(el), yerr=np.std(el), fmt='o', color='k', ms=6, zorder=5)
    ax[0, 1].plot(lam, st[f]['ellipticity'], 'D', mfc='none', mec='r', ms=9, zorder=6)
    ax[0, 2].errorbar(lam, np.median(fw) / st[f]['fwhm_contour_pix'], yerr=np.std(fw) / st[f]['fwhm_contour_pix'], fmt='o', color=c, ms=7)
    ax[1, 2].errorbar(lam, np.median(el) - st[f]['ellipticity'], yerr=np.std(el), fmt='s', color=c, ms=7)
    k = np.arange(len(d))
    ax[1, 0].plot(k, fw / np.median(fw) - 1, '.-', color=c, lw=.6, ms=3, label=f)
    ax[1, 1].scatter(fw, el, s=8, color=c, alpha=.6, label=f)
pxas = 0.11
ax[0, 2].axhline(1, c='0.5'); ax[0, 2].set_ylabel('FWHM measured / STPSF'); ax[0, 2].set_title('FWHM: measured vs STPSF (WFI02 centre)')
ax[1, 2].axhline(0, c='0.5'); ax[1, 2].set_ylabel('ellipticity measured − STPSF'); ax[1, 2].set_title('Ellipticity: measured vs STPSF')
for a in ax[:, 2]: a.set_xlabel(r'pivot wavelength [$\mu$m]')
for a in ax[0]: a.set_xlabel(r'pivot wavelength [$\mu$m]')
ax[0, 0].set_ylabel('contour FWHM [native px]'); ax[0, 0].set_title('FWHM: ePSFs (dots), median ± σ (black), STPSF (red ◇)')
s = ax[0, 0].secondary_yaxis('right', functions=(lambda v: v * pxas, lambda v: v / pxas)); s.set_ylabel('arcsec')
ax[0, 1].set_ylabel('moment ellipticity 1 − b/a'); ax[0, 1].set_title('Ellipticity per ePSF')
ax[1, 0].set_xlabel('exposure index (time order within filter)'); ax[1, 0].set_ylabel('FWHM / median − 1')
ax[1, 0].set_title('FWHM stability across the 93 exposures per filter'); ax[1, 0].legend(ncol=4, fontsize=8)
ax[1, 1].set_xlabel('contour FWHM [px]'); ax[1, 1].set_ylabel('ellipticity'); ax[1, 1].set_title('Ellipticity vs FWHM')
fig.suptitle('Program 1006, WFI02 CrowdPhot ePSFs (744, cp59 dumo): FWHM and ellipticity', fontsize=14)
fig.savefig(f'{FIG}/wfi02_fwhm_ellip_1006.png', dpi=130)
json.dump(res, open(f'{FIG}/wfi02_fwhm_ellip_1006.json', 'w'), indent=1)
for f in F: print(f, {k: (np.round(v, 4).tolist() if not isinstance(v, int) else v) for k, v in res[f].items()})
