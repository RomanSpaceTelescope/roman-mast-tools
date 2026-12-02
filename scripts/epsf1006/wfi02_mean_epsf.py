"""Average the good CrowdPhot WFI02 ePSFs of program 1006 per filter; 8-panel figure."""
import glob, os, json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from astropy.io import fits
import roman_epsf
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif'})
ROOT = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/experiments/lflat_1006_cp59/dumo/01006/exposures'
OUT = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/experiments/epsf1006_wfi02'
os.makedirs(OUT, exist_ok=True)
FILTERS = ['F062', 'F087', 'F106', 'F129', 'F158', 'F146', 'F184', 'F213']
FILTERS = sorted(FILTERS, key=lambda f: int(f[1:]))
rows = []
for p in sorted(glob.glob(f'{ROOT}/*/*_sca02_epsf.fits')):
    with fits.open(p) as h:
        d = h[0].data.astype(float); H = h[0].header
    rows.append(dict(path=p, filt=H['FILTER'].strip(), src=H.get('EPSFSRC', ''), n=H.get('NSTARS', 0),
                     fwhm=roman_epsf.fwhm_contour(d, H['OVERSAMP']), fwhm_hdr=H['FWHM'], ee50=H['EE50'], ell=H['ELLIP'], os=H['OVERSAMP'], data=d))
summary, means, good_by = {}, {}, {}
def mad_ok(v):
    v = np.asarray(v); m = np.nanmedian(v); s = 1.4826 * np.nanmedian(np.abs(v - m))
    return np.abs(v - m) <= 3 * max(s, 0.02 * abs(m), 0.005), m
for f in FILTERS:
    R = [r for r in rows if r['filt'] == f]
    base = [r for r in R if r['src'] == 'crowdphot' and r['n'] >= 500 and np.all(np.isfinite(r['data']))
            and abs(r['data'].sum() / r['os']**2 - 1) < 0.05]
    ok = np.ones(len(base), bool)
    for k in ('ee50', 'ell'):
        g, _ = mad_ok([r[k] for r in base]); ok &= g
    good = [r for r, g in zip(base, ok) if g]
    good_by[f] = good
    stack = np.array([r['data'] / r['data'].sum() for r in good])
    mean = stack.mean(0) * good[0]['os']**2
    means[f] = (mean, good[0]['os'])
    fits.writeto(f'{OUT}/wfi02_{f}_mean_epsf.fits', mean.astype(np.float32), fits.Header(
        {'FILTER': f, 'DETECTOR': 'WFI02', 'OVERSAMP': good[0]['os'], 'NEPSF': len(good), 'PROGRAM': 1006,
         'EPSFSRC': 'crowdphot mean'}), overwrite=True)
    summary[f] = dict(n_total=len(R), n_base=len(base), n_good=len(good),
                      fwhm_med=float(np.median([r['fwhm'] for r in good])),
                      fwhm_hdr_med=float(np.median([r['fwhm_hdr'] for r in good])),
                      fwhm_mean_epsf=roman_epsf.fwhm_contour(mean, good[0]['os']),
                      ee50_med=float(np.median([r['ee50'] for r in good])),
                      ee80_med=None, ell_med=float(np.median([r['ell'] for r in good])),
                      fwhm_std=float(np.std([r['fwhm'] for r in good])))
    print(f, summary[f])
json.dump(summary, open(f'{OUT}/summary.json', 'w'), indent=1)
# money plot: 2x4 log stretch, common scale, central 8 native pixels
fig, ax = plt.subplots(2, 4, figsize=(13, 6.8), constrained_layout=True)
for a, f in zip(ax.flat, FILTERS):
    m, os_ = means[f]; c = m.shape[0] // 2; hw = 8 * os_
    cut = m[c-hw:c+hw+1, c-hw:c+hw+1] / m.max()
    ext = [-hw/os_, hw/os_, -hw/os_, hw/os_]
    im = a.imshow(np.clip(cut, 1e-4, None), origin='lower', norm=LogNorm(1e-4, 1), cmap='magma', extent=ext)
    s = summary[f]
    a.set_title(f'{f}  (N = {s["n_good"]}/{s["n_total"]})', fontsize=12)
    a.text(0.03, 0.04, f'FWHM {s["fwhm_med"]:.3f} px\nEE50 {s["ee50_med"]:.3f} px\nellip {s["ell_med"]:.3f}', color='w',
           transform=a.transAxes, fontsize=9.5, va='bottom')
    a.set_xlabel('Δx [native px]'); a.set_ylabel('Δy [native px]')
fig.colorbar(im, ax=ax, shrink=0.8, label='ePSF / peak')
fig.suptitle('Program 1006, WFI02: mean of good CrowdPhot ePSFs per filter', fontsize=14)
fig.savefig(f'{OUT}/wfi02_mean_epsf_panel.png', dpi=160)
# diagnostic: FWHM per exposure, header (pixel count) vs contour; kept vs rejected
fig, a = plt.subplots(figsize=(10, 4.5), constrained_layout=True)
rng = np.random.default_rng(1)
for i, f in enumerate(FILTERS):
    R = [r for r in rows if r['filt'] == f]; j = rng.uniform(-.12, .12, len(R))
    a.scatter(i - .22 + j, [r['fwhm_hdr'] for r in R], s=8, c='C0', alpha=.5)
    a.scatter(i + .22 + j, [r['fwhm'] for r in R], s=8, c='C1', alpha=.5)
    a.errorbar(i + .22, summary[f]['fwhm_med'], summary[f]['fwhm_std'], fmt='o', c='k', capsize=4, zorder=5)
for i, f in enumerate(FILTERS):
    sp = f'{OUT}/stpsf_{f}_det_epix.npy'
    if os.path.exists(sp):
        a.plot(i + .22, roman_epsf.fwhm_contour(np.load(sp), 4), 's', mfc='none', mec='C2', ms=12, mew=2, zorder=6)
a.plot([], [], 's', mfc='none', mec='C2', mew=2, label='STPSF WFI02 centre (+pixel, detector), contour')
a.scatter([], [], c='C0', label='header FWHM (pixel count, stepped)')
a.scatter([], [], c='C1', label='contour FWHM (fwhm_contour_pix)')
a.errorbar([], [], [], fmt='o', c='k', label='kept-sample median ± σ (contour)')
a.set_xticks(range(8), FILTERS); a.set_ylabel('FWHM [native px]'); a.legend(fontsize=9)
a.set_title('WFI02 per-exposure ePSF FWHM, program 1006 CrowdPhot')
fig.savefig(f'{OUT}/wfi02_epsf_fwhm_scatter.png', dpi=140)

# ellipticity per exposure (moment 1 - b/a, same epsf_metrics as the ePSF headers) + STPSF
STP = {}
for f in FILTERS:
    p = f'{OUT}/stpsf_{f}_det_epix.npy'
    if os.path.exists(p):
        STP[f] = roman_epsf.epsf_metrics(np.load(p), 4)['ellipticity']
fig, a = plt.subplots(figsize=(10, 4.5), constrained_layout=True)
rng = np.random.default_rng(2)
for i, f in enumerate(FILTERS):
    R = [r for r in rows if r['filt'] == f]; kept = {id(r) for r in good_by[f]}
    j = rng.uniform(-.18, .18, len(R))
    a.scatter(i + j, [r['ell'] for r in R], s=10, alpha=.6,
              c=['C1' if id(r) in kept else '0.6' for r in R])
    a.errorbar(i, summary[f]['ell_med'], np.std([r['ell'] for r in good_by[f]]), fmt='o', c='k', capsize=4, zorder=5)
    a.plot(i, roman_epsf.epsf_metrics(means[f][0], means[f][1])['ellipticity'], 'D', c='C3', ms=8, zorder=6)
    if f in STP: a.plot(i, STP[f], 's', mfc='none', mec='C2', ms=11, mew=2, zorder=6)
a.scatter([], [], c='C1', label='kept ePSF'); a.scatter([], [], c='0.6', label='rejected ePSF')
a.errorbar([], [], [], fmt='o', c='k', label='kept median ± σ')
a.plot([], [], 'D', c='C3', label='mean ePSF'); a.plot([], [], 's', mfc='none', mec='C2', mew=2, label='STPSF WFI02 centre (+pixel, detector)')
a.set_xticks(range(8), FILTERS); a.set_ylabel('ellipticity  1 − b/a'); a.set_ylim(0, None); a.legend(fontsize=9, ncol=2)
a.set_title('WFI02 per-exposure ePSF ellipticity, program 1006 CrowdPhot')
fig.savefig(f'{OUT}/wfi02_epsf_ellip_scatter.png', dpi=140)
for f in FILTERS:
    print('ELLIP', f, round(summary[f]['ell_med'], 4), round(float(np.std([r['ell'] for r in good_by[f]])), 4),
          round(roman_epsf.epsf_metrics(means[f][0], means[f][1])['ellipticity'], 4), round(STP.get(f, np.nan), 4))
