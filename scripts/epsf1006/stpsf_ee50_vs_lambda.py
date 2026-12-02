"""STPSF WFI02 PSFs vs the 1006 mean CrowdPhot ePSFs: EE50 vs wavelength, split into
diffraction / +pixel / +detector (charge diffusion, IPC) / +jitter / stamp truncation."""
import json, os, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from concurrent.futures import ProcessPoolExecutor
from astropy.io import fits
from scipy.ndimage import uniform_filter, gaussian_filter
import roman_epsf
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif'})
OUT = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/experiments/epsf1006_wfi02'
F = ['F062', 'F087', 'F106', 'F129', 'F146', 'F158', 'F184', 'F213']
OS, BIG = 4, 101          # oversampling; native FOV of the big STPSF calc
STAMP = 101 // OS // 2    # measured ePSF: 101 os px = 25.25 native, half 12

def ee50(a):
    return roman_epsf.epsf_metrics(a, OS)['ee50_pix']

def crop(a, half_native):
    c = a.shape[0] // 2; h = half_native * OS + OS // 2
    return a[c-h:c+h+1, c-h:c+h+1]

def one(f):
    import stpsf
    w = stpsf.WFI(); w.filter = f; w.detector = 'WFI02'; w.detector_position = (2044, 2044)
    hdul = w.calc_psf(oversample=OS, fov_pixels=BIG)
    opt = hdul['OVERSAMP'].data.astype(float); det = hdul['OVERDIST'].data.astype(float)
    epix = lambda a: uniform_filter(a, OS, mode='constant')   # integrate over one native pixel
    res = dict(
        diff_big=ee50(opt), pix_big=ee50(epix(opt)), det_big=ee50(epix(det)),
        diff_stamp=ee50(crop(opt, STAMP)), pix_stamp=ee50(crop(epix(opt), STAMP)),
        det_stamp=ee50(crop(epix(det), STAMP)))
    jit = {}
    for s in np.arange(0, 0.61, 0.05):   # Gaussian jitter sigma [native px]
        jit[round(float(s), 2)] = ee50(crop(gaussian_filter(epix(det), s * OS), STAMP))
    res['jitter'] = jit
    np.save(f'{OUT}/stpsf_{f}_det_epix.npy', crop(epix(det), STAMP))
    return f, res

if __name__ == '__main__':
    with ProcessPoolExecutor(8) as ex:
        R = dict(ex.map(one, F))
    meas = json.load(open(f'{OUT}/summary.json'))
    # pivot wavelengths [um], STPSF/Roman WFI nominal centres
    LAM = dict(F062=0.620, F087=0.869, F106=1.060, F129=1.293, F146=1.464, F158=1.577, F184=1.842, F213=2.125)
    # re-measure EE50 of the mean ePSF itself (same function, same stamp)
    for f in F:
        m = fits.getdata(f'{OUT}/wfi02_{f}_mean_epsf.fits').astype(float)
        R[f]['meas_mean'] = ee50(m); R[f]['meas_med_hdr'] = meas[f]['ee50_med']
    # best single jitter
    sig = sorted(R['F062']['jitter'])
    chi = [sum((R[f]['jitter'][s] - R[f]['meas_mean'])**2 for f in F) for s in sig]
    sbest = sig[int(np.argmin(chi))]
    for f in F: print(f, {k: (round(v, 3) if isinstance(v, float) else v[sbest]) for k, v in R[f].items()})
    print('best jitter sigma [native px]:', sbest, ' rms', np.sqrt(min(chi) / 8))
    json.dump(dict(R=R, best_sigma=sbest, lam=LAM), open(f'{OUT}/stpsf_ee50.json', 'w'), indent=1)
    l = np.array([LAM[f] for f in F]); g = lambda k: np.array([R[f][k] for f in F])
    fig, (a, b) = plt.subplots(1, 2, figsize=(13, 5), constrained_layout=True)
    a.plot(l, g('meas_mean'), 'ko-', ms=8, lw=2, label='1006 CrowdPhot mean ePSF (stamp)')
    a.plot(l, g('diff_big'), 's--', c='C0', label='STPSF optics only (diffraction)')
    a.plot(l, g('pix_big'), 's--', c='C1', label='+ pixel integration')
    a.plot(l, g('det_big'), 's--', c='C2', label='+ charge diffusion/IPC (OVERDIST)')
    a.plot(l, g('det_stamp'), 'd-', c='C2', label='same, cut to the 25-px stamp')
    a.plot(l, [R[f]['jitter'][sbest] for f in F], 'v-', c='C3', label=f'+ jitter σ={sbest} px, stamp')
    lin = 0.51 * l * 1e-6 / 2.36 * 206265 / 0.11
    a.plot(l, lin, ':', c='0.5', label='0.51 λ/D (clear Airy)')
    for f, x, y in zip(F, l, g('meas_mean')): a.annotate(f, (x, y), xytext=(4, 6), textcoords='offset points', fontsize=9)
    a.set_xlabel('wavelength [µm]'); a.set_ylabel('EE50 radius [native px]'); a.legend(fontsize=8.5)
    a.set_title('WFI02 EE50 vs wavelength')
    b.axhline(1, c='0.5', lw=1)
    b.plot(l, g('meas_mean') / np.array([R[f]['jitter'][sbest] for f in F]), 'ko-', label=f'measured / (STPSF + jitter {sbest}, stamp)')
    b.plot(l, g('meas_mean') / g('det_stamp'), 'o--', c='C2', label='measured / (STPSF det, stamp)')
    b.set_xlabel('wavelength [µm]'); b.set_ylabel('ratio'); b.legend(fontsize=9); b.set_title('measured / model')
    fig.savefig(f'{OUT}/ee50_vs_lambda_stpsf.png', dpi=150)
    # residual images: measured − STPSF(+jitter), per filter
    fig, ax = plt.subplots(2, 8, figsize=(20, 5.4), constrained_layout=True)
    for i, f in enumerate(F):
        m = fits.getdata(f'{OUT}/wfi02_{f}_mean_epsf.fits').astype(float)
        s = gaussian_filter(np.load(f'{OUT}/stpsf_{f}_det_epix.npy'), sbest * OS)
        n = min(m.shape[0], s.shape[0]); cm, cs = m.shape[0]//2, s.shape[0]//2; h = 8 * OS
        m = m[cm-h:cm+h+1, cm-h:cm+h+1]; s = s[cs-h:cs+h+1, cs-h:cs+h+1]
        m, s = m / m.sum(), s / s.sum()
        ax[0, i].imshow(np.log10(np.clip(s / s.max(), 1e-4, None)), origin='lower', cmap='magma', vmin=-4, vmax=0)
        ax[0, i].set_title(f'{f} STPSF+jit'); ax[0, i].axis('off')
        ax[1, i].imshow((m - s) / s.max(), origin='lower', cmap='RdBu_r', vmin=-0.1, vmax=0.1)
        ax[1, i].set_title('(meas − model)/peak'); ax[1, i].axis('off')
    fig.savefig(f'{OUT}/stpsf_vs_measured_residuals.png', dpi=120)
