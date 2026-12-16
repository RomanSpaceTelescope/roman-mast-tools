"""STPSF cross-dispersion profiles of the grating streaks (PID 1085).

The streak at λ is the monochromatic PSF at λ, smeared along the arm, so its
profile across the arm is the PSF projected onto the across-arm axis d
(line spread function at angle φ). Per filter, SCA and λ:
  monochromatic PSF (stpsf WFI, oversample 4, 64 px field, OVERDIST if present:
  distortion + detector charge diffusion), projected exactly onto
  d = −x sinφ + y cosφ in 0.25 px bins, convolved with the 1-px pixel box
  (the oversampled PSF is the sub-pixel intensity) and with the 1-px triangle of
  the bilinear strip sampling (extract.polar).
Also stores the fraction of the light within |d| <= 12 px (aperture correction).
Writes OUT/stpsf_lsf_<F>_wfiNN.npz: lam, d (0.25 px), lsf_A, lsf_B (n_lam × n_d,
each normalised to sum 1 over |d| <= 12), frac12_A, frac12_B.
Usage: python stpsf_lsf.py OUT FILTER SCA [nlam]"""
import os, sys, numpy as np
import stpsf
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import roman_psf_grating as g
out, filt, sca = sys.argv[1], sys.argv[2].upper(), int(sys.argv[3])
lo, hi, _ = g.band(filt)
nl = int(sys.argv[4]) if len(sys.argv) > 4 else (int(np.ceil((hi - lo + 0.1) / 0.02)) + 1 if filt != 'F146' else 31)
lams = np.linspace(lo - 0.05, hi + 0.05, nl)
w = stpsf.roman.WFI()
w.filter = filt
w.detector = f'WFI{sca:02d}'
w.detector_position = (2044, 2044)          # Vega sits at the SCA centre
OS = 4
db = np.arange(-30, 30.0001, 1.0 / OS)
box = np.ones(OS) / OS
tri = np.convolve(box, box)                 # 1-px box twice ≈ pixel + bilinear (triangle) sampling
res = {'lam': lams, 'd': db}
for feat, phi in (('A', 60.0), ('B', 0.0)):
    res[f'lsf_{feat}'] = []; res[f'frac12_{feat}'] = []
for lam in lams:
    hdul = w.calc_psf(monochromatic=lam * 1e-6, fov_pixels=64, oversample=OS)
    names = [h.name for h in hdul]
    im = hdul['OVERDIST'].data if 'OVERDIST' in names else hdul['OVERSAMP'].data
    n = im.shape[0]
    c = (n - 1) / 2.0
    yy, xx = (np.mgrid[0:n, 0:n] - c) / OS          # detector px, origin at the PSF centre
    for feat, phi in (('A', 60.0), ('B', 0.0)):
        ph = np.radians(phi)
        dd = -xx * np.sin(ph) + yy * np.cos(ph)
        prof, _ = np.histogram(dd.ravel(), bins=np.r_[db - 0.5 / OS, db[-1] + 0.5 / OS], weights=im.ravel())
        prof = np.convolve(np.convolve(prof, box, mode='same'), tri, mode='same')
        in12 = np.abs(db) <= 12
        res[f'frac12_{feat}'].append(prof[in12].sum() / prof.sum())
        res[f'lsf_{feat}'].append(prof / prof[in12].sum())
    print(f'{filt} WFI{sca:02d} {lam:.3f} µm done', flush=True)
for k in list(res):
    res[k] = np.array(res[k])
np.savez(os.path.join(out, f'stpsf_lsf_{filt}_wfi{sca:02d}.npz'), **res)
print('wrote', filt, sca)
