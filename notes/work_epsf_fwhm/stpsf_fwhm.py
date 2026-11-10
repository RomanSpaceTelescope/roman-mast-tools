"""STPSF FWHM per SCA x filter, same metric as roman_epsf.epsf_metrics (half-max area, native px),
on the oversampled PSF convolved with the 1-native-pixel box (the data ePSF includes pixel response)."""
import sys, numpy as np, pandas as pd, stpsf
from scipy.ndimage import uniform_filter
sys.path.insert(0, '.'); import roman_epsf
OS = 4
rows = []
for f in ['F087', 'F106', 'F129', 'F158', 'F184']:
    for sca in range(1, 19):
        w = stpsf.WFI(); w.filter = f; w.detector = f'SCA{sca:02d}'
        h = w.calc_psf(oversample=OS, fov_pixels=33)
        a = h['OVERSAMP'].data
        m = roman_epsf.epsf_metrics(uniform_filter(a, OS, mode='constant'), OS)
        rows.append(dict(filter=f, sca=sca, fwhm_pix=m['fwhm_pix'])); print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(sys.argv[1], index=False)
