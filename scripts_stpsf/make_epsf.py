"""Regenerate one CRDS-style ePSF (roman_wfi_epsf_*.asdf) for one SCA x filter with the installed stpsf.

Recipe (validated against the CRDS file made with stpsf 2.0.0, notes/epsf_stpsf231_2026-11-12.md):
  calc_psf(G2V Phoenix, oversample 4, fov 90 px) at the CRDS grid positions -> OVERSAMP extension (no charge
  diffusion) -> IPC kernel on the oversampled grid (stpsf.detectors.apply_detector_ipc) -> 360x360 padded to 361x361
  with the extra row/column first (aligns with the CRDS stamp).
Only what CrowdPhot reads is written: roman.psf and roman.psf_noipc for defocus 0 and G2V, plus the CRDS meta.
Usage: make_epsf.py WFInn FILTER BASE_CRDS_ASDF OUT_ASDF
"""
import sys, time, copy, numpy as np, asdf, stpsf
from stpsf import detectors
det, filt, base, out = sys.argv[1:5]
with asdf.open(base) as a:
    meta = copy.deepcopy(dict(a.tree['roman']['meta']))
px, py = [float(v) for v in meta['pixel_x']], [float(v) for v in meta['pixel_y']]
src = stpsf.specFromSpectralType('G2V', catalog='phoenix')
w = stpsf.roman.WFI(); w.filter = filt; w.detector = det; w.options['output_mode'] = 'both'
ipc_stamps, raw_stamps = [], []
for i, (x, y) in enumerate(zip(px, py)):
    w.detector_position = (int(round(x)), int(round(y)))
    t = time.time(); h = w.calc_psf(source=src, oversample=4, fov_pixels=90)
    raw = np.array(h['OVERSAMP'].data, dtype=np.float64)
    h2 = h; h2 = detectors.apply_detector_ipc(h, extname='OVERSAMP')
    ipc = np.array(h2['OVERSAMP'].data, dtype=np.float64)
    pad = lambda a: np.pad(a, ((1, 0), (1, 0)))
    raw_stamps.append(pad(raw)); ipc_stamps.append(pad(ipc))
    print(f'{det} {filt} pos {i} ({x},{y}) {time.time()-t:.0f}s peak {ipc.max():.5f} sum {ipc.sum():.4f}', flush=True)
meta['description'] = (f'ePSF regenerated with stpsf {stpsf.__version__} (CRDS file {base.split("/")[-1]} was made with stpsf 2.0.0): '
    'G2V (Phoenix, via poppy) only, in focus only, oversample 4, 360x360 OVERSAMP stamps padded to 361x361 (extra row/column first), '
    'IPC applied on the oversampled grid, no charge diffusion. Array layout (defocus, spectral type, grid position, y, x) as in CRDS; '
    'extended_psf not included. Made by roman-mast-tools scripts_stpsf/make_epsf.py.')
meta['spectral_type'] = ['G2V']; meta['defocus'] = [0]; meta['pedigree'] = 'SIMULATION'; meta['author'] = 'roman-mast-tools make_epsf.py'
tree = {'roman': {'meta': meta,
                  'psf': np.array(ipc_stamps, dtype=np.float32)[None, None],
                  'psf_noipc': np.array(raw_stamps, dtype=np.float32)[None, None]}}
asdf.AsdfFile(tree).write_to(out)
print('wrote', out, tree['roman']['psf'].shape)
