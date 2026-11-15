"""Does stpsf 2.3.1 psf_grid reproduce the CRDS ePSF (made with stpsf 2.0.0)? One SCA x filter, G2V, in focus."""
import sys, os, time, numpy as np, asdf, stpsf
det, filt, crds_file = sys.argv[1], sys.argv[2], sys.argv[3]
with asdf.open(crds_file) as a: ref = np.array(a.tree['roman']['psf'][0, 1])      # (9, 361, 361) G2V in focus
print('stpsf', stpsf.__version__, '| CRDS stamp sum', ref.sum(axis=(1, 2)).round(4), 'peak', ref.max(axis=(1, 2)).round(5), flush=True)
src = stpsf.specFromSpectralType('G2V', catalog='phoenix')
for label, opts in [('parity odd', {'parity': 'odd'}), ('default parity', {})]:
    w = stpsf.roman.WFI(); w.filter = filt; w.detector = det
    for k, v in opts.items(): w.options[k] = v
    t = time.time()
    g = w.psf_grid(num_psfs=9, all_detectors=False, oversample=4, fov_pixels=90, source=src, verbose=False)
    arr = np.array(g.data); print(f'--- {label}: shape {arr.shape} in {time.time()-t:.0f} s', flush=True)
    print(' grid_xypos', [tuple(map(float, p)) for p in g.grid_xypos][:3], '...')
    if arr.shape[1:] != ref.shape[1:]: print(' shape differs from CRDS', ref.shape); continue
    for i in (0, 4, 8):
        n, r = arr[i], ref[i]
        cm = lambda s: [float((s * q).sum() / s.sum()) for q in np.indices(s.shape)]
        print(f' pos {i}: sum new/ref {n.sum():.4f}/{r.sum():.4f} peak {n.max():.5f}/{r.max():.5f} centroid(y,x) new {np.round(cm(n),2)} ref {np.round(cm(r),2)} '
              f'rms(new-ref)/peak {np.sqrt(np.mean((n-r)**2))/r.max():.4f}')
