"""calc_psf at the CRDS grid positions: which stpsf 2.3.1 output extension matches the CRDS psf / psf_noipc stamps?"""
import sys, time, numpy as np, asdf, stpsf
det, filt, crds_file = sys.argv[1], sys.argv[2], sys.argv[3]
with asdf.open(crds_file) as a:
    r = a.tree['roman']; ref = np.array(r['psf'][0, 1]); refn = np.array(r['psf_noipc'][0, 1])
    px, py = [float(v) for v in r['meta']['pixel_x']], [float(v) for v in r['meta']['pixel_y']]
src = stpsf.specFromSpectralType('G2V', catalog='phoenix')
cm = lambda s: np.round([float((s * q).sum() / s.sum()) for q in np.indices(s.shape)], 2)
def cmp(n, r_):
    if n.shape == r_.shape: crops = {'full': r_}
    else:
        m = n.shape[0]
        crops = {'ref[:m,:m]': r_[:m, :m], 'ref[1:,1:]': r_[1:, 1:], 'ref[:m,1:]': r_[:m, 1:], 'ref[1:,:m]': r_[1:, :m]}
    out = []
    for k, c in crops.items():
        out.append(f'{k}: rms/peak {np.sqrt(np.mean((n-c)**2))/c.max():.4f} sum {n.sum():.4f}/{c.sum():.4f} peak {n.max():.5f}/{c.max():.5f}')
    return ' | '.join(out)
for ipc in (True, False):
  for parity in ('default',):
    w = stpsf.roman.WFI(); w.filter = filt; w.detector = det; w.options['add_ipc'] = ipc; w.options['output_mode'] = 'both'
    for i in (0, 4):
        w.detector_position = (int(round(px[i])), int(round(py[i])))
        t = time.time(); h = w.calc_psf(source=src, oversample=4, fov_pixels=90.25)
        print(f'--- add_ipc={ipc} parity={parity} pos {i} {(px[i],py[i])}: {[ (e.name, e.data.shape) for e in h]} {time.time()-t:.0f}s', flush=True)
        for e in h:
            if e.data is not None and e.data.ndim == 2 and e.data.shape[0] >= 300:
                print(f'   {e.name:9s} vs CRDS psf: {cmp(e.data, ref[i])}\n   {"":9s} vs CRDS psf_noipc: {cmp(e.data, refn[i])}', flush=True)
