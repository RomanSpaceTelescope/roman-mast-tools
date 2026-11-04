"""Detector position of the dark line in SCA18 B1/B2 per exposure (min of the side profile 3..30 px)."""
import json, numpy as np
from scipy.ndimage import uniform_filter1d
import roman_grating_spec as gs, roman_psf_grating as g
RUN = 's3-nexus/01028/analysis/grating175_l2/f087_ring_scaang'; SPEC = RUN + '/spec'
read = gs._Reader(None, '/home/mrizzo/grating175/cache_l2')
rows, files, cfg, k = gs.load_run(RUN, 'F087')
sca = 18
fit = json.load(open(f'{SPEC}/grating_spec_F087_sca{sca:02d}_fit.json'))
d = np.arange(0, 35, 0.5)
for s in gs.pick_stars(rows, files, sca)[1:]:
    data, dq = read(gs.sca_filename(s['label'], sca))
    good = (np.isfinite(data) & ((dq & cfg.get('bad_bits', g._bad_bits())) == 0)).astype(np.float32)
    img = np.where(good > 0, data, 0.0).astype(np.float32)
    out = []
    for arm, rr in (('B1', (600, 720)), ('B2', (600, 720))):
        a = fit['arms'][arm]; c = [a['trace_slope'], a['trace_offset_px']]
        for r0 in range(rr[0], rr[1], 40):
            r = np.arange(r0, r0 + 40, 1.0)
            v = np.nanmedian(gs.sample_trace(img, good, s['y'], s['x'], a['angle'], r, d, c), axis=0)
            v = v - uniform_filter1d(v, 31, mode='nearest')
            dm = d[np.nanargmin(v[6:]) + 6]
            ph = np.radians(a['angle']); rm = r0 + 20; dd = dm + np.polyval(c, rm)
            out.append(f"{arm} r{rm}: d={dm:5.1f} det=({s['x'] + rm*np.cos(ph) - dd*np.sin(ph):7.1f},{s['y'] + rm*np.sin(ph) + dd*np.cos(ph):7.1f})")
    print(s['label'], f"star ({s['x']:.1f},{s['y']:.1f})"); print('   ' + '\n   '.join(out))
