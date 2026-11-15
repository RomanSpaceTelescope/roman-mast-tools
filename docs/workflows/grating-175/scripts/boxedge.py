import json, numpy as np
import roman_grating_spec as gs, roman_psf_grating as g
RUN = 's3-nexus/01028/analysis/grating175_l2/f087_ring_scaang'; SPEC = RUN + '/spec'
read = gs._Reader(None, '/home/mrizzo/grating175/cache_l2')
rows, files, cfg, k = gs.load_run(RUN, 'F087')
sca = 18; fit = json.load(open(f'{SPEC}/grating_spec_F087_sca{sca:02d}_fit.json'))
d = np.arange(-30, 31, 0.5); r = np.arange(340, 445, 1.0)
for s in gs.pick_stars(rows, files, sca)[1:]:
    data, dq = read(gs.sca_filename(s['label'], sca))
    good = (np.isfinite(data) & ((dq & cfg.get('bad_bits', g._bad_bits())) == 0)).astype(np.float32)
    img = np.where(good > 0, data, 0.0).astype(np.float32)
    o = []
    for arm in ('B1', 'B2'):
        a = fit['arms'][arm]; c = [a['trace_slope'], a['trace_offset_px']]
        p = np.nanmedian(gs.sample_trace(img, good, s['y'], s['x'], a['angle'], r, d, c), axis=0)
        p = np.convolve(p, np.ones(5) / 5, 'same')
        top = np.nanmedian(p[(d > -12) & (d < -2)]); lo = np.nanmedian(p[(d > 12) & (d < 25)])
        half = (top + lo) / 2
        j = np.flatnonzero((d > 0) & (d < 15) & (p < half))[0]   # right edge
        de = d[j]; ph = np.radians(a['angle']); rm = r.mean(); dd = de + np.polyval(c, rm)
        o.append(f"{arm}: right edge d={de:+.1f} -> det y={s['y'] + rm*np.sin(ph) + dd*np.cos(ph):.1f}")
    print(s['label'], f"star y {s['y']:.1f}", ' | '.join(o))
