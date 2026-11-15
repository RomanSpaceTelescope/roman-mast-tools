"""Straightened 2-D strips (r × d) along both B arms, each exposure, raw / halo minus a per-r median."""
import sys, json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import roman_grating_spec as gs, roman_psf_grating as g
RUN = 's3-nexus/01028/analysis/grating175_l2/f087_ring_scaang'; SPEC = RUN + '/spec'
read = gs._Reader(None, '/home/mrizzo/grating175/cache_l2')
rows, files, cfg, k = gs.load_run(RUN, 'F087')
sca = int(sys.argv[1]); arms = sys.argv[2].split(',') if len(sys.argv) > 2 else ['B1', 'B2']
fit = json.load(open(f'{SPEC}/grating_spec_F087_sca{sca:02d}_fit.json'))
stars = gs.pick_stars(rows, files, sca)
r = np.arange(150, 760, 1.0); d = np.arange(-60, 61, 1.0)
fig, axs = plt.subplots(len(stars), len(arms), figsize=(9 * len(arms), 2.0 * len(stars)), squeeze=False)
for i, s in enumerate(stars):
    data, dq = read(gs.sca_filename(s['label'], sca))
    good = (np.isfinite(data) & ((dq & cfg.get('bad_bits', g._bad_bits())) == 0)).astype(np.float32)
    img = np.where(good > 0, data, 0.0).astype(np.float32)
    for j, arm in enumerate(arms):
        a = fit['arms'][arm]
        v = gs.sample_trace(img, good, s['y'], s['x'], a['angle'], r, d, [a['trace_slope'], a['trace_offset_px']]) / s['halo']
        v = v - np.nanmedian(v, axis=1, keepdims=True)
        axs[i, j].imshow(v.T, origin='lower', aspect='auto', extent=(r[0], r[-1], d[0], d[-1]),
                         vmin=-0.004, vmax=0.008, cmap='gray', interpolation='nearest')
        for y in (-12, -8, 8, 12): axs[i, j].axhline(y, color='c', lw=0.4)
        axs[i, j].set_title(f"SCA{sca} {arm} {s['label']} star ({s['x']:.0f},{s['y']:.0f}) n_sat {s['n_sat']}", fontsize=8)
fig.tight_layout(); fig.savefig(f'/tmp/g175/strip2d_{sca}_{"_".join(arms)}.png', dpi=70)
