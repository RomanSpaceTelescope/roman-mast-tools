"""Median (over exposures) cross-strip profile, raw/halo, several r bins, B1 and B2; SCAs on one figure."""
import sys, json, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import roman_grating_spec as gs, roman_psf_grating as g
RUN = 's3-nexus/01028/analysis/grating175_l2/f087_ring_scaang'; SPEC = RUN + '/spec'
read = gs._Reader(None, '/home/mrizzo/grating175/cache_l2')
rows, files, cfg, k = gs.load_run(RUN, 'F087')
bins = [(330, 380), (380, 420), (420, 448), (470, 520), (600, 640), (640, 720)]
d = np.arange(-30, 31, 0.5)
scas = [int(s) for s in sys.argv[1].split(',')]
fig, axs = plt.subplots(len(scas) * 2, len(bins), figsize=(3.2 * len(bins), 2.6 * 2 * len(scas)), sharex=True)
for si, sca in enumerate(scas):
    fit = json.load(open(f'{SPEC}/grating_spec_F087_sca{sca:02d}_fit.json'))
    at = tuple(np.mean(np.array(fit['star_xy'], float), axis=0))
    stars = [s for s in gs.pick_stars(rows, files, sca, at, 8.0) if s['label'] in fit['labels'] and '005001' not in s['label']]
    prof = {}
    for s in stars:
        data, dq = read(gs.sca_filename(s['label'], sca))
        good = (np.isfinite(data) & ((dq & cfg.get('bad_bits', g._bad_bits())) == 0)).astype(np.float32)
        img = np.where(good > 0, data, 0.0).astype(np.float32)
        for arm in ('B1', 'B2'):
            a = fit['arms'][arm]
            for b in bins:
                r = np.arange(*b, 1.0)
                v = gs.sample_trace(img, good, s['y'], s['x'], a['angle'], r, d, [a['trace_slope'], a['trace_offset_px']]) / s['halo']
                prof.setdefault((arm, b), []).append(np.nanmedian(v, axis=0))
    for ai, arm in enumerate(('B1', 'B2')):
        for bi, b in enumerate(bins):
            ax = axs[2 * si + ai, bi]
            for p in prof[(arm, b)]:
                ax.plot(d, p - np.nanmedian(p), lw=0.6, color='0.6')
            m = np.nanmedian(prof[(arm, b)], axis=0)
            ax.plot(d, m - np.nanmedian(m), color='C3', lw=1.2)
            ax.axhline(0, color='k', lw=0.4); ax.set_ylim(-0.004, 0.006)
            ax.set_title(f'SCA{sca} {arm} r {b[0]}-{b[1]} (λ_B {b[0]/k["B"]:.2f}-{b[1]/k["B"]:.2f})', fontsize=8)
fig.tight_layout(); fig.savefig('/tmp/g175/xprof2_%s.png' % sys.argv[1].replace(',', '_'), dpi=70)
