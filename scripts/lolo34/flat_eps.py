"""eps(Q) from RCS flats (PID 1027), same formalism as diffs_pixels.py, compared with the pass 27 LOLO curves.

usage: python scripts/lolo34/flat_eps.py OUT.png P27_EPS_SUMMARY.json DIFFS.asdf [DIFFS.asdf ...]

Per ramp: 300 000 random pixels with a rate within 20 % of the median (>= 5000 points per Q bin), 8 px from the edge, no SATURATED / DO_NOT_USE in any difference;
total rate per difference (flat light + dark; dark is negligible), Q at the middle of each difference
(diffs_pixels.accumulated), rate_i = r_p (1 + eps(Q_i)) fitted with diffs_pixels.fit_eps.
Flats are uniform: no stars, no brighter-fatter at the scale of a PSF, one rate per LED level.
"""
import sys, os, json
import numpy as np, asdf
sys.path.insert(0, os.path.dirname(__file__))
from diffs_pixels import accumulated, fit_eps, align, QB
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

out, p27 = sys.argv[1:3]
files = sys.argv[3:]
S = json.load(open(p27))
qc = np.sqrt(QB[1:] * QB[:-1])
rng = np.random.default_rng(0)
MIN_N = 5000
R, Qs, info = [], [], []
for f in files:
    with asdf.open(f, lazy_load=False, memmap=False) as af:
        d = af['diff']; q = af['dq']; tm = np.asarray(af['t_mid']); meta = dict(af['meta'])
        ny = d.shape[1]
        y = rng.integers(8, ny - 8, 600000); x = rng.integers(8, ny - 8, 600000)
        dd = np.asarray(d[:, y, x], float).T; qq = np.asarray(q[:, y, x]).T
    ok = ((qq & 3) == 0).all(1) & np.isfinite(dd).all(1)
    dd = dd[ok]
    pr = np.median(dd, 1)                     # normal pixels only: dead / low-QE / hot pixels are the only ones
    dd = dd[np.abs(pr / np.median(pr) - 1) < 0.2][:300000]   # reaching very low or high Q in a uniform flat
    # cosmic rays: as in the star extraction
    med = np.median(dd, 1, keepdims=True); sig = 1.4826 * np.median(np.abs(dd - med), 1, keepdims=True)
    dd = np.where(dd > med + 5 * np.maximum(sig, 1e-3), np.broadcast_to(med, dd.shape), dd)
    Q = accumulated(dd, tm)
    e, n = fit_eps(dd, Q, min_n=MIN_N)
    lab = os.path.basename(f).split('_wfi')[0][-13:]
    info.append({'file': os.path.basename(f), 'label': lab, 'exp_type': meta.get('exposure_type'),
                 'n_diff': int(dd.shape[1]), 'median_rate_DN_s': float(np.median(dd)),
                 'median_Q_end_DN': float(np.median(Q[:, -1])), 'eps': e})
    R.append(dd); Qs.append(Q)
    print(f"{lab}: {meta.get('exposure_type')}, {dd.shape[1]} diffs, median rate {np.median(dd):.1f} DN/s, "
          f"median Q at end {np.median(Q[:, -1]):.0f} DN, {dd.shape[0]} px", flush=True)
eall, nall = fit_eps(np.concatenate(R), np.concatenate(Qs), min_n=MIN_N)
sky = np.array(S['sky_all'], float); peak = np.array(S['peak_all'], float)
eall_s = align(100 * eall, sky) / 100           # sky is in %, eall a fraction

fig, axs = plt.subplots(1, 2, figsize=(16, 5.5))
ax = axs[0]
m = qc >= 100
ax.plot(qc[m], sky[m], '-', color='k', lw=4, alpha=.35, label='pass 27 LOLO: lamp-only pixels')
ax.plot(qc[m], peak[m], '-', color='C3', lw=2, alpha=.6, label='pass 27 LOLO: star peak pixels')
ax.plot(qc[m], 100 * eall_s[m], 'o-', ms=4, color='C0', lw=2, label='PID 1027 flats, all ramps together')
ax.set_title('Does the same eps(Q) show up in uniform RCS flats?\n(each curve shifted to the lamp-only one where they overlap)')
ax = axs[1]
for j, I in enumerate(info):
    e = align(I['eps'], eall)
    ax.plot(qc, 100 * e, 'o-', ms=3, color=f'C{j}', label=f"{I['label']}: {I['median_rate_DN_s']:.0f} DN/s, "
                                                       f"Q_end {I['median_Q_end_DN']:.0f}")
ax.set_title('PID 1027 flats, one curve per ramp\n(same eps(Q) at every rate = classical non-linearity)')
for a in axs:
    a.set_xscale('log'); a.grid(alpha=.3, which='both', lw=.4); a.axhline(0, color='k', lw=.5)
    a.set_xlabel('charge already in the pixel Q (DN)'); a.set_ylabel('rate error eps(Q) (%)'); a.legend(fontsize=7.5)
fig.suptitle('PID 1027 pass 18, SCA 1, RCS flats (19 single-frame reads, 3.16 s apart, linearity-corrected, romancal 1.2.0) vs pass 27 LOLO')
fig.tight_layout(); fig.savefig(out, dpi=110)
for I in info:
    I['eps'] = np.round(100 * I['eps'], 3).tolist()
json.dump({'Q_centres': qc.round(1).tolist(), 'flats_all': np.round(100 * eall_s, 3).tolist(), 'ramps': info},
          open(out.replace('.png', '.json'), 'w'), indent=1)
print('Q   ', ' '.join(f'{v:7.0f}' for v in qc))
print('flat', ' '.join('     . ' if not np.isfinite(v) else f'{100 * v:+7.2f}' for v in eall_s))
print('sky ', ' '.join('     . ' if not np.isfinite(v) else f'{v:+7.2f}' for v in sky))
print('peak', ' '.join('     . ' if not np.isfinite(v) else f'{v:+7.2f}' for v in peak))
