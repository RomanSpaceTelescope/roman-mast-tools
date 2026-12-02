"""Model-free check: median count-rate per consecutive difference in 256x256 superpixels of PID 1027 SCA 1 flats.

usage: python scripts/lolo34/flat_superpix.py OUT.png DIFFS.asdf [...]
Per ramp, per superpixel (16 = 4x4 boxes of 256 px; 4 px edge cut), per difference i: median rate over pixels with no
SATURATED/DO_NOT_USE flag in any diff. Normalised by the superpixel's mean over diffs 3..end (first two have first-read effects).
Q_i = median accumulated charge at the middle of diff i (rate x time, summed). No fit, no eps model.
"""
import sys, os, json
import numpy as np, asdf
sys.path.insert(0, os.path.dirname(__file__))
from diffs_pixels import accumulated
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
out = sys.argv[1]; files = sys.argv[2:]
NORM = int(os.environ.get('NORM', '2'))   # normalise by mean of diffs NORM..end (1051: NORM=1, only 4 diffs)
fig, axs = plt.subplots(1, 2, figsize=(15, 5.5)); res = []
for j, f in enumerate(files):
    with asdf.open(f, lazy_load=False, memmap=False) as af:
        d = np.asarray(af['diff'], np.float32); q = np.asarray(af['dq']); tm = np.asarray(af['t_mid'], float)
    bad = ((q & 3) != 0).any(0) | ~np.isfinite(d).all(0)
    lab = os.path.basename(f).split('_wfi')[0][-13:]
    curves = []
    N = 256
    for y0 in range(4, 4096 - 4 - N + 1, N):
        for x0 in range(4, 4096 - 4 - N + 1, N):
            m = ~bad[y0:y0 + N, x0:x0 + N]
            r = np.array([np.median(d[i, y0:y0 + N, x0:x0 + N][m]) for i in range(d.shape[0])])
            Q = accumulated(r, tm)
            curves.append((Q, r / r[NORM:].mean() - 1))
    Qs = np.array([c[0] for c in curves]); E = np.array([c[1] for c in curves])
    Qm, Em = np.median(Qs, 0), np.median(E, 0); spread = 1.4826 * np.median(np.abs(E - Em), 0)
    res.append({'ramp': lab, 'n_superpix': len(curves), 'Q': Qm.round(0).tolist(), 'eps_pct': (100 * Em).round(3).tolist(),
                'spread_pct': (100 * spread).round(3).tolist(), 'rate': float(np.median(d))})
    print(lab, f'{np.median(d):.1f} DN/s', len(curves), 'superpix')
    print('  Q  ', ' '.join(f'{v:6.0f}' for v in Qm)); print('  eps', ' '.join(f'{100*v:+6.2f}' for v in Em))
    print('  sig', ' '.join(f'{100*v:6.2f}' for v in spread), flush=True)
    a = axs[0]
    for k in range(len(curves)):
        a.plot(Qs[k], 100 * E[k], '-', color=f'C{j}', lw=.4, alpha=.25)
    a.plot(Qm, 100 * Em, 'o-', color=f'C{j}', ms=3, lw=1.8, label=f'{lab} ({np.median(d):.0f} DN/s)')
    axs[1].plot(0.5 * (tm[1:] + tm[:-1]), 100 * Em, 'o-', color=f'C{j}', ms=3, label=lab)
axs[0].set_xlabel('accumulated charge Q (DN, superpixel median)'); axs[1].set_xlabel('time of difference (s)')
axs[0].set_title('Median rate per difference in 256x256 superpixels (thin = each superpixel, thick = median)')
axs[1].set_title('Same curves vs time')
for a in axs:
    a.set_ylabel('rate / mean(diffs 3..end) - 1 (%)'); a.grid(alpha=.3); a.axhline(0, color='k', lw=.5); a.legend(fontsize=7)
    a.set_ylim(*[float(v) for v in os.environ.get('YLIM', '-4,4').split(',')])
fig.suptitle('PID 1027 pass 18, SCA 1 RCS flats, linearity-corrected consecutive differences, no model'); fig.tight_layout()
fig.savefig(out, dpi=110); json.dump(res, open(out.replace('.png', '.json'), 'w'), indent=1)
