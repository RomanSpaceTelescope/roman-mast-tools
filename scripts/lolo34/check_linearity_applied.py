"""Was the linearity correction really applied to the saved differences?

usage: python scripts/lolo34/check_linearity_applied.py UNCAL.asdf DIFFS.asdf CAL.asdf OUT.png

1. Raw differences (uncal data, no corrections) vs saved differences, for bright clean pixels:
   raw = classic non-linearity included (rate drops with charge), saved = corrected (flatter).
2. Linearity by hand: apply the CRDS linearity polynomial (coeffs from the reference named in the L2)
   to the raw ramp minus its first resultant offset as romancal does, then compare the differences
   with the saved ones. Refpix and dark_decay were also applied to the saved ones, so agreement is
   expected up to a small additive offset per read, not a scale.
"""
import sys, json
import numpy as np, asdf, crds
import roman_datamodels as rdm
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

fu, fd, fc, out = sys.argv[1:5]
with rdm.open(fu) as u:
    raw = np.asarray(u.data, np.float64)            # (16, 4096, 4096) DN
with asdf.open(fd, lazy_load=False, memmap=False) as af:
    d = np.asarray(af['diff']); q = np.asarray(af['dq']); tm = np.asarray(af['t_mid'])
with rdm.open(fc) as m:
    lin_name = str(m.meta.ref_file.linearity).replace('crds://', '')
    l2 = np.asarray(m.data, float)
with rdm.open(crds.locate_file(lin_name, 'roman')) as L:
    coeffs = np.asarray(L.coeffs, np.float64)        # (ncoef, 4096, 4096)
    ldq = np.asarray(L.dq)
print('linearity reference:', lin_name, 'coeffs', coeffs.shape)

dt = np.diff(tm)[:, None]
# bright, clean pixels: high total signal by the end, never saturated, good linearity coefficients
tot = raw[-1] - raw[0]
clean = ((q & 3) == 0).all(0) & (ldq == 0) & np.isfinite(coeffs).all(0)
clean[:4] = clean[-4:] = False; clean[:, :4] = clean[:, -4:] = False
groups = {'2-5e3': (2e3, 5e3), '5e3-1.5e4': (5e3, 1.5e4), '1.5e4-3e4': (1.5e4, 3e4), '3e4-5e4': (3e4, 5e4)}
fig, axs = plt.subplots(1, 3, figsize=(18, 5))
res = {}
rng = np.random.default_rng(0)
for k, (name, (lo, hi)) in enumerate(groups.items()):
    yy, xx = np.nonzero(clean & (tot > lo) & (tot <= hi))
    if len(yy) < 20:
        continue
    if len(yy) > 20000:
        s = rng.choice(len(yy), 20000, replace=False); yy, xx = yy[s], xx[s]
    r = raw[:, yy, xx]                                   # (16, n)
    c = coeffs[:, yy, xx]                                # (ncoef, n)
    # romancal: corrected = sum_k c_k * raw^k  (applied to the refpix-corrected ramp)
    lin = sum(c[j] * r ** j for j in range(c.shape[0]))
    draw = np.diff(r, axis=0) / dt
    dlin = np.diff(lin, axis=0) / dt
    dsav = d[:, yy, xx].astype(float)
    nrm = lambda a: a / a.mean(0)
    pr, pl, ps = np.median(nrm(draw), 1), np.median(nrm(dlin), 1), np.median(nrm(dsav), 1)
    ratio = np.median(dsav / dlin, 1)
    res[name] = {'n': int(len(yy)), 'raw_first_over_last': float(pr[0] / pr[-1]),
                 'lin_by_hand_first_over_last': float(pl[0] / pl[-1]),
                 'saved_first_over_last': float(ps[0] / ps[-1]),
                 'saved_over_byhand_median': float(np.median(dsav / dlin)),
                 'saved_over_byhand_rms_over_diffs': float(np.std(ratio)),
                 'saved_over_raw_median': float(np.median(dsav / draw))}
    col = f'C{k}'
    axs[0].plot(tm[1:] - dt[:, 0] / 2, 100 * (pr - 1), '--', color=col, label=f'raw, {name} DN ({len(yy)})')
    axs[0].plot(tm[1:] - dt[:, 0] / 2, 100 * (ps - 1), 'o-', ms=3, color=col, label=f'saved, {name}')
    axs[1].plot(tm[1:] - dt[:, 0] / 2, 100 * (pl - 1), 'o-', ms=3, color=col, label=f'by hand, {name}')
    axs[1].plot(tm[1:] - dt[:, 0] / 2, 100 * (ps - 1), 'k:', lw=1)
    axs[2].plot(tm[1:] - dt[:, 0] / 2, 100 * (ratio - 1), 'o-', ms=3, color=col, label=name)
axs[0].set(title='raw (dashed) vs saved (points) differences\nrate / its ramp mean, median of pixels', ylabel='%')
axs[1].set(title='linearity applied by hand to the raw ramp (points)\nsaved differences dotted', ylabel='%')
axs[2].set(title='saved / by-hand differences − 1', ylabel='%')
for a in axs:
    a.set_xlabel('time in the ramp (s)'); a.grid(alpha=.3); a.legend(fontsize=7); a.axhline(0, color='k', lw=.4)
fig.suptitle(f'{fd.split("/")[-1]}: is the linearity correction in the saved differences? (ref {lin_name})')
fig.tight_layout(); fig.savefig(out, dpi=105)
json.dump(res, open(out.replace('.png', '.json'), 'w'), indent=1)
print(json.dumps(res, indent=1))
