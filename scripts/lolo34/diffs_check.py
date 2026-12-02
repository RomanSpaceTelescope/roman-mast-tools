"""Check a `_diffs.asdf` from `roman-l1-batch calibrate --save-diffs`.

usage: python scripts/lolo34/diffs_check.py DIFFS.asdf CAL.asdf OUT.png

1. uniform mean of the differences (= uniform-weight slope) vs L2 data + dumo
   (also uniform-weight), pixel by pixel, in rate bins;
2. rate per difference vs time for pixels in rate bins (normalised to the median
   rate over the ramp): a count-rate or charge-dependent response shows as a
   slope in time that depends on brightness.
"""
import sys, json
import numpy as np
import asdf
import roman_datamodels as rdm
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

fd, fc, out = sys.argv[1:4]
with asdf.open(fd, lazy_load=False, memmap=False) as af:
    d = np.asarray(af['diff']); dq = np.asarray(af['dq']); tdf = np.asarray(af['t_diff'])
    meta = dict(af['meta'])
with rdm.open(fc) as m:
    l2 = np.asarray(m.data, float) + np.asarray(m.dumo, float)
    l2dq = np.asarray(m.dq)
    rf = m.meta.ref_file
    flat_name, dark_name = str(rf.flat), str(rf.dark)
import crds, os
def _ref(n):
    n = n.replace('crds://', '')
    return crds.locate_file(n, 'roman')
with rdm.open(_ref(flat_name)) as f:
    flat = np.asarray(f.data, float)
with rdm.open(_ref(dark_name)) as f:
    dslope = np.asarray(f.dark_slope, float)
if dslope.shape != l2.shape:
    b = (dslope.shape[0] - l2.shape[0]) // 2
    dslope = dslope[b:b + l2.shape[0], b:b + l2.shape[1]]
ny, nx = l2.shape
if d.shape[1:] != l2.shape:                       # ramp includes the 4-px reference border
    b = (d.shape[1] - ny) // 2
    d, dq = d[:, b:b + ny, b:b + nx], dq[:, b:b + ny, b:b + nx]
good = (dq == 0).all(0) & (l2dq == 0)
mean = d.mean(0)
# L2 = (slope - dark) / flat  ->  expected mean(diffs) = L2 * flat + dark
model = l2 * flat + dslope
bins = [0.5, 2, 20, 200, 2000, 20000]
rows = []
fig, ax = plt.subplots(1, 2, figsize=(13, 5))
for lo, hi in zip(bins[:-1], bins[1:]):
    s = good & (l2 > lo) & (l2 <= hi)
    n = int(s.sum())
    if n < 20:
        continue
    r = float(np.median(mean[s] / l2[s]))
    r2 = float(np.median(mean[s] / model[s]))
    tot = d[:, s].sum(1)                      # summed rate of the bin per difference
    prof = tot / tot.mean()
    rows.append({'bin': [lo, hi], 'n': n, 'median diffmean/L2': r,
                 'median diffmean/(L2*flat+dark)': r2,
                 'first/last diff': float(prof[0] / prof[-1])})
    ax[1].plot(tdf, prof, 'o-', ms=3, label=f'{lo}-{hi} DN/s (n={n})')
ax[0].hexbin(np.log10(np.clip(l2[good], 0.1, None)),
             (mean[good] / model[good]), gridsize=150, bins='log', extent=(-1, 4.5, 0.8, 1.2))
ax[0].set(xlabel='log10 L2 data+dumo (DN/s)', ylabel='mean(diffs) / (L2 x flat + dark)',
          title='mean of differences vs L2 uniform slope\nafter undoing flat and dark')
ax[1].set(xlabel='time of difference (s)', ylabel='summed rate / its mean over the ramp',
          title='summed rate of all pixels in a rate bin, per difference')
ax[1].legend(fontsize=8); ax[1].grid(alpha=.3)
fig.suptitle(f"{meta['filename']} {meta['detector']} {meta['optical_element']}: {meta['units']}")
fig.tight_layout(); fig.savefig(out, dpi=110)
print(json.dumps({'shape': list(d.shape), 't_diff': tdf.round(2).tolist(), 'bins': rows}, indent=1))
