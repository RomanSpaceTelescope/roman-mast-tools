# Compare lc.py light curves with deblend.py prototype boxes: example stars + noise of constant stars.
import sys, glob
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

S = Path(__file__).resolve().parent.parent
d = np.load(S / 'phot/lc_r2.5/lightcurves.npz', allow_pickle=True)
F0, t = d['F'], (d['mjd'] - d['mjd'][0]) * 24
m = pd.read_csv(S / 'master_sca02.csv', usecols=['x_nat', 'y_nat', 'flux_nat', 'saturated', 'near_saturated', 'iso'])
EX = [496023, 496000, 495999, 481245, 481244, 481246]
rr = lambda f: (lambda q: (q[1] - q[0]) / 2)(np.nanpercentile(f / np.nanmedian(f, 1, keepdims=True), [16, 84], axis=1))
rows, curves = [], {}
for p in sorted(glob.glob(str(S / 'phot/lc_r2.5_deblend/box_*.npz'))):
    q = np.load(p); sel = q['sel']
    F1 = q['dF'] + m.flux_nat.values[sel, None]
    x, y = m.x_nat.values[sel], m.y_nat.values[sel]
    b = [float(v) for v in Path(p).stem.split('_')[1:]]
    inner = (x > b[0]) & (x < b[1]) & (y > b[2]) & (y < b[3])
    for i in EX:
        w = np.flatnonzero(sel == i)
        if len(w): curves[i] = (F0[i], F1[w[0]])
    # constant-star noise, clean isolated 200-5000 DN/s, both versions
    fl = m.flux_nat.values[sel]
    good = inner & ~m.saturated.values[sel] & ~m.near_saturated.values[sel] & m.iso.values[sel]
    for lo, hi in [(30, 100), (100, 300), (300, 1000), (1000, 5000)]:
        k = good & (fl > lo) & (fl < hi) & (np.isfinite(F0[sel]).mean(1) > .8)
        if k.sum() < 10: continue
        rows.append(dict(box=Path(p).stem, flux=f'{lo}-{hi}', n=int(k.sum()),
                         rms_old=np.nanmedian(rr(F0[sel][k])), rms_deblend=np.nanmedian(rr(F1[k])),
                         neg_old=int((F0[sel][k] < 0).any(1).sum()), neg_deblend=int((F1[k] < 0).any(1).sum())))
    allk = inner & np.isfinite(F0[sel]).any(1)
    rows.append(dict(box=Path(p).stem, flux='all with a row', n=int(allk.sum()),
                     neg_old=int((F0[sel][allk] < 0).any(1).sum()), neg_deblend=int((F1[allk] < 0).any(1).sum())))
print(pd.DataFrame(rows).to_string(float_format='%.4f'))
fig, ax = plt.subplots(len(curves), 1, figsize=(10, 1.9 * len(curves)), sharex=True)
for a, (i, (f0, f1)) in zip(ax, curves.items()):
    a.plot(t, f0 / np.nanmedian(f0), '.', ms=1.5, color='0.6', label='lc.py')
    a.plot(t, f1 / np.nanmedian(f1), '.', ms=1.5, color='C3', label='deblended')
    a.axhline(0, color='k', lw=.5)
    a.set_title(f'#{i}  {m.flux_nat[i]:.0f} DN/s  ({m.x_nat[i]:.1f}, {m.y_nat[i]:.1f})', fontsize=8)
ax[0].legend(fontsize=7, markerscale=4); ax[-1].set_xlabel('hours')
fig.tight_layout(); fig.savefig(S / 'var/deblend_examples.png', dpi=90)
