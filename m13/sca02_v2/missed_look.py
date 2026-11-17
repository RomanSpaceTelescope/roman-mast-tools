# Light curves of v1 candidates that the v2 searches miss: v1 DIA, v2-A, v2-B for the same star (matched by position).
#   python -I missed_look.py <outdir>   -> missed_look.png, missed_look.csv
import sys, os
from pathlib import Path
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
W = Path('/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work')
OUT = Path(sys.argv[1]); OUT.mkdir(parents=True, exist_ok=True)
m1 = pd.read_csv(W / 'sca02/master_sca02.csv', usecols=['id', 'x_nat', 'y_nat'])
m2 = pd.read_csv(W / 'sca02_v2/dia/master_sca02_v2.csv', usecols=['id', 'x_nat', 'y_nat'])
import os
STARS = [int(s) for s in os.environ.get('M13_STARS', '626779,337177,337191,337194,632524,506731').split(',')]   # v1 candidate ids
files = {'v1 DIA': W / 'sca02/dia/lc/lightcurves.npz', 'v2-A': W / 'sca02_v2/dia/dia_A_var/lc/lightcurves.npz',
         'v2-B': W / 'sca02_v2/dia/dia_B_var/lc/lightcurves.npz'}
rows = {}
for v1 in STARS:
    r = m1.loc[m1.id == v1].iloc[0]
    d = np.hypot(m2.x_nat - r.x_nat, m2.y_nat - r.y_nat); rows[v1] = int(d.idxmin())
fig, axs = plt.subplots(len(STARS), 3, figsize=(15, 3 * len(STARS)), sharex=True)
rec = []
for c, (name, f) in enumerate(files.items()):
    z = np.load(f, allow_pickle=True)
    mjd = z['mjd']; t = (mjd - mjd[0]) * 24
    pe = np.array([e[16:25] for e in z['exps'].astype(str)])
    for i, v1 in enumerate(STARS):
        idx = v1 if name == 'v1 DIA' else rows[v1]
        F = np.asarray(z['F'][idx], float)          # reads the full array once per file (large)
        r = F / np.nanmedian(F)
        for p in np.unique(pe):
            k = pe == p; r[k] /= np.nanmedian(r[k])
        ok = np.isfinite(r)
        # 6-exposure means (one visit)
        n = (len(r) // 6) * 6
        if ok.sum() < 10: ax = axs[i, c]; ax.set_title(f'v1 {v1} | {name} row {idx} | cov {ok.mean():.2f} (not enough data)', fontsize=9); rec.append(dict(v1_id=v1, method=name, row=idx, coverage=ok.mean(), min_bin=np.nan, rms_bin=np.nan)); continue
        tb = np.nanmean(t[:n].reshape(-1, 6), 1); rb = np.nanmean(r[:n].reshape(-1, 6), 1)
        ax = axs[i, c]
        ax.plot(t, r, '.', ms=1.5, c='0.6'); ax.plot(tb, rb, 'o', ms=3, c='C3')
        lo, hi = np.nanpercentile(r, [0.5, 99.5]) if ok.sum() > 10 else (np.nan, np.nan)
        if np.isfinite(lo) and np.isfinite(hi): ax.set_ylim(lo - 0.02, hi + 0.02)
        ax.set_title(f'v1 {v1} | {name} row {idx} | cov {ok.mean():.2f}', fontsize=9)
        if c == 0: ax.set_ylabel(f'v1 {v1}\nflux / median')
        rec.append(dict(v1_id=v1, method=name, row=idx, coverage=ok.mean(), min_bin=np.nanmin(rb), rms_bin=np.nanstd(rb)))
    del z
for ax in axs[-1]: ax.set_xlabel('hours since first exposure')
plt.tight_layout(); plt.savefig(OUT / (os.environ.get('M13_TAG', 'missed_look') + '.png'), dpi=80)
pd.DataFrame(rec).to_csv(OUT / (os.environ.get('M13_TAG', 'missed_look') + '.csv'), index=False); print(pd.DataFrame(rec).to_string())
