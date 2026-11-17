# Side-by-side light curves of a few stars: v1 DIA (sca02/dia_test), v2-A, v2-B (test tiles 3_3, 6_6).
# Targets: v1 candidates in those tiles, catalogued RR? in tile 3_3, plus 2 ordinary stars (bright / faint) as noise references.
#   python lc_compare_few.py <outdir> -> lc_compare_few.png, lc_compare_few.csv
import sys
from pathlib import Path
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
W = Path('/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work'); V = Path('/home/mrizzo/roman-mast-tools/m13/sca02/var')
OUT = Path(sys.argv[1]); OUT.mkdir(parents=True, exist_ok=True)
m1 = pd.read_csv(W / 'sca02/master_sca02.csv'); m2 = pd.read_csv(W / 'sca02_v2/dia/master_sca02_v2.csv')
Z = {'v1': np.load(W / 'sca02/dia_test/lc/lightcurves.npz', allow_pickle=True),
     'v2-A': np.load(W / 'sca02_v2/dia/dia_A_test/lc/lightcurves.npz', allow_pickle=True),
     'v2-B': np.load(W / 'sca02_v2/dia/dia_B_test/lc/lightcurves.npz', allow_pickle=True)}
exps = list(Z['v1']['exps']); assert all(list(z['exps']) == exps for z in Z.values())
t = (Z['v1']['mjd'] - Z['v1']['mjd'].min()) * 24
point = np.array([e[16:19] + e[19:] for e in exps])
kn = pd.read_csv(V / 'known_variables_match.csv')
T = [(481245 * 0 + 366567, 'cand 366567: pulsator P 4.85 h'), (355793, 'cand 355793: single eclipse 3 %, ~4 h')]
rr = kn[(kn.otype == 'RR?') & kn.id.notna() & (kn.sep < 1) & ~kn.near_sat.astype(bool) & (kn.near_flux > 3000)]
T += [(int(rr.id.iloc[0]), f'known {rr.name.iloc[0]} (RR?)')] if len(rr) else []
fin = np.flatnonzero(np.isfinite(m2.x_nat) & np.isfinite(m2.y_nat))
d, jj = cKDTree(np.c_[m2.x_nat.values[fin], m2.y_nat.values[fin]]).query(np.c_[m1.x_nat, m1.y_nat])
j = fin[jj]
meas1, measA, measB = (set(Z[k]['measured']) for k in ('v1', 'v2-A', 'v2-B'))
rng = np.random.default_rng(1)
for lo, hi, lab in ((1500, 3000, 'ordinary star ~2000 DN/s'), (60, 150, 'ordinary star ~100 DN/s')):
    c = [i for i in meas1 if lo < m1.flux_nat[i] < hi and d[i] < 1 and j[i] in measA and j[i] in measB]
    T.append((int(rng.choice(c)), lab))
def corr(F):
    r = F.astype(np.float64) / np.nanmedian(F)
    for p in np.unique(point):
        k = point == p; r[k] /= np.nanmedian(r[k])
    return r
def binned(x, y, n=6):  # n exposures per bin
    k = len(x) // n * n; return x[:k].reshape(-1, n).mean(1), np.nanmean(y[:k].reshape(-1, n), 1)
rows = []; fig, ax = plt.subplots(len(T), 1, figsize=(13, 2.6 * len(T)), sharex=True)
for a, (i1, lab) in zip(ax, T):
    i2 = int(j[i1]); ok = d[i1] < 1 and i1 in meas1 and i2 in measA and i2 in measB
    if not ok: a.set_title(lab + ': not in all three'); continue
    for k, (nm, z, idx, c, off) in enumerate((('v1', Z['v1'], i1, 'k', 0), ('v2-A', Z['v2-A'], i2, 'C1', 0), ('v2-B', Z['v2-B'], i2, 'C2', 0))):
        r = corr(z['F'][idx]); s = 1.4826 * np.nanmedian(abs(r - np.nanmedian(r)))
        bx, by = binned(t, r); a.plot(bx, by + (k - 1) * 0.0, '-', color=c, lw=1.2, label=f'{nm} (rms {100 * s:.2f} %)', alpha=.85)
        rows.append(dict(target=lab, method=nm, flux_dn_s=float(m1.flux_nat[i1]), rms_pct=100 * s, dip_pct=100 * (1 - np.nanmin(by)), cov=float(np.isfinite(r).mean())))
    a.set_title(f'{lab}   (v1 id {i1}, {m1.flux_nat[i1]:.0f} DN/s)', fontsize=9, loc='left'); a.legend(ncol=3, fontsize=7, loc='upper right'); a.set_ylabel('F / median')
ax[-1].set_xlabel('hours since first exposure (dither-corrected, 6-exposure means)'); fig.tight_layout(); fig.savefig(OUT / 'lc_compare_few.png', dpi=120)
D = pd.DataFrame(rows); D.to_csv(OUT / 'lc_compare_few.csv', index=False); print(D.to_string(float_format='%.3f'))
