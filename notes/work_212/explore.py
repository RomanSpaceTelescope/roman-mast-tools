import sys, numpy as np
from astropy.table import Table
t = Table.read(sys.argv[1])
mag = np.asarray(t['mag_ab'], float); z = np.asarray(t['z'], float); use = np.asarray(t['use'], bool)
star = np.asarray(t['star']); iexp = np.asarray(t['iexp'])
def rstd(a):
    a = a[np.isfinite(a)]
    return 1.4826 * np.median(np.abs(a - np.median(a))) if a.size > 10 else np.nan
base = use & (mag > 18) & (mag < 22)
for c in ['cp_qfit_z', 'cp_crowding', 'cp_sharpness', 'cp_pass_number', 'dq_pix']:
    v = np.asarray(t[c], float)
    if c == 'dq_pix':
        v = ((v.astype(np.int64) & 4) != 0).astype(float)   # JUMP_DET
    qs = np.nanpercentile(v[base], [0, 10, 25, 50, 75, 90, 97, 100]) if c not in ('cp_pass_number', 'dq_pix') else np.unique(v[base])
    print(c)
    edges = np.unique(qs)
    if c in ('cp_pass_number', 'dq_pix'):
        for e in edges:
            k = base & (v == e)
            print(f'   =={e:g} n={k.sum()} out={np.mean(np.abs(z[k])>4):.2%} rstd={rstd(z[k]):.2f}')
        continue
    for a, b in zip(edges[:-1], edges[1:]):
        k = base & (v >= a) & (v <= b)
        print(f'   [{a:.3g},{b:.3g}] n={k.sum()} out={np.mean(np.abs(z[k])>4):.2%} rstd={rstd(z[k]):.2f}')
# repeatability in mag (exp 1-4 only, same pointing), bright end
r = mag - np.nan
# per-star median over exps 0-3
k4 = use & (iexp < 4)
from collections import defaultdict
idx = np.flatnonzero(k4); o = np.argsort(star[idx], kind='stable'); idx = idx[o]
groups = np.split(idx, np.flatnonzero(np.diff(star[idx])) + 1)
res = np.full(len(t), np.nan)
for g in groups:
    if len(g) == 4:
        res[g] = (mag[g] - mag[g].mean()) * np.sqrt(4 / 3)
err = np.asarray(t['mag_err'], float)
print('back-to-back (exp 1-4) repeat per detection, mmag rstd; median mag_err mmag; good=cp_flag empty')
flag = np.asarray(t['cp_flag']).astype(str)
for a in np.arange(14, 23.5, 1):
    k = np.isfinite(res) & (mag >= a) & (mag < a + 1)
    kg = k & (flag == '')
    print(f'  {a:.0f}-{a+1:.0f}: n={k.sum():6d} rstd={1000*rstd(res[k]):6.1f} err={1000*np.nanmedian(err[k]):6.1f}  good: rstd={1000*rstd(res[kg]):6.1f}')
