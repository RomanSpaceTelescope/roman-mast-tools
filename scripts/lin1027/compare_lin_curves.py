"""Old (ground, 2026-09-01 entry) vs new (0093 in-flight, 2023-08-01 entry) linearity polynomials, per SCA.
Corrected charge C(R) = sum_k c_k R^k (R = raw counts above the reset, the convention of romancal's linearity step).
Plots the local gain dC/dR (new / old − 1) and C_new/C_old − 1 vs raw R, median over a 512×512 central block.
usage: python compare_lin_curves.py RMAP OUT_PNG"""
import sys, re, os, numpy as np, asdf, json
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'serif'
rmap, out = sys.argv[1:3]; t = open(rmap).read(); P = os.environ['CRDS_PATH'] + '/references/roman/wfi/'
R = np.linspace(50, 60000, 600); fig, ax = plt.subplots(1, 2, figsize=(14, 5)); res = {}
from crds.client import api
for s in range(1, 19):
    m = re.search(rf"'WFI{s:02d}' : UseAfter\(\{{\s*'2023-08-01 00:00:00' : '(\S+?)',\s*'2026-09-01 00:00:00' : '(\S+?)'", t)
    new, old = m.group(1), m.group(2); cur = {}
    for k, f in (('old', old), ('new', new)):
        if not os.path.exists(P + f): api.dump_references('roman_0093.pmap', [f])
        with asdf.open(P + f, lazy_load=True, memmap=True) as a:
            c = np.asarray(a['roman']['coeffs'][:, 1792:2304:8, 1792:2304:8], float).reshape(10, -1)   # 64×64 sample of a 512 block
        C = np.polynomial.polynomial.polyval(R, c)                      # (npix, nR)
        dC = np.polynomial.polynomial.polyval(R, np.polynomial.polynomial.polyder(c))
        cur[k] = (np.nanmedian(C, 0), np.nanmedian(dC, 0))
    g = (cur['new'][1] / cur['old'][1] - 1) * 100; r = (cur['new'][0] / cur['old'][0] - 1) * 100
    col = plt.cm.tab20((s - 1) % 20)
    ax[0].plot(R / 1e3, g, color=col, lw=1, label=f'{s}'); ax[1].plot(R[R >= 1000] / 1e3, r[R >= 1000], color=col, lw=1)   # C ~ 0 below: ratio meaningless
    res[s] = dict(old=old, new=new, dgain_pct_at={q: float(np.interp(q, R, g)) for q in (500, 2000, 5000, 15000, 40000)},
                  dC_pct_at={q: float(np.interp(q, R, r)) for q in (500, 2000, 5000, 15000, 40000)})
for a in ax: a.axhline(0, c='k', lw=.6); a.set_xlabel('raw counts above reset R (10³ DN)'); a.set_xscale('log')
ax[0].set(ylabel='local gain dC/dR: new / old − 1 (%)', title='(a) slope of the correction (what a rate sees)')
ax[1].set(ylabel='corrected charge C: new / old − 1 (%)', title='(b) total correction (R ≥ 1000 DN)')
ax[0].legend(ncol=6, fontsize=6, title='SCA'); fig.suptitle('Classical linearity: 0093 in-flight file vs ground file (median of a central 512² block)')
fig.tight_layout(); fig.savefig(out, dpi=130); json.dump(res, open(out.replace('.png', '.json'), 'w'), indent=1)
for s, v in res.items(): print(s, v['old'][-9:-5], v['new'][-9:-5], {k: round(x, 2) for k, x in v['dgain_pct_at'].items()})
