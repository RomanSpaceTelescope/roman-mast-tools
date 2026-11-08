"""Fit MIST v2.5 Roman isochrones to the M13 SCA 2 ridge line in all six colours vs F146 (grid search).
Data: median colour of MS + turnoff + subgiant + RGB clean stars in 0.2-mag F146 bins (F146 16.4-22.6), error =
1.2533 * robust sigma / sqrt(n) (+) FLOOR. Model: colour of the isochrone at the same F146 on the matching branch
(below / above its own turnoff), shifted by DM and A_f = 3.1 E(B-V) * AF[f]. Free: age (each MIST age), [Fe/H] (3 grids),
DM, E(B-V) >= 0. No per-filter offsets. chi2 summed over the six colours (they share the 4 magnitudes: correlated, so chi2
is used to rank models and the errors are scaled by sqrt(chi2r)).
python -I fit_isochrone.py EXPORT.csv GROUPS.csv ISO_DIR OUT_PREFIX [RMIN_ARCSEC]"""
import sys
import itertools
import numpy as np
import pandas as pd

src, groups, isod, pre = sys.argv[1:5]
RMIN = float(sys.argv[5]) if len(sys.argv) > 5 else 0.0
ZP_PRIOR = float(sys.argv[6]) if len(sys.argv) > 6 else 0.0    # > 0: per-filter offsets (F146 = 0) fitted, Gaussian prior (mag)
F = ('f087', 'f146', 'f158', 'f213')
import os as _os
Y = _os.environ.get('ISOFIT_Y', 'f146')          # magnitude axis (reference filter: offset 0, carries DM)
OTH = tuple(f for f in F if f != Y)
F146_BRIGHT = 17.8                               # colours with F146 use only stars fainter than this in F146 (saturation)
PAIRS = list(itertools.combinations(F, 2))
AF = {'f087': 0.40, 'f146': 0.18, 'f158': 0.16, 'f213': 0.10}   # A_f / A_V (approx.)
FLOOR = 0.01
RA0, DE0 = 250.42346, 36.46131
FEHS = {'m125': -1.25, 'm150': -1.50, 'm175': -1.75}
DMS = np.arange(14.00, 14.81, 0.01)
EBVS = np.arange(0.0, 0.081, 0.01)
AGES = (8.0, 16.5)


def read_iso(path):
    cols, blocks, cur = None, [], []
    for line in open(path):
        if line.startswith('# EEP'):
            cols = line[1:].split()
            if cur:
                blocks.append(cur); cur = []
        elif not line.startswith('#') and line.strip():
            cur.append([float(v) for v in line.split()])
    blocks.append(cur)
    return [pd.DataFrame(b, columns=cols) for b in blocks if b]


e = pd.read_csv(src, low_memory=False)
g = pd.read_csv(groups)[['roman_source_id', 'group']]
e = e[e.target_id.isna()].merge(g, on='roman_source_id')
e['r'] = np.hypot((e.ra - RA0) * np.cos(np.radians(DE0)), e.dec - DE0) * 3600
s = e[e.group.isin(['main sequence', 'turnoff', 'subgiant branch', 'red giant branch']) & (e.r >= RMIN)]
MAGLO = float(__import__("os").environ.get("ISOFIT_MAGLO", "16.4"))
MAGHI = float(_os.environ.get('ISOFIT_MAGHI', '22.6'))
edges = np.arange(MAGLO, MAGHI + 0.01, 0.2)
mid = 0.5 * (edges[1:] + edges[:-1])
ridge, err, nb = {}, {}, []
for p in PAIRS:
    c = s[f'{p[0]}_mag'] - s[f'{p[1]}_mag']
    rr, ee = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        use = (s[f'{Y}_mag'] >= lo) & (s[f'{Y}_mag'] < hi)
        if 'f146' in p and Y != 'f146':
            use &= s.f146_mag > F146_BRIGHT
        k = c[use]
        n = len(k)
        if n < 20:
            rr.append(np.nan); ee.append(np.nan); continue
        med = np.median(k)
        sig = 1.4826 * np.median(np.abs(k - med))
        rr.append(med); ee.append(np.hypot(1.2533 * sig / np.sqrt(n), FLOOR))
    ridge[p], err[p] = np.array(rr), np.array(ee)
nb = [int(((s[f'{Y}_mag'] >= lo) & (s[f'{Y}_mag'] < hi)).sum()) for lo, hi in zip(edges[:-1], edges[1:])]
print(f'stars used: {len(s)} (r >= {RMIN:.0f}"), bins {len(mid)}, min n {min(nb)}', flush=True)

ridge_to = mid[np.nanargmin(ridge[('f087', 'f213')])]
print(f'magnitude axis {Y.upper()}, bins {edges[0]:.1f}-{edges[-1]:.1f}', flush=True)


def model_colours(d, dm, ebv):
    """Colour of the isochrone at each `mid` F146, MS branch below its turnoff, post-turnoff branch above."""
    av = 3.1 * ebv
    mag = {f: d[f'Roman_{f.upper()}'].to_numpy() + av * AF[f] for f in F}
    y = mag[Y] + dm
    to = np.argmin(np.where(y < 21.5, mag['f087'] - mag['f213'], 9))
    out = {}
    for p in PAIRS:
        col = mag[p[0]] - mag[p[1]]
        res = np.full(len(mid), np.nan)
        for br, sel in ((slice(0, to + 1), mid >= y[to]), (slice(to, None), mid < y[to])):
            yy, cc = y[br], col[br]
            o = np.argsort(yy)
            res[sel] = np.interp(mid[sel], yy[o], cc[o], left=np.nan, right=np.nan)
        out[p] = res
    return out, y[to]


rows = []
for tag, feh in FEHS.items():
    for d in read_iso(f'{isod}/feh_{tag}_afe_p4_vvcrit0.0_full.iso.Roman'):
        age = 10 ** (d.log10_isochrone_age_yr.iat[0] - 9)
        if not AGES[0] <= age <= AGES[1]:
            continue
        d = d[d.phase.isin([0, 2])]
        for ebv in EBVS:
            for dm in DMS:
                mc, ito = model_colours(d, dm, ebv)
                res, wts, A, pen = [], [], [], []
                for p in PAIRS:
                    have = np.isfinite(ridge[p])            # no data in the bin: skipped
                    r = ridge[p] - mc[p]
                    w = 1 / err[p]
                    bad = ~np.isfinite(r)
                    npen_p = int((bad & have).sum())        # data but the model doesn't reach it: penalty
                    r = np.where(bad, 0.0, r)
                    res.append(r[have]); wts.append(np.where(bad, 0.0, w)[have])
                    pen.append(npen_p)
                    row = np.zeros(3)                   # offsets for F087, F158, F213 (data - model)
                    for f, sg in ((p[0], 1), (p[1], -1)):
                        if f != Y:
                            row[OTH.index(f)] += sg
                    A.append(np.tile(row, (int(have.sum()), 1)))
                res, wts, A = np.concatenate(res), np.concatenate(wts), np.vstack(A)
                npen = int(sum(pen))
                off = np.zeros(3)
                if ZP_PRIOR > 0:
                    M = np.vstack([A * wts[:, None], np.eye(3) / ZP_PRIOR])
                    y = np.concatenate([res * wts, np.zeros(3)])
                    off = np.linalg.lstsq(M, y, rcond=None)[0]
                rr = (res - A @ off) * wts
                chi2 = float(np.sum(rr ** 2) + np.sum((off / ZP_PRIOR) ** 2 if ZP_PRIOR > 0 else 0) + 100.0 * npen)
                rows.append(dict(feh=feh, age=age, dm=round(dm, 3), ebv=round(ebv, 3), chi2=chi2, n=len(res), iso_to=ito,
                                 **{f'off_{f}': (off[OTH.index(f)] if f != Y else 0.0) for f in F}))
R = pd.DataFrame(rows).sort_values('chi2')
TAG = ("_r%d" % RMIN if RMIN else "") + ("_zp%g" % ZP_PRIOR if ZP_PRIOR else "") + ("_m%g" % MAGLO if MAGLO != 16.4 else "") + ("_y%s" % Y if Y != 'f146' else "")
R.to_csv(f'{pre}_isofit_grid{TAG}.csv', index=False)
best = R.iloc[0]
dof = best.n - 4 - (3 if ZP_PRIOR > 0 else 0)
if ZP_PRIOR > 0:
    print(f'per-filter offsets (data - model, {Y.upper()} = 0; prior {ZP_PRIOR}): ' +
          ', '.join(f'{f.upper()} {best[f"off_{f}"]:+.3f}' for f in OTH))
print(f'best: [Fe/H] {best.feh:+.2f}, age {best.age:.2f} Gyr, DM {best.dm:.2f}, E(B-V) {best.ebv:.2f}, '
      f'chi2 {best.chi2:.0f} / {dof} dof (chi2r {best.chi2 / dof:.1f}); ridge turnoff {Y.upper()} {ridge_to:.2f}, model {best.iso_to:.2f}')
for lab, q in (('[Fe/H] -1.5, E(B-V) 0.02', (R.feh == -1.5) & (R.ebv.round(2) == 0.02)),
               ('  + DM 14.35', (R.feh == -1.5) & (R.ebv.round(2) == 0.02) & (R.dm.round(2) == 14.35))):
    b = R[q]; b = b.loc[b.groupby('age').chi2.idxmin()]; b = b[(b.age > 9.5) & (b.age < 16.5)]
    print(f'{lab}: ' + ' '.join(f'{a:.1f}:{c / dof:.1f}(DM {m:.2f})' for a, c, m in zip(b.age, b.chi2, b.dm)))
# marginal "1-sigma" ranges with chi2 scaled to chi2r = 1
scale = best.chi2 / dof
ok = R[(R.chi2 - best.chi2) / scale < 1.0]
print('Delta chi2 (scaled) < 1:  age %.2f-%.2f Gyr, DM %.2f-%.2f, E(B-V) %.2f-%.2f, [Fe/H] %s' %
      (ok.age.min(), ok.age.max(), ok.dm.min(), ok.dm.max(), ok.ebv.min(), ok.ebv.max(), sorted(ok.feh.unique())))
print('\nbest per [Fe/H] and per age (min over DM, E(B-V)):')
bt = R.loc[R.groupby(['feh', 'age']).chi2.idxmin()]
for feh, gg in bt.groupby('feh'):
    gg = gg.sort_values('age')
    print(f' [Fe/H] {feh:+.2f}: ' + '  '.join(f'{a:.1f}:{c / dof:.1f}(DM {m:.2f},E {x:.2f})'
                                              for a, c, m, x in zip(gg.age, gg.chi2, gg.dm, gg.ebv) if 10 <= a <= 15.5))
# residuals of the best model
d = min((x for x in read_iso(f'{isod}/feh_{dict((v, k) for k, v in FEHS.items())[best.feh]}_afe_p4_vvcrit0.0_full.iso.Roman')),
        key=lambda x: abs(10 ** (x.log10_isochrone_age_yr.iat[0] - 9) - best.age))
mc, _ = model_colours(d[d.phase.isin([0, 2])], best.dm, best.ebv)
O = {f: best[f'off_{f}'] for f in F}
res = pd.DataFrame({Y: mid, 'n': nb, **{f'{a}-{b}': (ridge[(a, b)] - mc[(a, b)] - (O[a] - O[b])).round(3) for a, b in PAIRS}})
res.to_csv(f'{pre}_isofit_resid{TAG}.csv', index=False)
print('\nridge - best model (mag):'); print(res.to_string(index=False))
