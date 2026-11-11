"""Apply an L-flat (fitted elsewhere) to a program's own catalogs: star
repeatability before/after, per SCA; plus that program's own fit for comparison.
usage: python apply_test.py PROGRAM_L4_DIR LFLAT_DIR OUT_DIR FILTERS"""
import sys, os, json, numpy as np, roman_lflat as L
prog, ldir, out, filts = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4].split(',')
os.makedirs(out, exist_ok=True)
dirs = L.exposure_dirs([prog])
data = L.load(dirs, filters=set(filts))
res = {}
for f in filts:
    d = data.get(f)
    if d is None:
        continue
    cat = d['cat']; cat['star'] = L.match(cat, 0.2, 3, 150000)
    meta = L.load_lflat(os.path.join(ldir, f'lflat_{f}.json'))
    use = cat['star'] >= 0
    y = cat['mag'] - 2.5 * cat['log_pam']; sig2 = cat['err'] ** 2 + 0.005 ** 2
    m = np.zeros(len(y))
    for s in np.unique(cat['sca'][use]):
        k = use & (cat['sca'] == s)
        c = meta['scas'].get(str(int(s)), meta['scas'].get(int(s)))
        m[k] = L.evaluate(np.asarray(c['coef_mag']), meta['degree'], cat['x'][k], cat['y'][k])
    before = L.offsets_without_model(cat, use, y, sig2)
    after = L.offsets_without_model(cat, use, y - m, sig2)
    own = L.fit_filter(d, quiet=True)
    per = {}
    for s in sorted(np.unique(cat['sca'][use]).tolist()):
        k = use & (cat['sca'] == s)
        per[int(s)] = dict(n=int(k.sum()), rstd_before=L._rstd(before[k]) * 1e3,
                           rstd_after=L._rstd(after[k]) * 1e3,
                           med_before=float(np.nanmedian(before[k]) * 1e3),
                           med_after=float(np.nanmedian(after[k]) * 1e3),
                           step_own_pct=float(100 * (10 ** (-0.4 * own['coef'][s][0]) - 1)) if s in own['coef'] else None,
                           step_ext_pct=float(100 * (10 ** (-0.4 * np.asarray(meta['scas'][str(int(s))]['coef_mag'])[0]) - 1)))
    res[f] = dict(n_det=int(use.sum()), n_star=int(cat['star'].max() + 1),
                  rstd_before=L._rstd(before[use]) * 1e3, rstd_after=L._rstd(after[use]) * 1e3,
                  own_after=L._rstd(own['resid'][own['used']]) * 1e3, per_sca=per)
    print(f, json.dumps({k: (round(v, 2) if isinstance(v, float) else v) for k, v in res[f].items() if k != 'per_sca'}), flush=True)
    for s, r in per.items():
        print(f'  SCA{s:02d} n={r["n"]:6d} rstd {r["rstd_before"]:5.1f}->{r["rstd_after"]:5.1f} mmag  median {r["med_before"]:+6.1f}->{r["med_after"]:+6.1f}  step ext {r["step_ext_pct"]:+6.2f}% own {r["step_own_pct"]:+6.2f}%', flush=True)
json.dump(res, open(os.path.join(out, 'apply_test.json'), 'w'), indent=1)
