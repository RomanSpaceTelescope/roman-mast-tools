"""Per-detection star-repeatability offsets for program 1008, per SCA:
no flat, 1008's own fit (held-out: fit on half the stars, evaluated on the
other half), the 1059 master flat, and the 1006 default (calib/lflat).
usage: python resid_compute.py L4_PROGRAM_DIR OUT_DIR FILTERS"""
import sys, os, numpy as np, roman_lflat as L
prog, out, filts = sys.argv[1], sys.argv[2], sys.argv[3].split(',')
os.makedirs(out, exist_ok=True)
FLATS = {'m1059': '/mnt/roman-science-east-2/mrizzo/lflat/master_1059_20261030/lflat_{f}.json',
         'd1006': os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../calib/lflat/lflat_{f}.json')}
data = L.load(L.exposure_dirs([prog]), filters=set(filts))

def model_from(coef_of, degree, cat, sel):
    m = np.full(len(cat['x']), np.nan)
    for s in np.unique(cat['sca'][sel]):
        k = sel & (cat['sca'] == s)
        c = coef_of(int(s))
        if c is not None:
            m[k] = L.evaluate(np.asarray(c), degree, cat['x'][k], cat['y'][k])
    return m

for f in filts:
    d = data.get(f)
    if d is None:
        print(f, 'no data'); continue
    cat = d['cat']; cat['star'] = L.match(cat, 0.2, 3, None)
    use = cat['star'] >= 0
    y = cat['mag'] - 2.5 * cat['log_pam']; sig2 = cat['err'] ** 2 + 0.005 ** 2
    res = {'sca': cat['sca'], 'before': L.offsets_without_model(cat, use, y, sig2)}
    # own held-out
    nstar = int(cat['star'].max()) + 1
    half = np.random.default_rng(1).random(nstar) < 0.5
    own = np.full(len(y), np.nan)
    for sel in (half, ~half):
        fit = L.fit_filter(d, stars=sel, quiet=True)
        other = use & ~sel[np.maximum(cat['star'], 0)] & np.isin(cat['sca'], fit['scas'])
        m = model_from(lambda s: fit['coef'].get(s), fit['degree'], cat, other)
        o = L.offsets_without_model(cat, other, y - m, sig2)
        own[other] = o[other]
    res['own1008_heldout'] = own
    for name, pat in FLATS.items():
        p = pat.format(f=f)
        if not os.path.isfile(p):
            continue
        meta = L.load_lflat(p)
        sc = meta['scas']
        m = model_from(lambda s: sc.get(str(s), sc.get(s, {})).get('coef_mag'), meta['degree'], cat, use)
        ok = use & np.isfinite(m)
        res[name] = L.offsets_without_model(cat, ok, y - np.nan_to_num(m), sig2)
        if name == 'd1006':   # 1006 flat was fitted on zp-corrected mags: add the per-SCA k too
            import roman_zp_correct as Z
            spec = Z.load().spec()
            k = np.array([spec['dmag'].get((f, int(s)), 0.0) for s in cat['sca']])
            res['k_d1006'] = L.offsets_without_model(cat, ok, y + k - np.nan_to_num(m), sig2)
            res['k_only'] = L.offsets_without_model(cat, use, y + k, sig2)
    np.savez_compressed(os.path.join(out, f'resid_{f}.npz'), **res)
    print(f, 'n_det', int(use.sum()), ' '.join(f'{k}={1e3*L._rstd(v[np.isfinite(v)]):.1f}' for k, v in res.items() if k != 'sca'), flush=True)
