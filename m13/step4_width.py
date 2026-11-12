exec(open('step4.py').read().split("if __name__ == '__main__' or True:")[0])
with ThreadPoolExecutor(4) as ex:
    exps = list(ex.map(load, pick))
for e in exps: refine(e)
SIGS = [0, 0.1, 0.2, 0.3]
yy5, xx5 = np.mgrid[-2:3, -2:3]
def score(e, psf):
    d, er = e['data'], e['err']
    bad = ((e['dq'] & rcp.BAD_DQ_BITS) != 0) | ~np.isfinite(d) | ~np.isfinite(er) | (er <= 0)
    init = Table({'x': e['xp'][astro], 'y': e['yp'][astro], 'flux': np.asarray(m['flux_nat'])[astro]})
    phot = PSFPhotometry(psf, fit_shape=(5, 5), aperture_radius=2, localbkg_estimator=LocalBackground(8, 12, MMMBackground()))
    r = phot(np.where(bad, 0, d), error=np.where(bad, 1e10, er), mask=bad, init_params=init)
    res = phot.make_residual_image(np.where(bad, 0, d), psf_shape=(11, 11))
    out = []
    for x, y, f in zip(r['x_fit'], r['y_fit'], r['flux_fit']):
        i, j = int(round(y)), int(round(x))
        out.append(np.sum(np.abs(res[i - 2:i + 3, j - 2:j + 3])) / f)
    return np.nanmedian(out)
for e in exps:
    sc = [score(e, ImagePSF(gaussian_filter(N, s * UPN) if s else N, oversampling=UPN)) for s in SIGS]
    print(e['name'], 'core resid for extra sigma', SIGS, ':', np.round(sc, 4), ' best', SIGS[int(np.argmin(sc))], flush=True)
