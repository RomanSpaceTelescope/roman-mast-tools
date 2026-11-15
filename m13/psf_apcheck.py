import os
src = open('/home/mrizzo/m13_work/psf_step2.py').read().split('ITER = int')[0]
exec(src)
corr = np.load(OUT / 'psf_corr_iter2.npy')
for name, c in (('nominal', None), ('corrected', corr)):
    t, *_ = fit_all(c); g = t[t['flags'] == 0]
    rat = []
    for row in g:
        k = row['k']; d = cut[k].astype(float); x = row['x_drz'] - cj[k]; y = row['y_drz'] - ci[k]
        rr = np.hypot(xx + H - x, yy + H - y)
        A = local_model(k)
        if c is not None:
            c0 = A.shape[0] // 2; A = A.copy(); A[c0-NC:c0+NC+1, c0-NC:c0+NC+1] += c; A *= local_model(k).sum() / A.sum()
        psf = ImagePSF(A, oversampling=UP)
        ap = np.nansum((d - row['bkg'])[rr <= 20])
        mod = np.nansum(psf.evaluate(xx + H, yy + H, flux=row['flux'], x_0=x, y_0=y)[rr <= 20])
        rat.append(ap / mod)
    rat = np.array(rat); b = g['flux'] > np.quantile(g['flux'], .75)
    print(f'{name}: aperture(r=20 drz)/model-in-aperture median {np.median(rat):.4f}, bright quartile {np.median(rat[b]):.4f}')
