exec(open('step3_outer.py').read().split('# per pixel: ratio_i')[0])
invf = 1.0 / (np.asarray(stars['flux_nat']) * 16)
rr0 = np.hypot(xx, yy); Aup = psf.evaluate(xx, yy, flux=1.0, x_0=0, y_0=0)
for lo, hi in ((16, 24), (24, 40), (40, 80), (80, 120), (120, 160)):
    m = (rr0 >= lo) & (rr0 < hi)
    y = np.array([np.nanmedian(r[m]) for r in ratio]) / Aup[m].mean()
    ok = np.isfinite(y)
    for it in range(4):
        p = np.polyfit(invf[ok], y[ok], 1); res = y - np.polyval(p, invf)
        ok = np.isfinite(y) & (np.abs(res) < 3 * 1.4826 * np.nanmedian(np.abs(res[ok])))
    b = p[0] * np.median(invf) / Aup[m].mean()
    print(f'r {lo/4:4.0f}-{hi/4:4.0f} native: intercept/model {p[1]:.3f}, median {np.nanmedian(y):.3f}, '
          f'brightest 20% median {np.nanmedian(y[invf < np.quantile(invf, .2)]):.3f}; '
          f'implied leftover light {p[0] * Aup[m].mean():.3f} DN/s per drz px (n {ok.sum()})')
