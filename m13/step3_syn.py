exec(open('step3.py').read().split('# %% synthetic')[0])
rng = np.random.default_rng(1); n = 400
syn = np.zeros((1024, 1024)); psf = ImagePSF(A, oversampling=UP)
tx, ty = rng.uniform(40, 984, n), rng.uniform(40, 984, n); tf = 10 ** rng.uniform(4, 6, n)
yy, xx = np.mgrid[:1024, :1024]
for x, y, f in zip(tx, ty, tf):
    i, j = int(y), int(x); s = np.s_[max(i - 40, 0):i + 41, max(j - 40, 0):j + 41]
    syn[s] += psf.evaluate(xx[s], yy[s], flux=f, x_0=x, y_0=y)
syn += 50 + rng.normal(0, 2.0, syn.shape); serr = np.full(syn.shape, 2.0)
for tag, kw in (('fr8', {}), ('fr16', dict(fit_rad=16.0)), ('fr8_kr24', dict(kernel_rad=24)),
                ('fr8_bkg400', dict(bkg_box_size=400))):
    cat, run = rcp.run_psf_job(syn, serr, np.zeros(syn.shape, np.uint8), A, UP, fit={**FIT, **kw},
                               jobdir=WORK / f'syn_{tag}', write_residual=True)
    d, k = cKDTree(np.c_[tx, ty]).query(np.c_[cat['x'], cat['y']])
    res = np.fromfile(WORK / f'syn_{tag}' / 'residual.f32', np.float32).reshape(syn.shape)
    print(f'{tag}: {len(cat)} found, spurious {(d > 0.5).sum()}, t_fit {run["t_fit"]:.0f}s, '
          f'residual MAD {np.median(np.abs(res - np.median(res))):.3f} (noise MAD {2 * 0.6745:.3f}), median {np.median(res):.3f}', flush=True)
