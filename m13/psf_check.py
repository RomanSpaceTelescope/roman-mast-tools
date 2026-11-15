import os; os.environ['M13_ITER'] = '0'
src = open('/home/mrizzo/m13_work/psf_step2.py').read().split('ITER = int')[0]
exec(src)
corr = np.load(OUT / 'psf_corr_iter2.npy')
A = local_model(0); print('model sum (UP^2 units)', A.sum() / UP**2, 'corr sum', corr.sum() / UP**2,
                          'corr peak / model peak', (corr.max() / A.max()).round(3), (corr.min() / A.max()).round(3))
out = {}
for name, c in (('nominal', None), ('corrected', corr)):
    t, dx, dy, v = fit_all(c)
    g = t[t['flags'] == 0]
    stk = binned_statistic_2d(dy, dx, v, 'median', bins=[np.arange(-12.5, 13)] * 2).statistic
    out[name] = (g, stk)
    xn = (g['x_drz'] + .5) / 4 - .5; yn = (g['y_drz'] + .5) / 4 - .5
    for q, s in (('x<2048,y<2048', (xn < 2048) & (yn < 2048)), ('x>2048,y<2048', (xn > 2048) & (yn < 2048)),
                 ('x<2048,y>2048', (xn < 2048) & (yn > 2048)), ('x>2048,y>2048', (xn > 2048) & (yn > 2048))):
        print(f'{name:9s} {q}: n={s.sum()}, core resid {np.median(g["core_resid"][s]):.4f}')
fig, ax = plt.subplots(1, 3, figsize=(15, 4.5))
lim = np.nanmax(np.abs(out['nominal'][1]))
for a, (n, (g, s)) in zip(ax, out.items()):
    im = a.imshow(s, origin='lower', cmap='RdBu_r', vmin=-lim, vmax=lim, extent=(-12.5, 12.5, -12.5, 12.5))
    a.set_title(f'stacked resid/flux per drz px, {n} (median core {np.median(g["core_resid"]):.3f})')
    plt.colorbar(im, ax=a)
im = ax[2].imshow(corr, origin='lower', cmap='RdBu_r', extent=(-20, 20, -20, 20)); ax[2].set_title('correction (fine grid)')
plt.colorbar(im, ax=ax[2]); fig.savefig(OUT / 'psf_check.png', dpi=80)
gn, gc = out['nominal'][0], out['corrected'][0]
from astropy.table import join
j = join(gn['k', 'flux'], gc['k', 'flux'], keys='k')
print('flux corrected/nominal median', np.median(j['flux_2'] / j['flux_1']).round(4))
