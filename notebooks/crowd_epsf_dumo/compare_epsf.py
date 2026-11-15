"""Compare CrowdPhot ePSFs built on data vs data+dumo (4 runs of slurm/crowd_epsf_dumo_1006.sbatch).
Usage: python -I compare_epsf.py EXPERIMENT_DIR OUT_PNG"""
import sys, glob, numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from astropy.io import fits
root, out = sys.argv[1], sys.argv[2]
runs = {}
for mode in ('base', 'deep'):
    for img in ('data', 'dumo'):
        f = glob.glob(f'{root}/{img}_{mode}/*/exposures/*/*_sca01_epsf.fits')
        if f:
            with fits.open(f[0]) as h:
                a = np.array(h[0].data, float); hd = h[0].header
            runs[(img, mode)] = (a / a.sum(), hd)
def radial(a, os_):
    n = a.shape[0]; c = (n - 1) / 2; y, x = np.indices(a.shape)
    r = np.hypot(x - c, y - c) / os_
    o = np.argsort(r.ravel()); cs = np.cumsum(a.ravel()[o]); return r.ravel()[o], cs
fig, ax = plt.subplots(2, 3, figsize=(15, 9))
for j, mode in enumerate(('base', 'deep')):
    for i, img in enumerate(('data', 'dumo')):
        if (img, mode) in runs:
            a, hd = runs[(img, mode)]
            ax[j, i].imshow(np.log10(np.clip(a, a.max() * 1e-5, None)), origin='lower')
            ax[j, i].set_title(f'{img} {mode}: N={hd.get("NSTARS")} FWHM={hd.get("FWHM", float("nan"))}', fontsize=9)
    if ('data', mode) in runs and ('dumo', mode) in runs:
        d = runs[('dumo', mode)][0] - runs[('data', mode)][0]
        v = np.abs(d).max(); im = ax[j, 2].imshow(d, origin='lower', cmap='RdBu', vmin=-v, vmax=v)
        ax[j, 2].set_title(f'dumo - data ({mode}), normalised'); plt.colorbar(im, ax=ax[j, 2])
fig.tight_layout(); fig.savefig(out, dpi=110)
fig2, a2 = plt.subplots(figsize=(7, 5))
for (img, mode), (a, hd) in runs.items():
    os_ = hd.get('OVERSAMP', 4); r, cs = radial(a, os_)
    a2.plot(r, cs, ls='-' if img == 'data' else '--', label=f'{img} {mode} (N={hd.get("NSTARS")})')
a2.set_xlim(0, 6); a2.set_xlabel('radius (px)'); a2.set_ylabel('encircled energy'); a2.legend(); a2.grid(alpha=.3)
fig2.savefig(out.replace('.png', '_ee.png'), dpi=110)
for (img, mode), (a, hd) in runs.items():
    print(img, mode, {k: hd.get(k) for k in ('NSTARS', 'FWHM', 'EE50', 'EE80', 'EPSFSRC')})
