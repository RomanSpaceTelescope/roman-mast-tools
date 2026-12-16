"""Pro composite vs our per-filter HiPS around one position: RGB of the pro image, each of our
filters (asinh, shared sky-relative scale), and the pro luminance radial profile vs ours.
usage: star_cut.py RA DEC FOV_ARCMIN NPX ORDER OUT.png   (HM_CFG selects the program)"""
import sys, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, 'scripts/hips_match'); import common as C
ra0, de0, fov, npx = map(float, sys.argv[1:5]); o = int(sys.argv[5]); out = sys.argv[6]
r, d, w = C.tan_grid(ra0, de0, fov / 60, int(npx))
rd = {'pro': lambda o, n: C.read_pro(o, n)}; rd.update({f: (lambda o, n, f=f: C.read_ours(f, o, n)) for f in C.OURS})
S = C.sample(r, d, o, rd)
plt.rcParams['font.family'] = 'serif'; fs = list(C.OURS)
fig, ax = plt.subplots(2, len(fs) + 1, figsize=(4.2 * (len(fs) + 1), 8.6))
ax[0, 0].imshow(np.clip(S['pro'][..., :3] / 255, 0, 1), origin='lower'); ax[0, 0].set_title('professional composite')
yy, xx = np.mgrid[0:int(npx), 0:int(npx)]; rr = np.hypot(xx - npx / 2, yy - npx / 2) * fov * 60 / npx   # arcsec
Lp = S['pro'][..., :3].mean(-1); ax[1, 0].set_title('radial median profiles (normalised at 20″)')
def prof(im):
    b = np.arange(0, rr.max(), 1.0); m = [np.nanmedian(im[(rr >= a) & (rr < a + 1)]) for a in b]; return b + .5, np.array(m)
x, m = prof(Lp); ax[1, 0].semilogy(x, m / np.interp(20, x, m), 'k', lw=2, label='pro luminance')
for k, f in enumerate(fs):
    im = S[f]; sky = np.nanmedian(im); rms = 1.4826 * np.nanmedian(np.abs(im - sky))
    a = ax[0, k + 1]; a.imshow(np.arcsinh((im - sky) / (3 * rms)), origin='lower', cmap='gray', vmin=0, vmax=8); a.set_title(f'ours {f} (asinh)')
    x, m = prof(im - sky); ax[1, 0].semilogy(x, m / np.interp(20, x, m), label=f)
    a = ax[1, k + 1]; z = np.where(im > 0.98 * np.nanmax(im), 1.0, np.nan)
    a.imshow(np.arcsinh((im - sky) / (3 * rms)), origin='lower', cmap='magma', vmin=4, vmax=12); a.set_title(f'{f} core (high stretch)')
ax[1, 0].legend(fontsize=8); ax[1, 0].set_xlabel('radius (″)'); ax[1, 0].set_ylim(1e-2, 1e3)
for a in ax.flat[1:]: a.set_xticks([]); a.set_yticks([])
ax[0, 0].set_xticks([]); ax[0, 0].set_yticks([])
fig.suptitle(f'RA {ra0:.5f} Dec {de0:.5f}, {fov:.0f}′ field, HiPS order {o}, north up'); fig.tight_layout(); fig.savefig(out, dpi=80); print(out)
