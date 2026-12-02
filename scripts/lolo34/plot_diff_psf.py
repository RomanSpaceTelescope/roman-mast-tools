"""Median lamp-on − lamp-off − pedestal residual PSF per lamp-off flux bin, all 18 SCAs stacked,
in % of the pedestal, pointing dipole removed by 8-fold symmetrisation (4 rotations x flip).
Next to each: the CRNL model at that SCA's joint star-mode alpha, treated the same way.
usage: python scripts/lolo34/plot_diff_psf.py STAMPS_DIR FIT_RUN OUT_PNG"""
import glob, json, re, sys
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, '.')
import roman_lolo_fit as L
sd, run, out = sys.argv[1:4]
alpha = {}
for f in glob.glob(f'{run}/*f106/sca_*/fit.json'):
    d = json.load(open(f)); alpha[d['sca']] = (d['joint']['star']['alpha'],
                                               {lv['counts']: k for lv, k in zip(d['levels'], d['joint']['star']['k'])})
n0 = 7; yy, xx = np.mgrid[-n0:n0 + 1, -n0:n0 + 1]; rr = np.hypot(yy, xx)
ann, ap = (rr >= n0 - 2), rr <= 3
edges = np.array([3, 10, 30, 100, 300, 1000, 3000.])
def sym(a):
    s = [np.rot90(a, k) for k in range(4)]; s += [np.fliplr(x) for x in s]; return np.mean(s, 0)
levels = (300, 600, 1200); data = {c: [[] for _ in edges[:-1]] for c in levels}
model = {c: [[] for _ in edges[:-1]] for c in levels}
for f in sorted(glob.glob(f'{sd}/*.npz')):
    sca, c = map(int, re.search(r'sca(\d+)_c(\d+)', f).groups())
    z = np.load(f); R, T, Pm, sky = z['R'], z['T'], float(z['P_med']), float(z['sky'])
    a, ks = alpha[sca]; k = ks[c]
    F = T[:, ap].sum(1)
    Rc = (R - np.nanmedian(R[:, ann], 1)[:, None, None]) / (k * Pm) * 100
    S = T + sky; Ps = np.full_like(S, Pm)
    M = L.delta_model(S, L.true_pedestal(Ps, sky, a, k), a) - k * Ps
    Mc = (M - np.median(M[:, ann], 1)[:, None, None]) / (k * Pm) * 100
    b = np.digitize(F, edges) - 1
    for i in range(len(edges) - 1):
        m = b == i
        if m.any(): data[c][i].append(Rc[m]); model[c][i].append(Mc[m])
nb = len(edges) - 1
fig, ax = plt.subplots(2 * len(levels), nb + 1, figsize=(2.3 * (nb + 1) + 1.5, 2.2 * 2 * len(levels)))
vlim = 0.15
for li, c in enumerate(levels):
    for i in range(nb):
        for row, src, lab in ((2 * li, data, 'data'), (2 * li + 1, model, 'CRNL model')):
            a_ = ax[row, i]
            if not src[c][i]:
                a_.axis('off'); continue
            st = np.concatenate(src[c][i]); img = sym(np.nanmedian(st, 0))
            im = a_.imshow(img, cmap='RdBu_r', vmin=-vlim, vmax=vlim, origin='lower')
            a_.set_xticks([]); a_.set_yticks([])
            if row == 0: a_.set_title(f'{edges[i]:g}–{edges[i + 1]:g} DN/s', fontsize=9)
            a_.text(0.03, 0.04, f'n={len(st)}\nap {img[ap].sum():+.2f}', transform=a_.transAxes, fontsize=6.5)
            if i == 0: a_.set_ylabel(f'LED {c}\n{lab}', fontsize=9)
            ar = ax[row, nb]
            prof = [img[np.round(rr) == j].mean() for j in range(n0 + 1)]
            ar.plot(range(n0 + 1), prof, '-o', ms=2.5, color=plt.cm.viridis(i / (nb - 1)),
                    label=f'{edges[i]:g}–{edges[i + 1]:g}' if row == 0 else None)
    for row in (2 * li, 2 * li + 1):
        ax[row, nb].axhline(0, c='k', lw=.5); ax[row, nb].set_xlim(-.3, 5); ax[row, nb].set_ylim(-.12, .3)
        ax[row, nb].tick_params(labelsize=7)
ax[0, nb].set_title('radial profile (% of P)', fontsize=9); ax[0, nb].legend(fontsize=6, title='DN/s', title_fontsize=6)
ax[-1, nb].set_xlabel('radius (px)', fontsize=8)
cb = fig.colorbar(im, ax=ax[:, :nb], shrink=.5, pad=.01); cb.set_label('residual per pixel (% of the local pedestal)')
fig.suptitle('Pass 27 F106, 18 SCAs stacked: median (lamp-on − lamp-off − pedestal) around stars, by lamp-off flux\n'
             'symmetrised (pointing dipole removed); "ap" = sum over r ≤ 3 px', fontsize=11)
fig.savefig(out, dpi=130, bbox_inches='tight'); print(out)
