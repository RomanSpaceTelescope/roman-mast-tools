"""Per-star alpha - 1 from the residual stamps (dump_star_stamps.py), shown as CRNL (% per 4.4 dex)
vs lamp-off flux, per LED level, one panel per SCA at its WFI position. A power law (one alpha) is a flat
line at the SCA's value; trends with flux or differences between levels are not a power law.

Per star i (3-px aperture, local annulus offset removed from both):
    (alpha - 1)_i = sum_ap [R - (k - 1) P] / sum_ap dDelta/dalpha,    R = on - off_other - P
with dDelta/dalpha = [delta_model(S, true_pedestal(P, sky, 1 + eps, k), 1 + eps) - k P] / eps, S = T + sky
(roman_lolo_fit's own model; P = the level's median pedestal, k = that level's joint star-mode k).
Binned: median over stars, error 1.2533 * 1.4826 * MAD / sqrt(n).
usage: python scripts/lolo34/alpha_per_star_focal_plane.py STAMPS_DIR RUN_DIR SUB OUT_PNG TITLE [YMAX]
SUB = '' (data) or 'dumo/'."""
import glob, json, os, re, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, os.getcwd())
import roman_lolo_fit as L
from roman_phot import _WFI_SCA_LAYOUT as LAY
sd, run, sub, out, title = sys.argv[1:6]
YM = float(sys.argv[6]) if len(sys.argv) > 6 else 5.0
c44 = lambda a1: 100 * (10 ** (4.4 * a1) - 1)
fit = {}
for f in glob.glob(f'{run}/*f106/sca_*/{sub}fit.json'):
    d = json.load(open(f)); j = d['joint']['star']
    fit[d['sca']] = (j['alpha'], 1013 * j['alpha_err'], {lv['counts']: k for lv, k in zip(d['levels'], j['k'])})
n0 = 7; yy, xx = np.mgrid[-n0:n0 + 1, -n0:n0 + 1]; rr = np.hypot(yy, xx)
ap, ann = rr <= 3, rr >= n0 - 2
E = np.geomspace(8, 4000, 13); XC = np.sqrt(E[:-1] * E[1:])
COL = {300: '#1b9e77', 600: '#7570b3', 1200: '#e7298a'}
eps = 1e-3
rows = []
for f in sorted(glob.glob(f'{sd}/*.npz')):
    sca, c = map(int, re.search(r'sca(\d+)_c(\d+)', f).groups())
    z = np.load(f); R, T = z['R'].astype(np.float64), z['T'].astype(np.float64)
    Pm, sky = float(z['P_med']), float(z['sky']); k = fit[sca][2][c]
    S = T + sky; Ps = np.full_like(S, Pm)
    B = (L.delta_model(S, L.true_pedestal(Ps, sky, 1 + eps, k), 1 + eps) - k * Ps) / eps
    Rk = R - (k - 1) * Pm
    Rk -= np.nanmedian(Rk[:, ann], 1)[:, None, None]; B -= np.median(B[:, ann], 1)[:, None, None]
    num, den = np.nansum(Rk[:, ap], 1), B[:, ap].sum(1)
    F = T[:, ap].sum(1)
    a1 = num / den
    for b in range(len(XC)):
        q = (F >= E[b]) & (F < E[b + 1]) & np.isfinite(a1)
        if q.sum() < 15: continue
        v = a1[q]; md = np.median(v); e = 1.2533 * 1.4826 * np.median(np.abs(v - md)) / np.sqrt(q.sum())
        rows.append(dict(sca=sca, counts=c, flux=XC[b], n=int(q.sum()), crnl=c44(md),
                         err=100 * np.log(10) * 4.4 * e))
D = pd.DataFrame(rows); D.to_csv(out.replace('.png', '.csv'), index=False)
xs = np.array([-LAY[s][0] for s in LAY]); ys = np.array([LAY[s][1] for s in LAY])
W, H = 44.0, 49.0
x0, x1 = xs.min() - W / 2, xs.max() + W / 2; y0, y1 = ys.min() - H / 2, ys.max() + H / 2
fig = plt.figure(figsize=(22, 13)); Lf, Bf, Wf, Hf = 0.05, 0.06, 0.9, 0.80
for sca in range(1, 19):
    cx, cy = -LAY[sca][0], LAY[sca][1]
    fx = Lf + Wf * ((cx - W / 2 - x0) / (x1 - x0)); fy = Bf + Hf * ((cy - H / 2 - y0) / (y1 - y0))
    pw, ph = Wf * W / (x1 - x0), Hf * H / (y1 - y0)
    ax = fig.add_axes([fx + 0.10 * pw, fy + 0.10 * ph, 0.84 * pw, 0.68 * ph])
    a, ae, _ = fit[sca]; v = c44(a - 1)
    for c, col in COL.items():
        q = D[(D.sca == sca) & (D.counts == c)]
        ax.errorbar(q.flux, q.crnl, q.err, fmt='o-', ms=3, lw=.8, color=col, elinewidth=.8, capsize=0)
    ax.axhline(0, color='k', lw=.9); ax.axhline(v, color='k', ls='--', lw=1.1)
    ax.set(xscale='log', xlim=(7, 5000), ylim=(-YM, YM)); ax.grid(alpha=.3); ax.tick_params(labelsize=7)
    bottom = sca in (3, 6, 9, 12, 15, 18)
    if not bottom: ax.tick_params(labelbottom=False)
    else: ax.set_xlabel('star flux (DN/s)', fontsize=8)
    if sca in (16, 17, 18): ax.set_ylabel('CRNL (% / 4.4 dex)', fontsize=8)
    ax.set_title(f'SCA {sca:02d}:  {v:+.2f} ± {ae:.2f}', fontsize=9.5, pad=3,
                 color='#b2182b' if v > 2 * ae else ('#2166ac' if v < -2 * ae else 'k'))
hs = [plt.Line2D([], [], marker='o', ls='-', color=col, label=f'LED {c}') for c, col in COL.items()]
hs += [plt.Line2D([], [], color='k', lw=.9, label='α = 1 (no CRNL)'),
       plt.Line2D([], [], color='k', ls='--', lw=1.1, label='joint fit of the SCA (a power law is flat at this value)'),
       plt.Line2D([], [], marker='o', ls='', color='0.4', label='points: median per-star α − 1 in the flux bin')]
fig.legend(handles=hs, loc='upper center', bbox_to_anchor=(0.5, 0.93), ncol=6, fontsize=9, frameon=False)
fig.suptitle('Star-mode CRNL measured star by star (α − 1 from each star\'s aperture excess ÷ ∂Δ/∂α of that star), '
             'over the WFI focal plane (+X left, +Y up)\n' + title, fontsize=11, y=0.995)
fig.savefig(out, dpi=100); print('wrote', out)
