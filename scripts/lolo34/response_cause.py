"""What changes the point-source response between LOLO visits? (pass 27, F106)
(1) Guiding: FAC attitude errors (WFIF_FAC_EPSILON/DELTA/ZETA) over each exposure: NEA (std) and mean.
(2) Focal plane: per-SCA width_change, bright-star flux change (F >= 300 DN/s bins) and shift per level,
    mapped on the WFI layout; width fitted as  w = c0 + cx*X + cy*Y + cr*(X^2+Y^2)  (X,Y focal-plane
    positions): jitter -> c0 only; focus / tilt -> cx, cy, cr.
usage: python response_cause.py RUN OUTDIR [dumo|data] [SET_GLOB (default *f106; pass 34: *6034*f106_p*)]
Several sets (pass 34 pointings) are averaged per SCA and level; per_sca_response.csv keeps every set."""
import json, glob, sys, os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import matplotlib.patches as mp
from matplotlib.colors import TwoSlopeNorm
sys.path.insert(0, '.')
from roman_phot import _WFI_SCA_LAYOUT
import roman_nea
run, out = sys.argv[1:3]; sub = 'dumo/' if (sys.argv[3:] or ['dumo'])[0] == 'dumo' else ''
os.makedirs(out, exist_ok=True)
setglob = sys.argv[4] if len(sys.argv) > 4 else '*f106'
label = {0: 'off'}
FITS = sorted(glob.glob(f'{run}/{setglob}/sca_*/{sub}fit.json'))
VIS = set()
for f in FITS:
    d = json.load(open(f)); VIS.add(d['off_visit']); VIS.update(l['on_visit'] for l in d['levels'])

# ---------------- (1) guiding
inv = pd.read_csv(f'{run}/lolo_files.csv')
inv = inv[(inv.sca == 1) & (inv['filter'] == 'F106') & inv.visit_id.astype(str).str.zfill(19).isin(VIS)].copy()
inv['t0'] = pd.to_datetime(inv.start); inv['t1'] = inv.t0 + pd.to_timedelta(inv.exptime, unit='s')
inv = inv.sort_values('t0')
S = roman_nea.query_fac(inv.t0.min() - pd.Timedelta(minutes=2), inv.t1.max() + pd.Timedelta(minutes=2))
print('FAC samples', len(S))
S.to_csv(f'{out}/fac_samples.csv')
rows = []
for _, r in inv.iterrows():
    k = (S.index >= r.t0) & (S.index <= r.t1); s = S[k]
    rec = {'visit': r.visit_id, 'exp': r.exposure, 'level': label.get(int(r.counts), f'LED {int(r.counts)}'), 'pointing': r.pointing,
           'start': r.start, 'n': len(s)}
    for a in ('epsilon', 'delta', 'zeta'):
        v = s[f'{a}_mas'].dropna()
        rec[f'nea_{a}'] = v.std(); rec[f'mean_{a}'] = v.mean()
    rows.append(rec)
G = pd.DataFrame(rows); G.to_csv(f'{out}/nea_per_exposure.csv', index=False); print(G.round(2).to_string())
fig, axs = plt.subplots(3, 1, figsize=(13, 9), sharex=True)
for ax, a in zip(axs, ('epsilon', 'delta', 'zeta')):
    ax.plot(S.index, S[f'{a}_mas'], lw=.4, c='0.3')
    for _, r in inv.iterrows():
        ax.axvspan(r.t0, r.t1, color={0: '#999', 60: '#ccb', 300: '#4c72b0', 600: '#dd8452', 1200: '#55a868', 3000: '#8172b2'}.get(int(r.counts), '#c44'), alpha=.25)
    g = G.set_index('start')
    ax.set_ylabel(f'{a} (mas)')
    for _, r in G.iterrows():
        ax.text(pd.to_datetime(r.start), ax.get_ylim()[1] * .85, f"{r.level}\nσ={r[f'nea_{a}']:.1f}", fontsize=7)
axs[0].set_title('FAC attitude error during pass 27 (shaded: exposures; grey=off, blue=300, orange=600, green=1200)')
fig.tight_layout(); fig.savefig(f'{out}/fac_timeline.png', dpi=120); plt.close(fig)

# ---------------- (2) focal plane
R = []
for f in FITS:
    d = json.load(open(f))
    for l in d['levels']:
        br = [b for b in l.get('star_residuals', []) if b['flux_med'] >= 300]
        w = np.array([1 / b['flux_change_err'] ** 2 for b in br])
        fc = float(np.sum(w * [b['flux_change'] for b in br]) / w.sum()) if br else np.nan
        R.append({'set': d['set'], 'sca': d['sca'], 'counts': l['counts'], 'width': l['width_change'], 'width_err': l['width_change_err'],
                  'shift_x': l['shift_x'], 'shift_y': l['shift_y'], 'flux_bright': 100 * fc,
                  'X': _WFI_SCA_LAYOUT[d['sca']][0], 'Y': _WFI_SCA_LAYOUT[d['sca']][1]})
P = pd.DataFrame(R); P.to_csv(f'{out}/per_sca_response.csv', index=False)
P = P.groupby(['sca', 'counts'], as_index=False).mean(numeric_only=True)  # average pointings
P['width_err'] = P['width_err'] / np.sqrt(len(set(d['set'] for d in map(lambda f: json.load(open(f)), FITS))))
LV = sorted(P.counts.unique())
fits = {}
for c in LV:
    q = P[P.counts == c]; X = (q.X - P.X.mean()) / 100; Y = (q.Y - P.Y.mean()) / 100
    A = np.c_[np.ones(len(q)), X, Y, X ** 2 + Y ** 2]; wt = 1 / q.width_err.values
    p, *_ = np.linalg.lstsq(A * wt[:, None], q.width.values * wt, rcond=None)
    res = q.width.values - A @ p; tot = q.width.values - q.width.mean()
    chi_c = np.sum((tot * wt) ** 2); chi_f = np.sum((res * wt) ** 2)
    fits[int(c)] = {'c0': p[0], 'cx': p[1], 'cy': p[2], 'cr': p[3], 'rms_raw': float(np.std(q.width)),
                    'rms_after': float(np.std(res)), 'typ_err': float(np.median(q.width_err)),
                    'chi2_const': float(chi_c), 'chi2_tilt_radial': float(chi_f), 'dof': len(q) - 4,
                    'r_width_vs_flux': float(np.corrcoef(q.width, q.flux_bright)[0, 1])}
json.dump(fits, open(f'{out}/width_focal_plane_fit.json', 'w'), indent=1)
print(json.dumps(fits, indent=1))
quant = [('width', 'PSF width change', 0.008), ('flux_bright', 'bright-star flux change (%)', 0.5), ('shift_x', 'shift x (px)', 0.01)]
fig, axs = plt.subplots(len(quant), len(LV), figsize=(5.2 * len(LV), 4.3 * len(quant)))
for i, (col, name, vm) in enumerate(quant):
    for j, c in enumerate(LV):
        ax = axs[i, j]; q = P[P.counts == c].set_index('sca'); norm = TwoSlopeNorm(0, -vm, vm)
        for sca, (cx, cy, _) in _WFI_SCA_LAYOUT.items():
            v = q.loc[sca, col]
            ax.add_patch(mp.Rectangle((cx - 20, cy - 20), 40, 40, fc=plt.cm.RdBu_r(norm(v)), ec='k', lw=.5))
            ax.text(cx, cy + 6, f'{sca:02d}', ha='center', fontsize=7); ax.text(cx, cy - 8, f'{v:+.3g}', ha='center', fontsize=8)
        xs = [p[0] for p in _WFI_SCA_LAYOUT.values()]; ys = [p[1] for p in _WFI_SCA_LAYOUT.values()]
        ax.set_xlim(max(xs) + 30, min(xs) - 30); ax.set_ylim(min(ys) - 30, max(ys) + 30); ax.set_aspect('equal')
        ax.set_xticks([]); ax.set_yticks([])
        t = f'LED {c}: {name}\nmedian {q[col].median():+.3g}, SCA rms {q[col].std():.2g}'
        if col == 'width':
            ft = fits[int(c)]; t += f"\ntilt+radial: rms {ft['rms_raw']:.4f}→{ft['rms_after']:.4f} (err {ft['typ_err']:.4f})"
        ax.set_title(t, fontsize=9)
fig.suptitle('Point-source response change vs lamp-off, per SCA (pass 27 F106, dumo)'); fig.tight_layout()
fig.savefig(f'{out}/response_focal_plane.png', dpi=120); plt.close(fig)
# width vs bright flux
fig, ax = plt.subplots(figsize=(6.5, 5))
for c, col in zip(LV, ['#4c72b0', '#dd8452', '#55a868', '#8172b2']):
    q = P[P.counts == c]; ax.errorbar(q.width, q.flux_bright, xerr=q.width_err, fmt='o', c=col, label=f"LED {c} (r = {fits[int(c)]['r_width_vs_flux']:+.2f})")
ax.axhline(0, c='k', lw=.5); ax.axvline(0, c='k', lw=.5); ax.legend()
ax.set_xlabel('PSF width change vs lamp-off'); ax.set_ylabel('bright-star (F ≥ 300) aperture flux change, %')
ax.set_title('one point per SCA and level'); fig.tight_layout(); fig.savefig(f'{out}/width_vs_flux.png', dpi=120)
