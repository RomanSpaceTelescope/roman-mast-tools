"""Joint A+B wavelength calibration per SCA: one λ scale for both features.

Per SCA: k_B = q · k_A, with q from the band edges (least squares r_B = q r_A
over the blue and red half-level edges), so both features have the same edges
in λ; then k_A from the absorption lines of A and B together (template ×
SCA throughput, blurred to each feature's trace σ, × a cubic per feature,
window 0.818-0.968 µm, r = kλ; the window is cut in r
with the fitted k, iterated, so every SCA covers the same λ range). Bootstrap over traces (edges, q and k
together). Writes one figure with every SCA, and the final table.

usage: python wavecal_joint.py SPEC_DIR TEMPLATE OUT_DIR [--drop LABELS] [--fov FOV_CSV] [--edge-baseline local]
"""
import os, glob, json, argparse, warnings
import numpy as np, pandas as pd
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import least_squares
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import roman_psf_grating as g
from roman_ice import throughput

warnings.simplefilter('ignore')
ap = argparse.ArgumentParser()
ap.add_argument('spec_dir'); ap.add_argument('template'); ap.add_argument('out_dir')
ap.add_argument('--filter', default='F087')
ap.add_argument('--win', default='0.818,0.968')
ap.add_argument('--poly', type=int, default=3)
ap.add_argument('--power', type=float, default=-2.0)
ap.add_argument('--n-boot', type=int, default=100)
ap.add_argument('--reuse-errors', default=None, metavar='CSV',
                help='no bootstrap: take the error columns from this earlier wavecal_joint CSV (same inputs; to redraw)')
ap.add_argument('--drop', default='')
ap.add_argument('--edge-baseline', default='zero', choices=('zero', 'local', 'step'),
                help="edges: half the in-band median (zero), half-way to the level just outside each edge (local), or an erf step fitted on a sloped inside line (step)")
ap.add_argument('--fov', default=None, help='grating_fov CSV (angles, V2/V3) to join')
a = ap.parse_args()
ERR_COLS = ('k_A_err', 'k_A_err_std', 'n_boot', 'k_B_err', 'kB_over_kA_err', 'lam_blue_err', 'lam_red_err',
            'r_blue_A_err', 'r_red_A_err', 'r_blue_B_err', 'r_red_B_err')
old_err = pd.read_csv(a.reuse_errors).set_index('sca') if a.reuse_errors else None
os.makedirs(a.out_dir, exist_ok=True)
F = a.filter
t = np.loadtxt(a.template, comments='#', usecols=(0, 1))
t = t[np.isfinite(t[:, 1]) & (t[:, 1] > 0)]
STEP = 0.0002
w0, w1 = (float(v) for v in a.win.split(','))
LINES = {'Ca II 8498': 0.8498, 'Ca II 8542': 0.8542, 'Ca II 8662': 0.8662, 'Na I 8190': 0.8190,
         'Mg I 8807': 0.8807}            # air; plotted at vacuum (+0.00023)
_cache = {}


def fine_model(sca, sigma_um):
    key = (sca, round(sigma_um, 7))
    if key not in _cache:
        lt, tt = throughput(F, sca)
        lam = np.arange(t[0, 0], min(t[-1, 0], 1.1), STEP)
        m = np.interp(lam, t[:, 0], t[:, 1]) * lam ** (1 + a.power) * np.interp(lam, lt, tt, left=0, right=0)
        _cache[key] = (lam, gaussian_filter1d(m, sigma_um / STEP))
    return _cache[key]


def model_fit(k, r, d, e, sca, sig):
    lam, m = fine_model(sca, sig / k)
    mod = np.interp(r / k, lam, m)
    x = (r - r.mean()) / (np.ptp(r) / 2)
    A = np.array([mod * x ** i for i in range(a.poly + 1)]).T
    c, *_ = np.linalg.lstsq(A / e[:, None], d / e, rcond=None)
    return A @ c


def combine(tr, win):
    sc = np.nanmedian(tr[:, win], axis=1)
    x = tr / sc[:, None]
    med = np.nanmedian(x, axis=0)
    n = np.isfinite(x).sum(0)
    err = 1.25 * 1.4826 * np.nanmedian(np.abs(x - med), axis=0) / np.sqrt(np.maximum(n, 1))
    return med, err, n


def measure(z, pick, r, k0, sig, sca, n_iter=3):
    """edges, q and joint k_A; the λ window is re-cut in r with the fitted k until it stops moving."""
    m = measure_once(z, pick, r, k0, sig, sca)
    for _ in range(n_iter - 1):
        k1 = {'A': m['kA'], 'B': m['q'] * m['kA']}
        if all(abs(k1[f] - k0[f]) < 0.01 for f in 'AB'):
            break
        k0 = k1
        m = measure_once(z, pick, r, k0, sig, sca)
    return m


def measure_once(z, pick, r, k0, sig, sca):
    """edges, q and joint k_A for one set of traces, window [w0, w1] cut in r with k0."""
    spec, edges = {}, {}
    for f in 'AB':
        tr = pick[f]
        win = (r >= k0[f] * w0) & (r <= k0[f] * w1)
        med, err, n = combine(tr, win)
        ok = win & np.isfinite(med) & (err > 0) & (n >= max(3, tr.shape[0] // 2))
        spec[f] = (r[ok], med[ok], err[ok])
        prof = np.nanmedian(tr / np.nanmedian(tr[:, win], axis=1)[:, None], axis=0)
        edges[f] = g.edges(r, prof, F, k0[f], baseline=a.edge_baseline)
    (bA, rA), (bB, rB) = edges['A'], edges['B']
    q = (bA * bB + rA * rB) / (bA ** 2 + rA ** 2)

    def res(p):
        kA = p[0]
        out = []
        for f, kf in (('A', kA), ('B', q * kA)):
            rw, dw, ew = spec[f]
            out.append((dw - model_fit(kf, rw, dw, ew, sca, sig[f])) / ew)
        return np.concatenate(out)
    grid = np.linspace(k0['A'] * 0.94, k0['A'] * 1.06, 121)
    c2 = [np.sum(res([kk]) ** 2) for kk in grid]
    s = least_squares(res, [grid[int(np.argmin(c2))]], diff_step=1e-5)
    return {'kA': float(s.x[0]), 'q': float(q), 'edges': edges, 'spec': spec,
            'chi2r': float(np.sum(s.fun ** 2) / (s.fun.size - 1 - 2 * (a.poly + 1)))}


def smooth_lam(lam, y, fwhm_um=0.02):
    """Gaussian smoothing with one width in λ for both features (point spacing is 1/k)."""
    o = np.argsort(lam)
    s = np.empty_like(y)
    s[o] = np.array([np.average(y[o], weights=np.exp(-0.5 * ((lam[o] - l) / (fwhm_um / 2.355)) ** 2)) for l in lam[o]])
    return s


fov = pd.read_csv(a.fov) if a.fov else None
rows, plots = [], []
for fj in sorted(glob.glob(os.path.join(a.spec_dir, f'grating_spec_{F}_sca*_fit.json'))):
    fit = json.load(open(fj))
    sca = int(fit['sca'])
    z = np.load(fj.replace('_fit.json', '_traces.npz'))
    r = z['r'].astype(float)
    okl = np.array([not any(dd and dd in lb for dd in a.drop.split(',')) for lb in z['labels']])
    tr = {f: np.concatenate([z[x][okl] for x in ('A1', 'A2', 'B1', 'B2') if x.startswith(f)]) for f in 'AB'}
    k0 = {f: float(fit['features'][f]['k']) for f in 'AB'}
    sig = {f: float(np.mean([fit['arms'][x]['sigma_px'] for x in fit['arms'] if x.startswith(f)])) for f in 'AB'}
    best = measure(z, tr, r, k0, sig, sca)
    rng = np.random.default_rng(sca)
    boot = []
    for _ in range(0 if old_err is not None else a.n_boot):
        pk = {f: tr[f][rng.integers(0, tr[f].shape[0], tr[f].shape[0])] for f in 'AB'}
        try:
            m = measure(z, pk, r, k0, sig, sca)
            boot.append([m['kA'], m['q'] * m['kA'], m['q'], *m['edges']['A'], *m['edges']['B']])
        except Exception:
            pass
    boot = np.array(boot, float).reshape(-1, 7)
    if len(boot):
        np.save(os.path.join(a.out_dir, f'wavecal_joint_{F}_boot_sca{sca:02d}.npy'), boot)
    sd = 1.4826 * np.nanmedian(np.abs(boot - np.nanmedian(boot, axis=0)), axis=0)   # robust: a few draws find a neighbouring minimum
    sd_std = np.nanstd(boot, axis=0)
    kA, q = best['kA'], best['q']
    kB = q * kA
    (bA, rA), (bB, rB) = best['edges']['A'], best['edges']['B']
    lb = np.array([bA / kA, bB / kB]); lr = np.array([rA / kA, rB / kB])
    lb_boot = np.c_[boot[:, 3] / boot[:, 0], boot[:, 5] / boot[:, 1]].mean(1)
    lr_boot = np.c_[boot[:, 4] / boot[:, 0], boot[:, 6] / boot[:, 1]].mean(1)
    lt, tt = throughput(F, sca)
    hm = np.flatnonzero(tt >= 0.5 * tt.max())
    row = {'sca': sca, 'star_x': float(np.mean(np.array(fit['star_xy'], float)[:, 0])), 'star_y': float(np.mean(np.array(fit['star_xy'], float)[:, 1])), 'n_traces_A': tr['A'].shape[0],
           'n_traces_B': tr['B'].shape[0],
           'k_A': kA, 'k_A_err': sd[0], 'k_A_err_std': sd_std[0], 'n_boot': len(boot), 'k_B': kB, 'k_B_err': sd[1], 'kB_over_kA': q, 'kB_over_kA_err': sd[2],
           'lam_blue_um': lb.mean(), 'lam_blue_err': 1.4826 * np.nanmedian(np.abs(lb_boot - np.nanmedian(lb_boot))), 'lam_red_um': lr.mean(),
           'lam_red_err': 1.4826 * np.nanmedian(np.abs(lr_boot - np.nanmedian(lr_boot))),
           'lam_blue_AminusB_nm': (lb[0] - lb[1]) * 1e3, 'lam_red_AminusB_nm': (lr[0] - lr[1]) * 1e3,
           'tp_lam_blue_um': lt[hm[0]], 'tp_lam_red_um': lt[hm[-1]],
           'r_blue_A_px': bA, 'r_blue_A_err': sd[3], 'r_red_A_px': rA, 'r_red_A_err': sd[4],
           'r_blue_B_px': bB, 'r_blue_B_err': sd[5], 'r_red_B_px': rB, 'r_red_B_err': sd[6],
           'chi2r': best['chi2r'], 'sigma_A_px': sig['A'], 'sigma_B_px': sig['B']}
    if old_err is not None:
        row.update({c: old_err.loc[sca, c] for c in ERR_COLS})
    row['blue_minus_tp_nm'] = (row['lam_blue_um'] - row['tp_lam_blue_um']) * 1e3   # common edge − throughput half-max
    row['red_minus_tp_nm'] = (row['lam_red_um'] - row['tp_lam_red_um']) * 1e3
    for f in 'AB':   # dispersion in nm/px = 1000 / k
        row[f'disp_{f}_nm_per_px'] = 1e3 / row[f'k_{f}']
        row[f'disp_{f}_err'] = 1e3 * row[f'k_{f}_err'] / row[f'k_{f}'] ** 2
    if fov is not None:
        fr = fov[fov.unit == f'{sca:02d}']
        if len(fr):
            fr = fr.iloc[0]
            row.update({'v2_arcsec': fr.v2_arcsec, 'v3_arcsec': fr.v3_arcsec, 'angle_A_det': fr.angle_A_det,
                        'angle_B_det': fr.angle_B_det, 'angle_A_v2v3': fr.angle_A_v2v3, 'angle_B_v2v3': fr.angle_B_v2v3})
    rows.append(row)
    plots.append((sca, best, kA, kB, sig))
    print({k: round(v, 4) if isinstance(v, float) else v for k, v in row.items()
           if k in ('sca', 'k_A', 'k_A_err', 'k_B', 'k_B_err', 'kB_over_kA', 'lam_blue_um', 'lam_red_um',
                    'lam_blue_AminusB_nm', 'lam_red_AminusB_nm', 'chi2r')}, flush=True)

df = pd.DataFrame(rows)
df.to_csv(os.path.join(a.out_dir, f'wavecal_joint_{F}.csv'), index=False, float_format='%.6g')

# --- one figure: every SCA, A and B on the common λ scale --------------------
COL = g.FEATURE_COLORS
n = len(plots)
fig, axs = plt.subplots(n, 2, figsize=(15, 2.6 * n), sharex=True, gridspec_kw=dict(width_ratios=[1, 1]))
axs = np.atleast_2d(axs)
for i, (sca, best, kA, kB, sig) in enumerate(plots):
    rw_ = df.iloc[i]
    for f, kf, off in (('A', kA, 0.0), ('B', kB, -0.35)):
        rw, dw, ew = best['spec'][f]
        mod = model_fit(kf, rw, dw, ew, sca, sig[f])
        lam = rw / kf
        smooth = smooth_lam(lam, mod)
        axs[i, 0].errorbar(lam, dw + off, ew, fmt='.', ms=2.5, lw=0.5, color=COL[f])
        axs[i, 0].plot(lam, mod + off, color='k', lw=0.9)
        axs[i, 1].errorbar(lam, dw / smooth + (0 if f == 'A' else -0.08), ew / smooth, fmt='.-', ms=2.5, lw=0.6,
                           color=COL[f], label=f'{f}: {1e3 / kf:.3f} nm/px (k {kf:.1f})')
        axs[i, 1].plot(lam, mod / smooth + (0 if f == 'A' else -0.08), color='k', lw=0.9)
    for ax in axs[i]:
        ax.axvspan(rw_.lam_blue_um, rw_.lam_blue_um + 1e-4, color='0.4')
        for nm, lw in LINES.items():
            ax.axvline(lw + 0.00023, color='0.75', lw=0.6, ls=':', zorder=0)
    axs[i, 0].set_ylabel(f'SCA {sca:02d}\nflux / median\n(B −0.35)', fontsize=8)
    axs[i, 1].set_ylabel('÷ smoothed model\n(B −0.08)', fontsize=8)
    axs[i, 1].legend(fontsize=7, loc='upper right', ncol=2)
    axs[i, 0].text(0.01, 0.06, f'k_B/k_A {rw_.kB_over_kA:.4f}; edges {rw_.lam_blue_um:.4f}–{rw_.lam_red_um:.4f} µm '
                   f'(A−B {rw_.lam_blue_AminusB_nm:+.1f}/{rw_.lam_red_AminusB_nm:+.1f} nm); χ²r {rw_.chi2r:.1f}',
                   transform=axs[i, 0].transAxes, fontsize=7)
for ax in axs[-1]:
    ax.set_xlabel('λ = r / k (µm, vacuum)')
for nm, lw in LINES.items():
    axs[0, 1].text(lw + 0.00023, 1.0, nm, rotation=90, fontsize=6, color='0.5', va='bottom',
                   transform=axs[0, 1].get_xaxis_transform())
axs[0, 0].set_xlim(w0 - 0.005, w1 + 0.005)
fig.suptitle(f'1028 {F} 11 UMi: joint A+B line calibration per SCA (one λ scale: k_B = q·k_A, q from the band edges; '
             f'k_A from the lines; dispersion = 1/k); colour = data, black = IRTF K4 III model', fontsize=11)
fig.tight_layout()
fig.savefig(os.path.join(a.out_dir, f'wavecal_joint_{F}.png'), dpi=100)

# --- full-band overlay: A and B on the common scale, every SCA ---------------
fig, axs = plt.subplots(2, 3, figsize=(16, 8), sharex=True)
for ax, (sca, best, kA, kB, sig) in zip(axs.ravel(), plots):
    fj = os.path.join(a.spec_dir, f'grating_spec_{F}_sca{sca:02d}_traces.npz')
    z = np.load(fj)
    okl = np.array([not any(dd and dd in lb for dd in a.drop.split(',')) for lb in z['labels']])
    rw_ = df[df.sca == sca].iloc[0]
    for f, kf in (('A', kA), ('B', kB)):
        tr = np.concatenate([z[x][okl] for x in ('A1', 'A2', 'B1', 'B2') if x.startswith(f)])
        lam = z['r'] / kf
        inb = (lam > rw_.lam_blue_um + 0.01) & (lam < rw_.lam_red_um - 0.01)
        med = np.nanmedian(tr / np.nanmedian(tr[:, inb], axis=1)[:, None], axis=0)
        ax.plot(lam, med, color=COL[f], lw=1.1, label=f'{f}: {1e3 / kf:.3f} nm/px')
    ax.axvline(rw_.lam_blue_um, color='k', lw=0.7, ls='--'); ax.axvline(rw_.lam_red_um, color='k', lw=0.7, ls='--')
    ax.axvspan(rw_.tp_lam_blue_um, rw_.tp_lam_red_um, color='0.92', zorder=0)
    ax.set_xlim(0.72, 1.02); ax.set_ylim(-0.1, 1.5)
    ax.set_title(f'SCA {sca:02d}: edges {rw_.lam_blue_um:.4f}–{rw_.lam_red_um:.4f} µm', fontsize=9)
    ax.legend(fontsize=7)
for ax in axs[-1]:
    ax.set_xlabel('λ (µm)')
fig.suptitle(f'{F}: A and B on the joint scale (dashed = common half-level edges, baseline {a.edge_baseline}; grey = SCA throughput half-max)')
fig.tight_layout()
fig.savefig(os.path.join(a.out_dir, f'wavecal_joint_{F}_edges.png'), dpi=100)
print(df.round(4).to_string())
