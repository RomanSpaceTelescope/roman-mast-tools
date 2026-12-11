"""1085 Vega grating spectra: edges / dispersion per exposure, stacked spectra
per filter vs the CALSPEC Vega model, background (halo) model comparison.

Usage: python analyze.py OUT_DIR FIG_DIR [--mode lin]
Reads OUT_DIR/parts/*.npz (extract.py). Writes FIG_DIR/*.png and
OUT_DIR/{edges.csv, spectra_<F>_<feat>.csv, summary.json}.
"""
import os, sys, json, glob, argparse, warnings
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter1d
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import roman_psf_grating as g
from roman_ice import throughput
plt.rcParams.update({'font.family': 'serif', 'font.size': 10})
warnings.filterwarnings('ignore', category=RuntimeWarning)

K0 = {'A': 375.0, 'B': 592.0}
FEATS = {'A': ('A1', 'A2'), 'B': ('B1', 'B2')}
MODES = ('side', 'lin', 'quad', 'ring', 'tmpl')
FILTERS = ('F062', 'F087', 'F146')
VEGA = os.path.expanduser('~/.cache/roman-grating-spec/alpha_lyr_stis_012.fits')
EFF_POWER = -2.0
MC = {'side': '#1f77b4', 'lin': '#2ca02c', 'quad': '#d62728', 'ring': '#9467bd', 'tmpl': '#ff7f0e'}


def load(out):
    P = []
    for p in sorted(glob.glob(os.path.join(out, 'parts', '*.npz'))):
        z = np.load(p)
        m = json.loads(str(z['meta']))
        P.append({'z': {k: z[k] for k in z.files if k != 'meta'}, 'filter': m['filter'].upper(),
                  'sca': int(m['sca']), 'visit': m['visit'], 'pass': int(m['visit'][8:10])})
    return P


def vega_model(lam, filt, sca, power=EFF_POWER, sigma_um=0.0):
    from astropy.io import fits
    t = fits.getdata(VEGA)
    wl, fl = t['WAVELENGTH'] / 1e4, t['FLUX']
    lt, tt = throughput(filt, sca)
    step = 0.0005
    fine = np.arange(lam.min() - 0.05, lam.max() + 0.05, step)
    m = np.interp(fine, wl, fl) * fine ** (1 + power) * np.interp(fine, lt, tt, left=0, right=0)
    if sigma_um > 0:
        m = gaussian_filter1d(m, sigma_um / step)
    return np.interp(lam, fine, m, left=0, right=0)


EDGE_WIN = 0.07     # search ±7 % of the expected radius k0·λ_edge
STEP_HALF = 30      # px either side of the edge for the erf step fit


def step_edge(r, prof, r0, side):
    """One band edge near r0: the steepest drop (side=+1, red: flux falls
    outward) or rise (side=-1, blue: falls inward) of the 5-px-smoothed
    profile within ±EDGE_WIN·r0, refined by an erf step fit (flat outside,
    sloped line inside). Returns (r_edge, step height, S/N) or Nones."""
    from scipy.optimize import curve_fit
    from scipy.special import erf
    p = pd.Series(prof).interpolate(limit=6, limit_area='inside').rolling(5, center=True, min_periods=3).median().values
    win = (r > r0 * (1 - EDGE_WIN)) & (r < r0 * (1 + EDGE_WIN)) & np.isfinite(p)
    if win.sum() < 10:
        return None, np.nan, np.nan
    gr = np.gradient(p)
    i = np.flatnonzero(win)[np.nanargmax((-side * gr)[win])]
    e = r[i]
    sel = np.isfinite(prof) & (np.abs(r - e) < STEP_HALF)
    x, y = r[sel], prof[sel]
    if x.size < 20:
        return None, np.nan, np.nan
    s = side    # inside (in band) = side·(e − r) > 0: r < e for the red edge, r > e for the blue

    def f(x, base, p0, p1, ee, w):
        return base + (p0 + p1 * (x - ee) - base) * 0.5 * (1 + erf(s * (ee - x) / (w * np.sqrt(2))))
    inner = y[s * (e - x) > 5]
    try:
        q, cov = curve_fit(f, x, y, p0=[np.median(y[s * (x - e) > 5]) if (s * (x - e) > 5).any() else 0.0, np.median(inner), 0.0, e, 1.5],
                           maxfev=20000)
    except (RuntimeError, ValueError):
        return None, np.nan, np.nan
    res = y - f(x, *q)
    noise = 1.4826 * np.median(np.abs(res - np.median(res))) + 1e-12
    h = q[1] - q[0]
    if abs(q[3] - e) > 10 or not (0.2 < abs(q[4]) < 15) or h <= 0:
        return None, h, h / noise
    return float(q[3]), float(h), float(h / noise)


MIN_EDGE_SNR = 5.0


def edge_rows(P, mode):
    rows = []
    for e in P:
        z, f = e['z'], e['filter']
        lo, hi, _ = g.band(f)
        for feat, arms in FEATS.items():
            profs = {a: z[f'{a}_{mode}'] for a in arms}
            profs[feat] = np.nanmean([profs[a] for a in arms], axis=0)
            for name, prof in profs.items():
                rb, hb, sb = step_edge(z['r'], prof, K0[feat] * lo, -1)
                rr, hr, sr = step_edge(z['r'], prof, K0[feat] * hi, +1)
                rb = rb if (rb and sb >= MIN_EDGE_SNR) else None
                rr = rr if (rr and sr >= MIN_EDGE_SNR) else None
                rows.append({'filt': f, 'pass': e['pass'], 'sca': e['sca'], 'visit': e['visit'],
                             'arm': name, 'feature': feat, 'r_blue': rb, 'r_red': rr,
                             'k_blue': rb / lo if rb else np.nan, 'k_red': rr / hi if rr else np.nan,
                             'x': float(z['x']), 'y': float(z['y']), 'r_sat': float(z['r_sat']), 'snr_blue': sb, 'snr_red': sr})
    return pd.DataFrame(rows).astype({'r_blue': float, 'r_red': float})


def to_lambda(r, rb, rr, lo, hi):
    """Two-edge linear map r -> λ (this exposure's own edges)."""
    return lo + (r - rb) * (hi - lo) / (rr - rb)


REFIT = {}      # filled in main from dispersion_refit.json + platescale.csv


def spectra(P, E, mode, lam_grid, feat, filt, mapping='auto'):
    """Each arm of each exposure, normalised to its in-band median, on lam_grid.
    mapping 'refit' (= 'auto' when dispersion_refit.json exists): λ = (r·s − ρ0)/θ,
    θ, ρ0 from the lines-only fit to CALSPEC and s the exposure's local pixel scale
    along the arm; 'edges': this exposure's own band edges."""
    if mapping == 'auto':
        mapping = 'refit' if REFIT else 'edges'
    lo, hi, _ = g.band(filt)
    T, lab = [], []
    kmed = np.nanmedian(E[(E.filt == filt) & (E.arm == feat)].k_red)
    for e in P:
        if e['filter'] != filt:
            continue
        z = e['z']
        row = E[(E.visit == e['visit']) & (E.arm == feat)].iloc[0]
        for a in FEATS[feat]:
            prof = z[f'{a}_{mode}'].copy()
            if f'{a}_satfrac' in z:    # saturated strip pixels (+3 px): nonlinear, drop
                from scipy.ndimage import binary_dilation
                prof[binary_dilation(z[f'{a}_satfrac'] > 0, iterations=3)] = np.nan
            if mapping == 'refit':
                key = f'{filt}_{feat}' if f'{filt}_{feat}' in REFIT['disp'] else f'F087_{feat}'
                th, r0 = REFIT['disp'][key]
                sc = REFIT['scale'].get((e['visit'], feat), REFIT['scale_med'][feat])
                lam = (z['r'] * sc - r0) / th
            elif mapping == 'edges' and np.isfinite(row.r_blue) and np.isfinite(row.r_red):
                lam = to_lambda(z['r'], row.r_blue, row.r_red, lo, hi)
            elif mapping in ('k_red', 'edges') and np.isfinite(row.k_red):
                lam = z['r'] / row.k_red
            elif mapping == 'edges' and np.isfinite(row.k_blue):
                lam = z['r'] / row.k_blue
            else:
                lam = z['r'] / kmed
            s = np.interp(lam_grid, lam, prof, left=np.nan, right=np.nan)
            ib = (lam_grid > lo + 0.02) & (lam_grid < hi - 0.02)
            T.append(s / np.nanmedian(s[ib]))
            lab.append((e['sca'], e['pass'], a))
    return np.array(T), lab


def robust(T, min_n=8):
    n = np.isfinite(T).sum(0)
    med = np.nanmedian(T, 0)
    mad = 1.4826 * np.nanmedian(np.abs(T - med), 0)
    err = 1.2533 * mad / np.sqrt(np.maximum(n, 1))
    med[n < min_n] = np.nan
    return med, err, n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('out'); ap.add_argument('figs'); ap.add_argument('--mode', default='lin')
    a = ap.parse_args()
    os.makedirs(a.figs, exist_ok=True)
    print('throughput source:', os.environ.get('STPSF_PATH') or 'embedded WFI01 table for every SCA')
    P = load(a.out)
    dj = os.path.join(a.out, 'dispersion_refit.json')
    if os.path.exists(dj) and os.path.exists(os.path.join(a.out, 'platescale.csv')):
        D = json.load(open(dj))
        PSr = pd.read_csv(os.path.join(a.out, 'platescale.csv'), dtype={'visit': str})
        REFIT['disp'] = {k: (v['full']['theta'], v['full']['rho0']) for k, v in D.items()}
        REFIT['scale'] = {(r.visit, f): getattr(r, c) for r in PSr.itertuples()
                          for f, c in (('A', 'scale_60'), ('B', 'scale_0'))}
        REFIT['scale_med'] = {'A': PSr.scale_60.median(), 'B': PSr.scale_0.median()}
        print('λ scale: lines-only dispersion refit (dispersion_refit.json)')
    print(len(P), 'exposures')
    E = edge_rows(P, a.mode)
    E.to_csv(os.path.join(a.out, f'edges_{a.mode}.csv'), index=False)
    summary = {'mode': a.mode, 'n_exposures': len(P), 'filters': {}}

    # ---------------- 1. edges vs SCA --------------------------------------
    fig, ax = plt.subplots(2, 3, figsize=(16, 8), sharex=True)
    for j, f in enumerate(FILTERS):
        for i, feat in enumerate('AB'):
            for arm, mk in zip(FEATS[feat], ('o', 's')):
                for ps, fc in zip(sorted(E[E.filt == f]['pass'].unique()), ('full', 'none')):
                    s = E[(E.filt == f) & (E.arm == arm) & (E['pass'] == ps)].sort_values('sca')
                    for col, c in (('k_blue', '#3b6fd8'), ('k_red', '#d83b3b')):
                        ax[i, j].plot(s.sca + (0.15 if arm[-1] == '2' else -0.15), s[col], mk, c=c,
                                      mfc=c if fc == 'full' else 'none', ms=5,
                                      label=f'{col} {arm} pass {ps}' if j == 0 else None)
            ax[i, j].set_title(f'{f} feature {feat}: k = r_edge / λ_edge')
            ax[i, j].set_ylabel('k (px/µm)')
        ax[1, j].set_xlabel('SCA (Vega on WFI N)'); ax[1, j].set_xticks(range(1, 19))
    ax[0, 0].legend(fontsize=6, ncol=2)
    plt.tight_layout(); plt.savefig(os.path.join(a.figs, f'edges_vs_sca_{a.mode}.png'), dpi=110); plt.close()

    # k (feature, both arms averaged; red edge) vs SCA, all filters on one panel, pass-averaged
    fig, ax = plt.subplots(1, 2, figsize=(14, 4.8))
    K = {}
    for i, feat in enumerate('AB'):
        for f, c in zip(FILTERS, ('#4060c0', '#30a060', '#c04040')):
            s = E[(E.filt == f) & (E.arm == feat)]
            gk = s.groupby('sca').k_red
            m, sd = gk.mean(), gk.std()
            K[(f, feat)] = m
            ax[i].errorbar(m.index, m / np.nanmedian(m), yerr=sd / np.nanmedian(m), fmt='o-', c=c, ms=4,
                           capsize=2, label=f'{f} (median k = {np.nanmedian(m):.1f})')
        ax[i].set_title(f'feature {feat}: red-edge k per SCA ÷ filter median (mean ± sd of 2 passes)')
        ax[i].set_xlabel('SCA'); ax[i].set_ylabel('k / median'); ax[i].legend(fontsize=8)
        ax[i].set_xticks(range(1, 19)); ax[i].grid(alpha=0.3)
    plt.tight_layout(); plt.savefig(os.path.join(a.figs, f'k_vs_sca_{a.mode}.png'), dpi=110); plt.close()

    # k × local pixel scale: a grating deflects by a fixed SKY angle per µm
    psf = os.path.join(a.out, 'platescale.csv')
    if os.path.exists(psf):
        PS = pd.read_csv(psf, dtype={'visit': str})
        M = E[E.arm.isin(['A', 'B'])].merge(PS, on=['visit', 'filt', 'sca'])
        M['scale'] = np.where(M.feature == 'A', M.scale_60, M.scale_0)
        fig, ax = plt.subplots(2, 2, figsize=(13, 8.5))
        summary['platescale'] = {}
        for i, feat in enumerate('AB'):
            for f, c in zip(FILTERS, ('#4060c0', '#30a060', '#c04040')):
                for col, mk in (('k_red', 'o'), ('k_blue', '^')):
                    s_ = M[(M.feature == feat) & (M.filt == f)].dropna(subset=[col])
                    if len(s_) < 4:
                        continue
                    kn = s_[col] / np.median(s_[col])
                    th = s_[col] * s_.scale       # arcsec per µm
                    ax[0, i].plot(1 / s_.scale / np.median(1 / s_.scale), kn, mk, c=c, ms=4, mfc='none' if col == 'k_blue' else c,
                                  label=f'{f} {col}')
                    ax[1, i].plot(s_.sca + (0.2 if col == 'k_blue' else 0), th / np.median(th), mk, c=c, ms=4,
                                  mfc='none' if col == 'k_blue' else c)
                    r1 = np.std(kn); r2 = np.std(th / np.median(th))
                    summary['platescale'][f'{f}_{feat}_{col}'] = {'sd_k_rel': float(r1), 'sd_k_times_scale_rel': float(r2),
                                                                  'theta_arcsec_per_um': float(np.median(th)), 'n': int(len(s_))}
            lim = ax[0, i].get_xlim(); ax[0, i].plot(lim, lim, 'k--', lw=0.8, label='k ∝ 1/scale')
            ax[0, i].set_xlabel('(1 / local pixel scale) ÷ median'); ax[0, i].set_ylabel('k ÷ median')
            ax[0, i].set_title(f'feature {feat}: dispersion vs local pixel scale ({"60°" if feat == "A" else "0°"})')
            ax[0, i].legend(fontsize=7, ncol=2)
            ax[1, i].set_xlabel('SCA'); ax[1, i].set_ylabel('k × scale ÷ median (sky angle per µm)')
            ax[1, i].set_title(f'feature {feat}: after the plate-scale correction'); ax[1, i].set_xticks(range(1, 19))
            ax[1, i].grid(alpha=0.3)
        plt.tight_layout(); plt.savefig(os.path.join(a.figs, f'k_vs_platescale_{a.mode}.png'), dpi=110); plt.close()

    # ---------------- 2. spectra -------------------------------------------
    fig, ax = plt.subplots(2, 3, figsize=(17, 8.5))
    for j, f in enumerate(FILTERS):
        lo, hi, _ = g.band(f)
        grid = np.arange(lo - 0.12, hi + 0.12, 0.0025)
        summary['filters'][f] = {}
        for i, feat in enumerate('AB'):
            T, lab = spectra(P, E, a.mode, grid, feat, f)
            med, err, n = robust(T)
            kk = np.nanmedian(E[(E.filt == f) & (E.arm == feat)].k_red)
            sig = 1.4 / kk
            mod = np.nanmedian([vega_model(grid, f, s, sigma_um=sig) for s in range(1, 19)], 0)
            ib = (grid > lo + 0.015) & (grid < hi - 0.015)
            sc = np.nansum(med[ib] * mod[ib]) / np.nansum(mod[ib] ** 2)
            mod *= sc
            ratio = med / mod
            okp = ib & np.isfinite(ratio) & (ratio > 0)
            p, cov = np.polyfit(np.log(grid[okp]), np.log(ratio[okp]), 1, cov=True)
            rms_sca = np.nanmedian(np.nanstd(T[:, ib], 0))
            summary['filters'][f][feat] = {'k_red_median': float(kk), 'k_red_sd_over_sca': float(np.nanstd(K[(f, feat)])),
                                           'power_beyond_lambda^-2': float(p[0]), 'p_err': float(np.sqrt(cov[0, 0])),
                                           'trace_scatter_inband': float(rms_sca), 'n_traces': int(len(T))}
            for t in T:
                ax[i, j].plot(grid, t, c='0.6', lw=0.3, alpha=0.5)
            ax[i, j].plot(grid, med, 'k', lw=1.4, label=f'median of {len(T)} traces')
            ax[i, j].plot(grid, mod, c='#d83b3b', lw=1.2,
                          label=f'CALSPEC Vega × λ$^{{{1+EFF_POWER:g}}}$ × T(λ)\n data/model ∝ λ$^{{{p[0]:+.2f}}}$')
            ax[i, j].axvspan(lo, hi, color='y', alpha=0.08)
            ax[i, j].set_ylim(-0.2, 1.8 if f != 'F146' else 2.6)
            ax[i, j].set_title(f'{f} feature {feat} (k ≈ {kk:.0f} px/µm)')
            ax[i, j].legend(fontsize=7, loc='upper right'); ax[i, j].set_xlabel('λ (µm)')
            pd.DataFrame({'lam_um': grid, 'median': med, 'err': err, 'n': n, 'model': mod, 'ratio': ratio}
                         ).to_csv(os.path.join(a.out, f'spectra_{f}_{feat}_{a.mode}.csv'), index=False)
            np.savez(os.path.join(a.out, f'traces_{f}_{feat}_{a.mode}.npz'), lam=grid, T=T,
                     sca=[l[0] for l in lab], pas=[l[1] for l in lab], arm=[l[2] for l in lab])
        ax[0, j].set_ylabel('flux / in-band median'); ax[1, j].set_ylabel('flux / in-band median')
    fig.suptitle(f'PID 1085: Vega grating spectra, every exposure and arm (grey), λ from the dispersion refit (lines vs CALSPEC) × each exposure\'s pixel scale; background "{a.mode}"')
    plt.tight_layout(); plt.savefig(os.path.join(a.figs, f'vega_spectra_{a.mode}.png'), dpi=120); plt.close()

    # same, λ = r / (filter median k): shows what the per-exposure edge mapping buys
    fig, ax = plt.subplots(2, 3, figsize=(17, 8.5))
    for j, f in enumerate(FILTERS):
        lo, hi, _ = g.band(f)
        grid = np.arange(lo - 0.12, hi + 0.12, 0.0025)
        for i, feat in enumerate('AB'):
            for mapping, c in (('median', '#d83b3b'), ('k_red', '#3b6fd8'), ('edges', 'k'), ('refit', '#e8a33b')):
                T, _ = spectra(P, E, a.mode, grid, feat, f, mapping)
                ax[i, j].plot(grid, np.nanstd(T, 0), c=c, lw=1,
                              label={'median': 'one k per filter', 'k_red': 'own red-edge k',
                                     'edges': 'own two edges', 'refit': 'refit θ, ρ0 × own pixel scale'}[mapping])
            ax[i, j].set_ylim(0, 0.6); ax[i, j].axvspan(lo, hi, color='y', alpha=0.08)
            ax[i, j].set_title(f'{f} {feat}: scatter between traces'); ax[i, j].set_xlabel('λ (µm)')
            ax[i, j].legend(fontsize=7)
    plt.tight_layout(); plt.savefig(os.path.join(a.figs, f'mapping_scatter_{a.mode}.png'), dpi=110); plt.close()

    # ---------------- 3. background (halo) models --------------------------
    fig, ax = plt.subplots(2, 3, figsize=(17, 8))
    halo = {}
    for j, f in enumerate(FILTERS):
        lo, hi, _ = g.band(f)
        grid = np.arange(lo - 0.12, hi + 0.12, 0.0025)
        for i, feat in enumerate('AB'):
            base = None
            for mode in MODES:
                T, _ = spectra(P, E, mode, grid, feat, f)
                med, _, _ = robust(T)
                ax[i, j].plot(grid, med, c=MC[mode], lw=1, label=mode)
                out_b = (grid > lo - 0.10) & (grid < lo - 0.03)
                out_r = (grid > hi + 0.03) & (grid < hi + 0.10)
                halo[f'{f}_{feat}_{mode}'] = {'blue_out': float(np.nanmedian(med[out_b])),
                                              'red_out': float(np.nanmedian(med[out_r])),
                                              'trace_scatter': float(np.nanmedian(np.nanstd(T[:, (grid > lo + .02) & (grid < hi - .02)], 0)))}
            ax[i, j].axhline(0, c='k', lw=0.5); ax[i, j].axvspan(lo, hi, color='y', alpha=0.08)
            ax[i, j].set_ylim(-0.3, 1.8 if f != 'F146' else 2.6)
            ax[i, j].set_title(f'{f} {feat}: median spectrum per background model'); ax[i, j].legend(fontsize=7)
            ax[i, j].set_xlabel('λ (µm)')
    plt.tight_layout(); plt.savefig(os.path.join(a.figs, 'background_models.png'), dpi=110); plt.close()
    summary['background_models'] = halo
    json.dump(summary, open(os.path.join(a.out, f'summary_{a.mode}.json'), 'w'), indent=1)
    print(json.dumps(summary, indent=1))


if __name__ == '__main__':
    main()
