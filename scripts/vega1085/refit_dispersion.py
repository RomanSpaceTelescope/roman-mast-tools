"""Refit the grating dispersion of PID 1085 Vega against CALSPEC Vega.

The edge-based λ scale (analyze.py) pins λ to the half-max edges of the WFI
throughput table (0.01 µm grid), so the Vega lines can land off the model.
Here:
  ρ = r × s_i            sky radius ("), s_i = local pixel scale of exposure i
                         along the arm (platescale.csv; k ∝ 1/s to 0.16 %)
  λ = (ρ − ρ0) / θ       θ ("/µm) and ρ0 (") fitted per filter and feature
Every trace (tmpl background, saturated radii dropped) is normalised to its
in-band median and stacked on a ρ grid (median). Model = CALSPEC Vega × λ^(1+p)
× T(λ) blurred by σ; free: θ, ρ0, amplitude, p, σ.

Variants:
  full   : the whole profile, edges + lines, λ_lo − 0.06 … λ_hi + 0.06
  lines  : data and model each divided by their own running median
           (0.04 µm window) inside the band: only the lines drive θ, ρ0
  full0  : full with ρ0 = 0 (edges through the star)
Usage: python refit_dispersion.py OUT FIGDIR
"""
import os, sys, glob, json, warnings
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter1d, binary_dilation, median_filter
from scipy.optimize import least_squares
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import roman_psf_grating as g
from roman_ice import throughput
from astropy.io import fits
plt.rcParams.update({'font.family': 'serif', 'font.size': 10})
warnings.filterwarnings('ignore', category=RuntimeWarning)

MODE = 'tmpl'
FEATS = {'A': ('A1', 'A2'), 'B': ('B1', 'B2')}
SCALE_COL = {'A': 'scale_60', 'B': 'scale_0'}
THETA0 = {'A': 40.8, 'B': 65.1}
CASES = [('F062', 'B'), ('F087', 'A'), ('F087', 'B'), ('F146', 'A'), ('F146', 'B')]   # F062 A saturated
LINES = {'Hα': 0.65646, 'P11': 0.88642, 'P10': 0.90174, 'P9': 0.92315, 'Pε': 0.95486,
         'Pδ': 1.00521, 'Pγ': 1.09411, 'Pβ': 1.28216}   # vacuum µm
VEGA = os.path.expanduser('~/.cache/roman-grating-spec/alpha_lyr_stis_012.fits')
_V = fits.getdata(VEGA)
VWL, VFL = _V['WAVELENGTH'] / 1e4, _V['FLUX']   # STIS CALSPEC wavelengths are vacuum


_TCACHE = {}


def median_throughput(filt):
    """Median over the 18 SCAs of the per-SCA STPSF throughput (needs
    $STPSF_PATH; else every SCA = the embedded WFI01 0.01 µm table)."""
    if filt not in _TCACHE:
        grid = np.arange(0.3, 2.4, 0.0005)
        T = [np.interp(grid, *throughput(filt, s), left=0, right=0) for s in range(1, 19)]
        _TCACHE[filt] = (grid, np.median(T, 0))
    return _TCACHE[filt]


def model(lam, filt, p, sig):
    lt, tt = median_throughput(filt)
    step = 0.0005
    fine = np.arange(lam.min() - 0.1, lam.max() + 0.1, step)
    m = np.interp(fine, VWL, VFL) * fine ** (1 + p) * np.interp(fine, lt, tt, left=0, right=0)
    m = gaussian_filter1d(m, max(sig, 1e-4) / step)
    return np.interp(lam, fine, m, left=0, right=0)


def stack(P, PS, filt, feat):
    """Median normalised profile on a sky-radius grid."""
    lo, hi, _ = g.band(filt)
    rho = np.arange(THETA0[feat] * (lo - 0.15), THETA0[feat] * (hi + 0.15), 0.02)   # ~0.2 px steps
    med_scale = PS[SCALE_COL[feat]].median()
    T = []
    for e in P:
        if e['filt'] != filt:
            continue
        z = e['z']
        row = PS[PS.visit == e['visit']]
        s = float(row[SCALE_COL[feat]].iloc[0]) if len(row) else med_scale
        for a in FEATS[feat]:
            prof = z[f'{a}_{MODE}'].copy()
            prof[binary_dilation(z[f'{a}_satfrac'] > 0, iterations=3)] = np.nan
            t = np.interp(rho, z['r'] * s, prof, left=np.nan, right=np.nan)
            ib = (rho > THETA0[feat] * (lo + 0.02)) & (rho < THETA0[feat] * (hi - 0.02))
            T.append(t / np.nanmedian(t[ib]))
    T = np.array(T)
    n = np.isfinite(T).sum(0)
    med = np.nanmedian(T, 0)
    err = 1.2533 * 1.4826 * np.nanmedian(np.abs(T - med), 0) / np.sqrt(np.maximum(n, 1))
    med[n < 8] = np.nan
    return rho, med, err, T


def continuum_divide(y, dx, win_um):
    n = max(5, int(round(win_um / dx)) | 1)
    yy = pd.Series(y).interpolate(limit_area='inside').values
    c = median_filter(np.nan_to_num(yy, nan=np.nanmedian(yy)), size=n, mode='nearest')
    return y / c


def fit(rho, med, err, filt, feat, variant):
    lo, hi, _ = g.band(filt)
    th0 = THETA0[feat]

    def lam_of(q):
        return (rho - q[1]) / q[0]

    def resid(q):
        theta, r0, amp, p, sig = q if variant != 'full0' else (q[0], 0.0, *q[1:])
        lam = lam_of((theta, r0))
        m0 = model(lam, filt, p, sig)
        nb = (lam > lo + 0.02) & (lam < hi - 0.02) & (m0 > 0)
        m = amp * m0 / (np.median(m0[nb]) if nb.sum() > 5 else 1.0)
        if variant == 'lines':
            ib = (lam > lo + 0.03) & (lam < hi - 0.03) & np.isfinite(med)
            dx = np.median(np.diff(lam))
            d = continuum_divide(med, dx, 0.04)
            mm = continuum_divide(m, dx, 0.04)
            r = (d - mm)
        else:
            ib = (lam > lo - 0.06) & (lam < hi + 0.06) & np.isfinite(med)
            r = (med - m)
        r = np.where(ib, r, 0.0)
        return np.nan_to_num(r)

    # coarse grid in θ (and ρ0) first: the line fit has many local minima
    best = None
    for th in np.linspace(0.97 * th0, 1.03 * th0, 61):
        for r0 in (np.linspace(-0.6, 0.6, 13) if variant != 'full0' else (0.0,)):
            q = [th, r0, 1.0, 0.0, 0.004] if variant != 'full0' else [th, 1.0, 0.0, 0.004]
            c = np.sum(resid(q) ** 2)
            if best is None or c < best[0]:
                best = (c, q)
    q0 = best[1]
    if variant == 'full0':
        lb, ub = [0.9 * th0, 0.1, -3, 1e-4], [1.1 * th0, 10, 3, 0.03]
    else:
        lb, ub = [0.9 * th0, -2.0, 0.1, -3, 1e-4], [1.1 * th0, 2.0, 10, 3, 0.03]
    sol = least_squares(resid, q0, bounds=(lb, ub), x_scale='jac')
    J = sol.jac
    dof = max(1, np.count_nonzero(sol.fun) - len(sol.x))
    s2 = np.sum(sol.fun ** 2) / dof
    try:
        cov = np.linalg.inv(J.T @ J) * s2
        perr = np.sqrt(np.diag(cov))
    except np.linalg.LinAlgError:
        perr = np.full(len(sol.x), np.nan)
    x = list(sol.x)
    if variant == 'full0':
        x.insert(1, 0.0); perr = np.insert(perr, 1, 0.0)
    return {'theta': x[0], 'theta_err': perr[0], 'rho0': x[1], 'rho0_err': perr[1],
            'amp': x[2], 'p': x[3], 'sigma_um': x[4], 'rms': float(np.sqrt(s2))}


def line_centroids(lam, y, filt, half=0.008):
    """Observed line centres (µm): parabola through the minimum of the
    continuum-divided spectrum within ±half of each known line."""
    lo, hi, _ = g.band(filt)
    dx = np.median(np.diff(lam))
    d = continuum_divide(y, dx, 0.04)
    out = {}
    for nm, l0 in LINES.items():
        if not (lo + 0.02 < l0 < hi - 0.02):
            continue
        m = (np.abs(lam - l0) < half) & np.isfinite(d)
        if m.sum() < 7:
            continue
        i = np.flatnonzero(m)[np.argmin(d[m])]
        if i in (0, lam.size - 1):
            continue
        sel = slice(i - 3, i + 4)
        c = np.polyfit(lam[sel] - lam[i], d[sel], 2)
        out[nm] = float(lam[i] - c[1] / (2 * c[0])) if c[0] > 0 else np.nan
    return out


def main():
    out, figs = sys.argv[1:3]
    print('throughput source:', 'per-SCA STPSF files in ' + os.environ['STPSF_PATH']
          if os.environ.get('STPSF_PATH') else 'embedded WFI01 table (0.01 µm) for every SCA')
    P = []
    for p in sorted(glob.glob(os.path.join(out, 'parts', '*.npz'))):
        z = np.load(p)
        m = json.loads(str(z['meta']))
        P.append({'z': {k: z[k] for k in z.files if k != 'meta'}, 'filt': m['filter'].upper(),
                  'visit': m['visit'], 'sca': int(m['sca'])})
    PS = pd.read_csv(os.path.join(out, 'platescale.csv'), dtype={'visit': str})
    E = pd.read_csv(os.path.join(out, f'edges_{MODE}.csv'), dtype={'visit': str})
    res = {}
    fig, axes = plt.subplots(3, len(CASES), figsize=(5.2 * len(CASES), 11),
                             gridspec_kw={'height_ratios': [3, 1.3, 1.3]})
    for j, (filt, feat) in enumerate(CASES):
        lo, hi, _ = g.band(filt)
        rho, med, err, T = stack(P, PS, filt, feat)
        R = {v: fit(rho, med, err, filt, feat, v) for v in ('full', 'lines', 'full0')}
        # the old edge-based scale, as a θ: median over exposures of k_red × scale
        M = E[E.arm == feat].merge(PS, on=['visit', 'filt', 'sca'])
        M = M[M.filt == filt]
        R['edges'] = {'theta': float(np.nanmedian(M.k_red * M[SCALE_COL[feat]])),
                      'theta_blue': float(np.nanmedian(M.k_blue * M[SCALE_COL[feat]])), 'rho0': 0.0}
        # line positions under each scale
        lc = {}
        for v in ('edges', 'full', 'lines'):
            th, r0 = R[v]['theta'], R[v]['rho0']
            lam = (rho - r0) / th
            c = line_centroids(lam, med, filt)
            lc[v] = {k: (c[k] - LINES[k]) * 1e4 for k in c}   # Å offset (observed − CALSPEC)
        # model line positions (blurred model, same measurement): the zero point of the test
        lamg = (rho - R['lines']['rho0']) / R['lines']['theta']
        mline = line_centroids(lamg, model(lamg, filt, R['lines']['p'], R['lines']['sigma_um']), filt)
        lc['model'] = {k: (mline[k] - LINES[k]) * 1e4 for k in mline}
        R['line_offsets_A'] = lc
        res[f'{filt}_{feat}'] = R
        # ---- plot
        a0, a1, a2 = axes[:, j]
        for v, c, ls in (('edges', '#888888', ':'), ('full', '#d83b3b', '-'), ('lines', '#3b6fd8', '-')):
            th, r0 = R[v]['theta'], R[v]['rho0']
            lam = (rho - r0) / th
            if v == 'edges':
                fv = R['full']
                mod = model(lam, filt, fv['p'], fv['sigma_um'])
            else:
                mod = model(lam, filt, R[v]['p'], R[v]['sigma_um'])
            ib = (lam > lo + 0.02) & (lam < hi - 0.02) & np.isfinite(med)
            mod *= np.nansum(med[ib] * mod[ib]) / np.nansum(mod[ib] ** 2)
            if v == 'full':
                a0.plot(lam, med, 'k', lw=1.4, label='data (median of 72 traces)')
            a0.plot(lam, mod, c=c, ls=ls, lw=1.1,
                    label=f'{v}: θ = {th:.3f}″/µm, ρ0 = {r0:+.2f}″')
            dx = np.median(np.diff(lam))
            a1.plot(lam, continuum_divide(med, dx, 0.04) - continuum_divide(mod, dx, 0.04) + (0.0 if v == 'full' else (0.06 if v == 'lines' else -0.06)),
                    c=c, lw=0.9, label=v)
        lamL = (rho - R['lines']['rho0']) / R['lines']['theta']
        dx = np.median(np.diff(lamL))
        a2.plot(lamL, continuum_divide(med, dx, 0.04), 'k', lw=1.1, label='data ÷ continuum (lines fit)')
        mm = model(lamL, filt, R['lines']['p'], R['lines']['sigma_um'])
        a2.plot(lamL, continuum_divide(mm, dx, 0.04), c='#3b6fd8', lw=1, label='CALSPEC ÷ continuum')
        for nm, l0 in LINES.items():
            if lo < l0 < hi:
                for ax in (a0, a2):
                    ax.axvline(l0, c='0.6', lw=0.5, ls=':')
                a2.text(l0, 1.035, nm, ha='center', fontsize=7)
        for ax in (a0, a1, a2):
            ax.set_xlim(lo - 0.06, hi + 0.06)
        a0.set_ylim(-0.1, max(1.6, np.nanpercentile(med, 99) * 1.15))
        a0.set_title(f'{filt} feature {feat}'); a0.legend(fontsize=7, loc='upper right')
        a1.axhline(0, c='k', lw=0.4); a1.set_ylim(-0.12, 0.12); a1.set_ylabel('line residual (offset)')
        a1.legend(fontsize=6, ncol=3)
        a2.set_ylim(0.9, 1.05); a2.set_xlabel('λ (µm), lines-fit scale'); a2.legend(fontsize=7, loc='lower right')
        if j == 0:
            a0.set_ylabel('flux / in-band median')
    fig.suptitle('PID 1085 Vega: dispersion refit against CALSPEC (λ = (ρ − ρ0)/θ, ρ = r × local pixel scale)', y=0.995)
    plt.tight_layout()
    plt.savefig(os.path.join(figs, 'dispersion_refit.png'), dpi=120)
    json.dump(res, open(os.path.join(out, 'dispersion_refit.json'), 'w'), indent=1, default=float)
    for k, R in res.items():
        print(k, 'edges θ_red %.3f θ_blue %.3f' % (R['edges']['theta'], R['edges']['theta_blue']))
        for v in ('full', 'full0', 'lines'):
            r = R[v]
            print('   %-5s θ = %.3f ± %.3f  ρ0 = %+.3f ± %.3f″  p = %+.2f  σ = %.4f µm  rms %.4f' %
                  (v, r['theta'], r['theta_err'], r['rho0'], r['rho0_err'], r['p'], r['sigma_um'], r['rms']))
        for v, d in R['line_offsets_A'].items():
            print('   lines under %-6s' % v, {a: round(b, 1) for a, b in d.items()}, 'Å')


if __name__ == '__main__':
    main()
