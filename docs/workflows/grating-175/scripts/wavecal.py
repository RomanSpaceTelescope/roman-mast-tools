"""Absolute wavelength calibration of the #175 outer grating streaks from the
absorption lines of the star (roman-grating-spec traces vs a template).

Per SCA and feature: data = median over the traces (each scaled to its own
median in the window) of both arms. Model on r: template F_λ · λ^(1+p) ·
throughput(filter, SCA), blurred by the trace σ (px → µm through k), at
λ = (r − r0)/k, times a polynomial in r (continuum, efficiency, residual
throughput; degree --poly) fitted linearly. (k, r0) by grid + least squares
over a fixed r window inside the band (no band edges). Errors: bootstrap over
traces. Also the band-edge mapping for comparison.

usage: python wavecal.py SPEC_DIR TEMPLATE.txt OUT_DIR [--scas 3,7,...]
"""
import sys, os, glob, json, argparse, warnings
import numpy as np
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
ap.add_argument('--win', default='0.818,0.968', help='fit window, µm on the nominal mapping')
ap.add_argument('--poly', type=int, default=3)
ap.add_argument('--power', type=float, default=-2.0)
ap.add_argument('--n-boot', type=int, default=200)
ap.add_argument('--drop', default='', help='comma-separated exposure labels (or substrings) to leave out')
a = ap.parse_args()
os.makedirs(a.out_dir, exist_ok=True)
F = a.filter
lo, hi, piv = g.band(F)
t = np.loadtxt(a.template, comments='#', usecols=(0, 1))
t = t[np.isfinite(t[:, 1]) & (t[:, 1] > 0)]
STEP = 0.0002
LINES = {'Na I 8183/8195': 0.8189, 'Ca II 8498': 0.8498, 'Ca II 8542': 0.8542,
         'Ca II 8662': 0.8662, 'Mg I 8807': 0.8807, 'Fe I 8689': 0.8689,
         'Ti/Fe 8824': 0.8824}          # air wavelengths, µm (IRTF SpeX is vacuum: +0.00023)
w0, w1 = (float(v) for v in a.win.split(','))


def fine_model(sca, sigma_um):
    lt, tt = throughput(F, sca)
    lam = np.arange(t[0, 0], min(t[-1, 0], 1.1), STEP)
    m = np.interp(lam, t[:, 0], t[:, 1]) * lam ** (1 + a.power) * np.interp(lam, lt, tt, left=0, right=0)
    return lam, gaussian_filter1d(m, sigma_um / STEP)


def design(r, mod):
    x = (r - r.mean()) / (np.ptp(r) / 2)
    return np.array([mod * x ** i for i in range(a.poly + 1)]).T


def resid(p, r, d, e, sca, sig_px, ret=False):
    k, r0 = p
    lam, m = fine_model(sca, sig_px / k)
    mod = np.interp((r - r0) / k, lam, m)
    A = design(r, mod)
    c, *_ = np.linalg.lstsq(A / e[:, None], d / e, rcond=None)
    if ret:
        return A @ c, c
    return (d - A @ c) / e


def combine(tr, rr, win):
    """median of the traces, each scaled to its median in the window."""
    sc = np.nanmedian(tr[:, win], axis=1)
    x = tr / sc[:, None]
    med = np.nanmedian(x, axis=0)
    n = np.isfinite(x).sum(0)
    err = 1.25 * np.nanmedian(np.abs(x - med), axis=0) * 1.4826 / np.sqrt(np.maximum(n, 1))
    return med, err, n


def fit_one(r, d, e, sca, sig, k0, r00):
    best = None
    for k in np.linspace(k0 * 0.94, k0 * 1.06, 25):
        for r0 in np.arange(r00 - 50, r00 + 50.1, 2.5):
            c2 = np.sum(resid((k, r0), r, d, e, sca, sig) ** 2)
            if best is None or c2 < best[0]:
                best = (c2, k, r0)
    s = least_squares(resid, best[1:], args=(r, d, e, sca, sig), x_scale=(1.0, 1.0), diff_step=1e-4)
    return s


rows = []
files = sorted(glob.glob(os.path.join(a.spec_dir, f'grating_spec_{F}_sca*_fit.json')))
for fj in files:
    fit = json.load(open(fj))
    sca = int(fit['sca'])
    z = np.load(fj.replace('_fit.json', '_traces.npz'))
    r = z['r'].astype(float)
    for feat in 'AB':
        ff = fit['features'][feat]
        arms = [x for x in ('A1', 'A2', 'B1', 'B2') if x.startswith(feat)]
        k0 = float(ff['k'])
        sig = float(np.mean([fit['arms'][x]['sigma_px'] for x in arms]))
        okl = np.array([not any(dd and dd in lb for dd in a.drop.split(',')) for lb in z['labels']])
        tr = np.concatenate([z[x][okl] for x in arms])                    # (n_traces, n_r)
        win = (r >= k0 * w0) & (r <= k0 * w1)
        med, err, n = combine(tr, r, win)
        ok = win & np.isfinite(med) & (err > 0) & (n >= max(3, tr.shape[0] // 2))
        rw, dw, ew = r[ok], med[ok], err[ok]
        s2 = fit_one(rw, dw, ew, sca, sig, k0, 0.0)          # k and r0 free (degenerate)
        kgrid = np.linspace(k0 * 0.94, k0 * 1.06, 241)
        c2k = np.array([np.sum(resid((kk, 0.0), rw, dw, ew, sca, sig) ** 2) for kk in kgrid])
        s = least_squares(lambda p: resid((p[0], 0.0), rw, dw, ew, sca, sig), [kgrid[c2k.argmin()]], diff_step=1e-5)
        k, r0 = float(s.x[0]), 0.0
        chi2r = float(np.sum(s.fun ** 2) / (s.fun.size - 1 - a.poly - 1))
        cov = np.linalg.inv(s.jac.T @ s.jac) * max(chi2r, 1)
        # shift-only fit at the nominal k (r0 only), for comparison
        s1 = least_squares(lambda p: resid((k0, p[0]), rw, dw, ew, sca, sig), [r0], diff_step=1e-4)
        # bootstrap over traces
        rng = np.random.default_rng(sca * 10 + (feat == 'B'))
        bk, br = [], []
        for _ in range(a.n_boot):
            pick = rng.integers(0, tr.shape[0], tr.shape[0])
            mb, eb, nb = combine(tr[pick], r, win)
            okb = ok & np.isfinite(mb) & (eb > 0)
            try:
                sb = least_squares(lambda p: resid((p[0], 0.0), r[okb], mb[okb], eb[okb], sca, sig), [k], diff_step=1e-5)
                sb1 = least_squares(lambda p: resid((k0, p[0]), r[okb], mb[okb], eb[okb], sca, sig), s1.x, diff_step=1e-4)
                bk.append(sb.x[0]); br.append(sb1.x[0])
            except Exception:
                pass
        bk, br = np.array(bk), np.array(br)
        # band-edge mapping: half-level edges of this spectrum vs the SCA throughput half-max
        lt, tt = throughput(F, sca)
        hm = np.flatnonzero(tt >= 0.5 * tt.max())
        tlo, thi = lt[hm[0]], lt[hm[-1]]
        rb, rr_ = g.edges(r, np.nanmedian(tr / np.nanmedian(tr[:, win], axis=1)[:, None], axis=0), F, k0)
        ke = (rr_ - rb) / (thi - tlo) if rb and rr_ else np.nan
        re0 = rr_ - ke * thi if rb and rr_ else np.nan
        row = {'sca': sca, 'feature': feat, 'n_traces': tr.shape[0], 'n_px': int(ok.sum()),
               'k_lines': k, 'k_lines_err': float(np.std(bk)), 'k_lines_err_jac': float(np.sqrt(cov[0, 0])),
               'k_free': float(s2.x[0]), 'r0_free': float(s2.x[1]),
               'k_scan_chi2_min': float(c2k.min()), 'k_scan_dchi2_pm1pct': float(np.interp(k * 1.01, kgrid, c2k) - c2k.min()),
               'chi2r': chi2r, 'k_nominal': k0, 'r0_at_nominal_k': float(s1.x[0]),
               'r0_at_nominal_k_err_boot': float(np.std(br)),
               'r0_at_nominal_k_err': float(np.sqrt(np.linalg.inv(s1.jac.T @ s1.jac)[0, 0] * max(1, np.sum(s1.fun**2) / (s1.fun.size - a.poly - 2)))),
               'r_blue_edge': rb, 'r_red_edge': rr_, 'tp_lam_blue': tlo, 'tp_lam_red': thi,
               'k_edges': ke, 'r0_edges': re0,
               'lam_red_edge_from_lines': (rr_ - r0) / k if rr_ else np.nan,
               'lam_blue_edge_from_lines': (rb - r0) / k if rb else np.nan,
               'sigma_px': sig}
        for nm, lw in LINES.items():
            row[f'r_{nm.split()[0]}{nm.split()[-1].split("/")[0]}'] = k * (lw + 0.00023) + r0
        rows.append(row)
        print({kk: (round(v, 3) if isinstance(v, float) else v) for kk, v in row.items()
               if kk in ('sca', 'feature', 'k_lines', 'k_lines_err', 'k_free', 'r0_free', 'chi2r',
                         'r0_at_nominal_k', 'k_edges', 'r0_edges', 'lam_blue_edge_from_lines', 'lam_red_edge_from_lines')},
              flush=True)
        # plot: data vs model on the line-calibrated λ, and the continuum-divided line spectrum
        mod, c = resid((k, r0), rw, dw, ew, sca, sig, ret=True)
        cont = gaussian_filter1d(mod, 12.0, mode='nearest')   # smooth model: lines-only view
        lamd = (rw - r0) / k
        lamn = rw / k0
        mod0, c0 = resid((k0, 0.0), rw, dw, ew, sca, sig, ret=True)
        fig, axs = plt.subplots(2, 1, figsize=(11, 7.5), sharex=True)
        axs[0].errorbar(lamd, dw, ew, fmt='.', ms=3, color='k', lw=0.6, label='data, λ = (r − r0)/k from the lines')
        axs[0].plot(lamd, mod, 'r', label=f'model, k {k:.1f}, r0 {r0:.1f}')
        axs[0].plot(lamn, dw, '.', ms=2, color='C0', alpha=0.5, label=f'data on λ = r/{k0:.1f} (nominal)')
        axs[0].legend(fontsize=8); axs[0].set_ylabel('flux / window median')
        axs[1].errorbar(lamd, dw / cont, ew / cont, fmt='.-', ms=3, color='k', lw=0.6, label='data / smoothed model')
        axs[1].plot(lamd, mod / cont, 'r', label='model / smoothed model')
        lamf, mf = fine_model(sca, 1e-6)
        sel = (lamf > lamd.min()) & (lamf < lamd.max())
        for nm, lw in LINES.items():
            axs[1].axvline(lw + 0.00023, color='0.6', lw=0.6, ls=':')
            axs[1].text(lw + 0.00023, axs[1].get_ylim()[0] if False else 0.0, '', fontsize=6)
        ylo, yhi = np.nanpercentile(dw / cont, [1, 99])
        axs[1].set_ylim(ylo - 0.03, yhi + 0.03)
        for nm, lw in LINES.items():
            axs[1].text(lw + 0.00023, ylo - 0.025, nm, rotation=90, fontsize=6, color='0.5', va='bottom')
        axs[1].legend(fontsize=8); axs[1].set_xlabel('λ (µm, vacuum)'); axs[1].set_ylabel('÷ continuum')
        fig.suptitle(f'{F} SCA{sca:02d} feature {feat}: line calibration r = k λ '
                     f'(k {k:.2f} ± {np.std(bk):.2f} px/µm; χ²r {chi2r:.2f})')
        fig.tight_layout(); fig.savefig(os.path.join(a.out_dir, f'wavecal_{F}_sca{sca:02d}_{feat}.png'), dpi=95)
        plt.close(fig)
        np.savez(os.path.join(a.out_dir, f'wavecal_{F}_sca{sca:02d}_{feat}.npz'), kgrid=kgrid, chi2=c2k, r=rw, data=dw, err=ew, model=mod, cont=cont)

import pandas as pd
df = pd.DataFrame(rows)
df.to_csv(os.path.join(a.out_dir, f'wavecal_{F}.csv'), index=False, float_format='%.6g')
print(df[['sca', 'feature', 'k_lines', 'k_lines_err', 'k_free', 'r0_free', 'chi2r', 'k_nominal',
          'r0_at_nominal_k', 'r0_at_nominal_k_err', 'k_edges', 'r0_edges']].round(2).to_string())
