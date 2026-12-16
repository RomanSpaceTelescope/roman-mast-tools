"""PID 1085 Vega grating streaks: compare cross-dispersion extractions.

All on the raw strips saved by extract.py (`<arm>_V`: |d| <= 20 px, 1 px steps,
along the fitted trace, no background removed), λ from the 'full' dispersion
refit × each exposure's local pixel scale.

Methods (flux per radial px, "light within |d| <= 12 px" unless noted):
  old      fixed in-band profile P over |d| <= 4, tmpl background (extract.py)
  box      Σ_{|d|<=10} (v − line through 14..20 px), ÷ the data profile's
           fraction within 10 px  (→ within 12 px)
  mf_data  matched filter: v = a·P_λ(d) + b0 + b1·d over |d| <= 20, P_λ = the
           measured profile in λ bins (median of every trace, background from
           14..20 px, normalised over |d| <= 12), smoothed over 3 bins
  mf_scale same, P_λ(d) = P_ref(d·λ_ref/λ) (one mid-band profile, stretched ∝ λ)
  mf_stpsf same, P_λ = STPSF monochromatic PSF projected across the arm
           (stpsf_lsf.py; mean of WFI01/09/17), pixel + bilinear-sampling blur
  mf_glow  (2026-12-11 fix, §10 'better estimator') matched filter with the
           data CORE only (|d| <= 5 of P_λ) + background a + b·d + c1·B1(d) +
           c2·B2(d), B1/B2 = this trace's own glow templates (median strip at
           λ = blue edge −0.13…−0.02 and red edge +0.03…+0.18 µm, line through
           |d| >= 16 removed). Pass 2: P_λ rebuilt from the glow-cleaned strips;
           light within 12 px = core amplitude ÷ the clean core fraction f5(λ).
           So the shelf is split into glow (removed) and wings (kept).
Totals (all light, not just |d| <= 12): ÷ STPSF frac12(λ).
Spectra use a per-trace weighted median (weight = 1/noise² of the normalised
trace), the §7 follow-up; the plain median is kept as p_unweighted.

Outputs (OUT/matched/): per filter+feature npz with every method's traces;
summary.json; figures in FIGDIR: matched_profiles.png, matched_methods.png,
money_matched_eta.png, matched_spectra.png.
Usage: python matched_extract.py OUT FIGDIR   (STPSF_PATH set)
"""
import os, sys, glob, json, warnings
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.ndimage import binary_dilation
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import roman_psf_grating as g
from refit_dispersion import model as vega_model_median
from contrast import vega_per_um, PIX_SR
warnings.filterwarnings('ignore')
plt.rcParams.update({'font.family': 'serif', 'font.size': 10})

CASES = [('F062', 'A'), ('F062', 'B'), ('F087', 'A'), ('F087', 'B'), ('F146', 'A'), ('F146', 'B')]
SC = {'A': 'scale_60', 'B': 'scale_0'}
D = np.arange(-20, 21, dtype=float)
IN12, IN10 = np.abs(D) <= 12, np.abs(D) <= 10
BGB = (np.abs(D) >= 14) & (np.abs(D) <= 20)
METHODS = ('old', 'box', 'mf_data', 'mf_scale', 'mf_stpsf', 'mf_glow')
CORE = np.abs(D) <= 5
MCOL = {'old': '0.5', 'box': 'k', 'mf_data': '#d83b3b', 'mf_scale': '#e8a33b', 'mf_stpsf': '#3b6fd8', 'mf_glow': '#8a3bd8'}
MLAB = {'old': 'old: fixed P (±4 px), tmpl bg', 'box': 'box ±10 px, bg 14–20 px',
        'mf_data': 'matched: data P(λ)', 'mf_scale': 'matched: data P stretched ∝ λ',
        'mf_stpsf': 'matched: STPSF P(λ)',
        'mf_glow': 'matched: data core ±5 + glow templates'}


def load_traces(out, filt, feat, disp, PS):
    T = []
    for p in sorted(glob.glob(os.path.join(out, 'parts', f'*_{filt.lower()}.npz'))):
        z = np.load(p)
        m = json.loads(str(z['meta']))
        ps = PS[PS.visit == m['visit']]
        s = float(ps[SC[feat]].iloc[0]) if len(ps) else PS[SC[feat]].median()
        th, r0 = disp
        for arm in (feat + '1', feat + '2'):
            V = z[arm + '_V'].astype(float)
            V[binary_dilation(z[arm + '_satfrac'] > 0, iterations=3)] = np.nan
            T.append({'sca': int(m['sca']), 'visit': m['visit'], 'arm': arm, 'r': z['r'],
                      'lam': (z['r'] * s - r0) / th, 'V': V, 'old': z[f'{arm}_tmpl'],
                      'scale': s, 'theta': th})
    return T


def line_bg(V):
    """Per row: line fitted to the 14..20 px pixels (both sides)."""
    out = np.full(V.shape, np.nan)
    X = np.c_[np.ones(BGB.sum()), D[BGB]]
    for i, v in enumerate(V):
        ok = np.isfinite(v[BGB])
        if ok.sum() >= 6:
            c, *_ = np.linalg.lstsq(X[ok], v[BGB][ok], rcond=None)
            out[i] = c[0] + c[1] * D
    return out


def data_profiles(T, lo, hi, width):
    edges = np.arange(lo - 0.02, hi + 0.02 + 1e-9, width)
    cen, P = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        rows = []
        for t in T:
            sel = (t['lam'] >= a) & (t['lam'] < b)
            if not sel.any():
                continue
            V = t['V'][sel]
            W = V - line_bg(V)
            ok = np.isfinite(W[:, IN12]).all(1)
            n = W[ok][:, IN12].sum(1)
            good = n > 0
            rows.append((W[ok][good] / n[good, None]))
        if not rows:
            continue
        R = np.vstack(rows)
        if len(R) < 30:
            continue
        p = np.nanmedian(R, 0)
        p[~IN12] = 0.0
        cen.append(0.5 * (a + b)); P.append(p / p[IN12].sum())
    cen, P = np.array(cen), np.array(P)
    # smooth along λ: running median of 3 bins
    Ps = P.copy()
    for i in range(1, len(P) - 1):
        Ps[i] = np.median(P[i - 1:i + 2], 0)
    Ps /= Ps[:, IN12].sum(1, keepdims=True)
    return cen, Ps


def interp_profile(cen, P, lam):
    """Profile at each λ (n_r × n_d) by linear interpolation in λ (clamped)."""
    lam = np.clip(lam, cen[0], cen[-1])
    i = np.clip(np.searchsorted(cen, lam) - 1, 0, len(cen) - 2)
    f = ((lam - cen[i]) / (cen[i + 1] - cen[i]))[:, None]
    return P[i] * (1 - f) + P[i + 1] * f


def scaled_profiles(cen, P, lam_ref):
    i0 = int(np.argmin(np.abs(cen - lam_ref)))
    Pr = P[i0]
    out = []
    for l in cen:
        p = np.interp(D * cen[i0] / l, D, Pr, left=0, right=0)
        p[~IN12] = 0
        out.append(p / p[IN12].sum())
    return np.array(out), cen[i0]


def stpsf_profiles(out, filt, feat):
    fs = sorted(glob.glob(os.path.join(out, 'lsf', f'stpsf_lsf_{filt}_wfi*.npz')))
    if not fs:
        return None
    L = [np.load(f) for f in fs]
    lam = L[0]['lam']; dd = L[0]['d']
    lsf = np.mean([l[f'lsf_{feat}'] for l in L], 0)
    frac = np.mean([l[f'frac12_{feat}'] for l in L], 0)
    sca_spread = np.std([l[f'frac12_{feat}'] for l in L], 0)
    P = np.array([np.interp(D, dd, row) for row in lsf])
    P[:, ~IN12] = 0
    P /= P[:, IN12].sum(1, keepdims=True)
    per_sca = {os.path.basename(f)[-9:-4]: np.array([np.interp(D, dd, row) for row in l[f'lsf_{feat}']])
               for f, l in zip(fs, L)}
    return lam, P, frac, sca_spread, per_sca


def matched(V, Pr):
    """Least-squares a·P + b0 + b1·d per row over |d| <= 20; NaN when the good
    pixels hold < 80 % of P's weight. Returns amplitude and its error."""
    amp = np.full(len(V), np.nan); err = np.full(len(V), np.nan)
    for i, (v, p) in enumerate(zip(V, Pr)):
        ok = np.isfinite(v)
        if ok.sum() < 25 or p[ok].sum() < 0.8:
            continue
        X = np.c_[p, np.ones_like(D), D][ok]
        c, res, *_ = np.linalg.lstsq(X, v[ok], rcond=None)
        r = v[ok] - X @ c
        s2 = np.sum(r ** 2) / max(1, ok.sum() - 3)
        try:
            cov = np.linalg.inv(X.T @ X) * s2
            amp[i], err[i] = c[0], np.sqrt(cov[0, 0])
        except np.linalg.LinAlgError:
            pass
    return amp, err


def glow_templates(V, L, lo, hi):
    """This trace's out-of-band glow shapes across the arm (n_d × ≤2)."""
    B = []
    for a, b in ((lo - 0.13, lo - 0.02), (hi + 0.03, hi + 0.18)):
        sel = (L >= a) & (L <= b)
        if sel.sum() < 10:
            continue
        t = np.nanmedian(V[sel], 0)
        ok = (np.abs(D) >= 16) & np.isfinite(t)
        if ok.sum() < 4:
            continue
        t = t - np.polyval(np.polyfit(D[ok], t[ok], 1), D)
        B.append(np.where(np.isfinite(t), t, 0.0))
    return np.array(B).T.reshape(D.size, -1)


def matched_glow(V, Pc, B):
    """Per row: v = a·Pc + B·c + b0 + b1·d over |d| <= 20 (Pc = core, sums to 1
    over |d| <= 5). Returns core amplitude, its error and the cleaned strip
    (v − glow − line)."""
    amp = np.full(len(V), np.nan); err = np.full(len(V), np.nan)
    clean = np.full(V.shape, np.nan)
    for i, (v, p) in enumerate(zip(V, Pc)):
        ok = np.isfinite(v)
        if ok.sum() < 25 or p[ok].sum() < 0.8:
            continue
        X = np.c_[p, B, np.ones_like(D), D]
        Xo = X[ok]
        c, *_ = np.linalg.lstsq(Xo, v[ok], rcond=None)
        r = v[ok] - Xo @ c
        s2 = np.sum(r ** 2) / max(1, ok.sum() - X.shape[1])
        try:
            cov = np.linalg.pinv(Xo.T @ Xo) * s2
            amp[i], err[i] = c[0], np.sqrt(cov[0, 0])
        except np.linalg.LinAlgError:
            continue
        clean[i] = v - X[:, 1:] @ c[1:]
    return amp, err, clean


def clean_profiles(rows_lam, rows_W, cen, width):
    """Median profile per λ bin of glow-cleaned strips, normalised within 12 px."""
    L = np.concatenate(rows_lam); W = np.vstack(rows_W)
    P = []
    for c0 in cen:
        sel = (L >= c0 - width / 2) & (L < c0 + width / 2) & np.isfinite(W[:, IN12]).all(1)
        n = W[sel][:, IN12].sum(1)
        R = W[sel][n > 0] / n[n > 0, None]
        p = np.nanmedian(R, 0) if len(R) >= 30 else np.full(D.size, np.nan)
        p[~IN12] = 0.0
        P.append(p)
    P = np.array(P)
    good = np.isfinite(P).all(1)
    for i in np.flatnonzero(~good):           # fill empty bins from neighbours
        j = np.flatnonzero(good)[np.argmin(np.abs(np.flatnonzero(good) - i))]
        P[i] = P[j]
    return P / P[:, IN12].sum(1, keepdims=True)


def wmedian(N, w):
    """Weighted median along axis 0 (rows = traces), NaN-aware."""
    out = np.full(N.shape[1], np.nan)
    for j in range(N.shape[1]):
        ok = np.isfinite(N[:, j]) & np.isfinite(w) & (w > 0)
        if ok.sum() < 3:
            continue
        o = np.argsort(N[ok, j]); cw = np.cumsum(w[ok][o])
        out[j] = N[ok, j][o][np.searchsorted(cw, 0.5 * cw[-1])]
    return out


def trace_weights(N, ib):
    """1/noise² of each normalised trace (point-to-point MAD in band)."""
    dif = np.diff(N[:, ib], axis=1)
    s = 1.4826 * np.nanmedian(np.abs(dif), 1) / np.sqrt(2)
    return np.where(np.isfinite(s) & (s > 0), 1 / s ** 2, 0.0)


def width_stats(P):
    """FWHM (px, linear interpolation) and rms within ±6 px of each profile."""
    fw, rms = [], []
    for p in P:
        pk = p.max(); half = pk / 2
        above = np.flatnonzero(p >= half)
        lft, rgt = above[0], above[-1]
        xl = np.interp(half, [p[lft - 1], p[lft]], [D[lft - 1], D[lft]])
        xr = np.interp(half, [p[rgt + 1], p[rgt]], [D[rgt + 1], D[rgt]])
        fw.append(xr - xl)
        c = np.abs(D) <= 6
        q = np.clip(p[c], 0, None)
        rms.append(np.sqrt(np.sum(q * D[c] ** 2) / q.sum()))
    return np.array(fw), np.array(rms)


def main():
    out, figs = sys.argv[1:3]
    if not os.environ.get('STPSF_PATH'):
        sys.exit('source ~/env.sh first (STPSF_PATH: per-SCA throughput)')
    os.makedirs(os.path.join(out, 'matched'), exist_ok=True)
    DJ = json.load(open(os.path.join(out, 'dispersion_refit.json')))
    PS = pd.read_csv(os.path.join(out, 'platescale.csv'), dtype={'visit': str})
    summary, store = {}, {}
    for filt, feat in CASES:
        key = f'{filt}_{feat}' if f'{filt}_{feat}' in DJ else f'F087_{feat}'
        disp = (DJ[key]['full']['theta'], DJ[key]['full']['rho0'])
        lo, hi, piv = g.band(filt)
        T = load_traces(out, filt, feat, disp, PS)
        width = 0.04 if filt == 'F146' else 0.02
        cen, Pd = data_profiles(T, lo, hi, width)
        Psc, lref = scaled_profiles(cen, Pd, 0.5 * (lo + hi))
        st = stpsf_profiles(out, filt, feat)
        print(f'{filt} {feat}: {len(T)} traces, {len(cen)} λ bins, STPSF {"yes" if st else "missing"}', flush=True)
        grid = np.arange(lo - 0.03, hi + 0.03, 0.002)
        res = {m: [] for m in METHODS}
        errs = {m: [] for m in METHODS}
        meta = []
        glow_rows = []
        f10 = interp_profile(cen, Pd, grid)[:, IN10].sum(1)        # data fraction within 10 of 12 px
        for t in T:
            lam = t['lam']
            ib = (lam > lo - 0.03) & (lam < hi + 0.03)
            V = t['V'][ib]; L = lam[ib]
            bg = line_bg(V)
            W = V - bg
            box = np.where(np.isfinite(W[:, IN10]).all(1), np.nansum(W[:, IN10], 1), np.nan)
            box = box / np.interp(L, grid, f10)
            a_d, e_d = matched(V, interp_profile(cen, Pd, L))
            a_s, e_s = matched(V, interp_profile(cen, Psc, L))
            if st:
                a_t, e_t = matched(V, interp_profile(st[0], st[1], L))
            else:
                a_t = e_t = np.full(len(L), np.nan)
            Pc = interp_profile(cen, Pd, L) * CORE
            Pc = Pc / Pc.sum(1, keepdims=True)
            a_g, e_g, Wc = matched_glow(V, Pc, glow_templates(V, L, lo, hi))
            glow_rows.append((L, Wc, a_g, e_g))
            vals = {'old': t['old'][ib], 'box': box, 'mf_data': a_d, 'mf_scale': a_s, 'mf_stpsf': a_t,
                    'mf_glow': a_g}
            ev = {'old': np.full(len(L), np.nan), 'box': np.full(len(L), np.nan),
                  'mf_data': e_d, 'mf_scale': e_s, 'mf_stpsf': e_t, 'mf_glow': e_g}
            for mth in METHODS:
                res[mth].append(np.interp(grid, L, vals[mth], left=np.nan, right=np.nan))
                errs[mth].append(np.interp(grid, L, ev[mth], left=np.nan, right=np.nan))
            meta.append((t['sca'], t['arm'], t['scale'], t['theta']))
        R = {m: np.array(v) for m, v in res.items()}
        Er = {m: np.array(v) for m, v in errs.items()}
        # ---- mf_glow pass 2: clean profile → core fraction f5(λ) → light within 12 px
        Pg = clean_profiles([r_[0] for r_ in glow_rows], [r_[1] for r_ in glow_rows], cen, width)
        f5 = np.interp(grid, cen, Pg[:, CORE].sum(1))
        R['mf_glow'] = R['mf_glow'] / f5[None]
        Er['mf_glow'] = Er['mf_glow'] / f5[None]
        # ---- η(λ) and contrast per method (STPSF aperture correction to the total)
        frac = np.interp(grid, st[0], st[2]) if st else np.ones_like(grid)
        eta, C = {}, {}
        for mth in METHODS:
            E = []
            for k, (sca, arm, s, th) in enumerate(meta):
                v, _ = vega_per_um(grid, filt, sca)
                streak = R[mth][k] * (th / s) * PIX_SR * 1e6          # Jy/µm within 12 px (old: within its P)
                if mth != 'old':
                    streak = streak / frac                            # → total
                E.append(np.where(v > 0.05 * v.max(), streak / v, np.nan))
            E = np.array(E)
            eta[mth] = E
            vv = np.nanmedian([vega_per_um(grid, filt, s_)[0] for s_ in range(1, 19)], 0)
            w = (grid > lo + 0.01) & (grid < hi - 0.01)
            ce = []
            for e in E:
                ok = w & np.isfinite(e)
                ce.append(np.trapezoid(e[ok] * vv[ok], grid[ok]) / np.trapezoid(vv[ok], grid[ok]) if ok.sum() > 0.8 * w.sum() else np.nan)
            C[mth] = np.array(ce)
        # ---- normalised spectra vs CALSPEC: power-law residual p per method
        mod = vega_model_median(grid, filt, -2.0, 0.003)
        ib = (grid > lo + 0.015) & (grid < hi - 0.015)
        pw, pu, WM = {}, {}, {}
        for mth in METHODS:
            N = R[mth] / np.nanmedian(R[mth][:, ib], 1, keepdims=True)
            for tgt, med in ((pu, np.nanmedian(N, 0)), (pw, wmedian(N, trace_weights(N, ib)))):
                sc = np.nansum(med[ib] * mod[ib]) / np.nansum(mod[ib] ** 2)
                ratio = med / (sc * mod)
                ok = ib & np.isfinite(ratio) & (ratio > 0)
                tgt[mth] = float(np.polyfit(np.log(grid[ok]), np.log(ratio[ok]), 1)[0]) if ok.sum() > 10 else np.nan
            WM[mth] = med
        # ---- noise: scatter of normalised traces (in band)
        scat = {}
        for mth in METHODS:
            N = R[mth] / np.nanmedian(R[mth][:, ib], 1, keepdims=True)
            res_ = N - np.nanmedian(N, 0)
            # point-to-point noise: MAD of first differences / √2
            dif = np.diff(res_[:, ib], axis=1)
            scat[mth] = float(1.4826 * np.nanmedian(np.abs(dif)) / np.sqrt(2))
        fw_d, rms_d = width_stats(Pd)
        summary[f'{filt}_{feat}'] = {
            'contrast_total_median': {m: float(np.nanmedian(C[m])) for m in METHODS},
            'contrast_sd': {m: float(np.nanstd(C[m])) for m in METHODS},
            'p_beyond_lambda^-2': pw, 'p_unweighted': pu, 'noise_per_point': scat,
            'glow_core_frac_f5': [float(f5.min()), float(f5.max())],
            'stpsf_frac12_range': [float(np.nanmin(st[2])), float(np.nanmax(st[2]))] if st else None,
            'stpsf_frac12_sca_spread_max': float(np.nanmax(st[3])) if st else None,
            'data_fwhm_px': [float(fw_d[0]), float(fw_d[-1])], 'data_rms6_px': [float(rms_d[0]), float(rms_d[-1])],
            'lam_bins': [float(cen[0]), float(cen[-1])]}
        store[(filt, feat)] = {'grid': grid, 'R': R, 'eta': eta, 'C': C, 'cen': cen, 'Pd': Pd, 'Psc': Psc,
                               'lref': lref, 'st': st, 'mod': mod, 'WM': WM, 'Pg': Pg}
        np.savez(os.path.join(out, 'matched', f'matched_{filt}_{feat}.npz'), grid=grid, cen=cen, Pd=Pd, Psc=Psc,
                 Pg=Pg, f5=f5, sca=[m_[0] for m_ in meta], arm=[m_[1] for m_ in meta],
                 **{f'flux_{m}': R[m] for m in METHODS}, **{f'eta_{m}': eta[m] for m in METHODS},
                 **{f'C_{m}': C[m] for m in METHODS})
    json.dump(summary, open(os.path.join(out, 'matched', 'summary.json'), 'w'), indent=1)
    plots(store, summary, figs)
    for k, v in summary.items():
        print(k, 'p:', {m: round(x, 2) for m, x in v['p_beyond_lambda^-2'].items()})
        print('   C:', {m: f'{x:.3g}' for m, x in v['contrast_total_median'].items()},
              ' noise:', {m: round(x, 4) for m, x in v['noise_per_point'].items()})
        print('   STPSF frac12', v['stpsf_frac12_range'], 'SCA spread', v['stpsf_frac12_sca_spread_max'],
              ' data FWHM', v['data_fwhm_px'])


def plots(store, summary, figs):
    # ---- 1. profiles: data vs STPSF at the band ends, widths vs λ
    fig, ax = plt.subplots(2, len(CASES), figsize=(4.0 * len(CASES), 8))
    for j, (filt, feat) in enumerate(CASES):
        s = store[(filt, feat)]
        cen, Pd, st = s['cen'], s['Pd'], s['st']
        for idx, ls in ((0, '-'), (len(cen) - 1, '--')):
            ax[0, j].plot(D, Pd[idx], c='#d83b3b', ls=ls, lw=1.4, label=f'data {cen[idx]:.2f} µm')
            ax[0, j].plot(D, s['Pg'][idx], c='#8a3bd8', ls=ls, lw=1.2, label=f'data, glow removed {cen[idx]:.2f} µm')
            if st:
                Pt = interp_profile(st[0], st[1], np.array([cen[idx]]))[0]
                ax[0, j].plot(D, Pt, c='#3b6fd8', ls=ls, lw=1.2, label=f'STPSF {cen[idx]:.2f} µm')
        ax[0, j].set_yscale('log'); ax[0, j].set_ylim(1e-4, 0.6); ax[0, j].set_xlim(-14, 14)
        ax[0, j].set_title(f'{filt} {feat}: profile across the arm', fontsize=10)
        ax[0, j].set_xlabel('d (px)'); ax[0, j].legend(fontsize=7)
        fw, rms = width_stats(Pd)
        ax[1, j].plot(cen, fw, 'o-', c='#d83b3b', label='data FWHM')
        ax[1, j].plot(cen, rms, 's--', c='#d83b3b', mfc='none', label='data rms (±6 px)')
        if st:
            Pt = interp_profile(st[0], st[1], cen)
            fwt, rmst = width_stats(Pt)
            ax[1, j].plot(cen, fwt, 'o-', c='#3b6fd8', label='STPSF FWHM')
            ax[1, j].plot(cen, rmst, 's--', c='#3b6fd8', mfc='none', label='STPSF rms (±6 px)')
            ax2 = ax[1, j].twinx()
            ax2.plot(st[0], st[2], c='0.4', lw=0.8); ax2.set_ylabel('STPSF fraction in ±12 px', fontsize=8, color='0.4')
        ax[1, j].set_xlabel('λ (µm)'); ax[1, j].set_ylabel('px'); ax[1, j].legend(fontsize=7, loc='upper left')
        ax[1, j].grid(alpha=0.3)
    fig.suptitle('Cross-dispersion profile of the grating streaks: data (median of 72 traces) vs STPSF', y=0.995)
    plt.tight_layout(); plt.savefig(os.path.join(figs, 'matched_profiles.png'), dpi=110); plt.close()
    # ---- 2. methods ÷ box vs λ
    fig, ax = plt.subplots(2, 3, figsize=(16, 8))
    for k, (filt, feat) in enumerate(CASES):
        a = ax['AB'.index(feat), ['F062', 'F087', 'F146'].index(filt)]
        s = store[(filt, feat)]; grid = s['grid']; lo, hi, _ = g.band(filt)
        base = np.nanmedian(s['R']['box'], 0)
        for mth in METHODS:
            if mth == 'box':
                continue
            r = np.nanmedian(s['R'][mth], 0) / base
            a.plot(grid, r / np.nanmedian(r[(grid > lo) & (grid < hi)]), c=MCOL[mth], lw=1.2, label=MLAB[mth])
        a.axhline(1, c='k', lw=0.6); a.set_ylim(0.75, 1.25); a.set_xlim(lo - 0.02, hi + 0.02)
        a.set_title(f'{filt} {feat}: method ÷ box sum (each ÷ its in-band median)', fontsize=10)
        a.set_xlabel('λ (µm)'); a.grid(alpha=0.3); a.legend(fontsize=7)
    plt.tight_layout(); plt.savefig(os.path.join(figs, 'matched_methods.png'), dpi=110); plt.close()
    # ---- 3. money: η(λ) per method
    fig, ax = plt.subplots(1, 2, figsize=(16, 6.5))
    FC = {'F062': '#4060c0', 'F087': '#30a060', 'F146': '#c04040'}
    for (filt, feat), s in store.items():
        a = ax['AB'.index(feat)]; grid = s['grid']
        for mth, ls in (('old', ':'), ('box', '-'), ('mf_data', '-'), ('mf_stpsf', '--'), ('mf_glow', '-.')):
            e = np.nanmedian(s['eta'][mth], 0)
            a.plot(grid, e, c=FC[filt], ls=ls, lw={'box': 0.8, 'mf_data': 2.0}.get(mth, 1.2),
                   alpha=0.5 if mth == 'box' else 1,
                   label=f'{filt} {MLAB[mth]}' if feat == 'A' or filt == 'F062' else None)
    for i, feat in enumerate('AB'):
        ax[i].set_xscale('log'); ax[i].set_yscale('log'); ax[i].grid(alpha=0.3, which='both')
        ax[i].set_xticks([0.5, 0.6, 0.8, 1.0, 1.2, 1.5, 2.0]); ax[i].set_xticklabels(['0.5', '0.6', '0.8', '1.0', '1.2', '1.5', '2.0'])
        ax[i].set_xlabel('λ (µm)'); ax[i].set_ylabel('η(λ): fraction of Vega\'s light in one arm (total, STPSF aperture-corrected)')
        ax[i].set_title(f'feature {feat}: efficiency per extraction method')
    ax[0].legend(fontsize=6.5, ncol=1, loc='lower left')
    plt.tight_layout(); plt.savefig(os.path.join(figs, 'money_matched_eta.png'), dpi=120); plt.close()
    # ---- 4. normalised spectra vs CALSPEC, ratio per method
    fig, ax = plt.subplots(2, len(CASES), figsize=(4.0 * len(CASES), 7.5), gridspec_kw={'height_ratios': [2, 1]}, sharex='col')
    for j, (filt, feat) in enumerate(CASES):
        s = store[(filt, feat)]; grid = s['grid']; lo, hi, _ = g.band(filt)
        ib = (grid > lo + 0.015) & (grid < hi - 0.015)
        mod = s['mod']
        for mth in METHODS:
            med = s['WM'][mth]
            sc = np.nansum(med[ib] * mod[ib]) / np.nansum(mod[ib] ** 2)
            ax[0, j].plot(grid, med, c=MCOL[mth], lw=1, label=MLAB[mth] if j == 0 else None)
            ax[1, j].plot(grid, med / (sc * mod), c=MCOL[mth], lw=1,
                          label=f'p = {summary[f"{filt}_{feat}"]["p_beyond_lambda^-2"][mth]:+.2f}')
        sc = 1.0
        ax[0, j].plot(grid, mod / np.nanmedian(mod[ib]), 'm--', lw=1, label='CALSPEC × λ⁻¹ × T' if j == 0 else None)
        ax[0, j].set_title(f'{filt} {feat}', fontsize=10); ax[0, j].set_ylim(-0.1, 2.6 if filt == 'F146' else 1.8)
        ax[1, j].axhline(1, c='k', lw=0.5); ax[1, j].set_ylim(0.75, 1.25); ax[1, j].legend(fontsize=6.5)
        ax[1, j].set_xlabel('λ (µm)'); ax[1, j].set_xlim(lo - 0.03, hi + 0.03)
    ax[0, 0].legend(fontsize=6.5); ax[1, 0].set_ylabel('data / model')
    plt.tight_layout(); plt.savefig(os.path.join(figs, 'matched_spectra.png'), dpi=110); plt.close()


if __name__ == '__main__':
    main()
