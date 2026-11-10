"""Star-calibrated blue term on v3: one complex coefficient per detector on the CAR-201
400-624 nm sin^2 basis (zero at LED1), fitted to our F062 photometry.

  r(lam)     = r0_v3(superpixel, lam) * exp((a + i phi) B1(lam))      B1 = sin^2 bump 400-624 nm
  P          = sum_lam W S(d; r) / S(0; r)   / sum W     (v3 noS0 recipe; --norm clean: / S(0; r0))
  W          = stpsf(SCA) / lam x SED x flight-QE shape   (as v3boszqe_noS0_p7)
  ln F_obs   = ln P(a, phi) + M[star, segment] + noise      (M profiled; COG-corrected aper_dumo)

Segments: 1 = EP3 P1 .. EP4 P1, 2 = EP4 P2 .. P7 (new pointing). Fits: on segment 1 only, on
segment 2 only, on both. Writes, per SCA, parts/factors_scaNN.parquet with factor_v3 (a = phi = 0),
factor_fit1, factor_fit2, factor_fitall, for score_recipes.py; fit_scaNN.json with the coefficients.

python -I v3_bluefit.py --sca N --out-dir DIR [--bases 1] [--filters f062 f087] [--norm v3|clean]
"""
import argparse
import json
import os
import sys
import time

import numpy as np
import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, REPO)
import roman_ice_public as rip  # noqa: E402

R = 's3-nexus/01043/analysis/ice_public'
DET = 's3-nexus/01043/catalog_ice/01043_detections.csv'
EXP = 's3-nexus/01043/catalog_ice/01043_exposures.csv'
COG = 's3-nexus/01043/analysis/cog/cog_ratios.csv'
SEDS = f'{R}/model_seds/full/01043_seds.npz'
STARS = f'{R}/snapshot/stars.csv'
QE = '/mnt/roman-science-internal/eswitzer/QE_reference/QE2a_flight_qe_sca256_v3.h5'
EDGES = (400.0, 624.0, 853.0, 1039.0, 1270.0, 1481.0, 1670.0, 2321.0)


BUMPS = None     # --bumps: [(lo, hi), ...] nm, overrides the LED-edge bases


def basis(lam, js):
    out = []
    pairs = BUMPS if BUMPS else [(EDGES[j - 1], EDGES[j]) for j in js]
    for lo, hi in pairs:
        x = (lam - lo) / (hi - lo)
        out.append(np.where((x > 0) & (x < 1), np.sin(np.pi * np.clip(x, 0, 1)) ** 2, 0.0))
    return np.array(out)


def load(sca, filt):
    cols = ['roman_source_id', 'exp_label', 'filter', 'sca', 'kind', 'x', 'y', 'flux_aper_dumo',
            'flux_aper_dumo_err']
    stars = set(pd.read_csv(STARS).roman_source_id)
    parts = []
    for ch in pd.read_csv(DET, usecols=cols, chunksize=2_000_000):
        ch = ch[(ch.sca == sca) & (ch['filter'].str.lower() == filt) & (ch.kind == 'point')
                & ch.roman_source_id.isin(stars) & (ch.flux_aper_dumo > 0)]
        parts.append(ch)
    d = pd.concat(parts, ignore_index=True)
    s = d.exp_label.str[5:10]
    d['vkey'] = s.str[:2].astype(int) * 100 + s.str[2:].astype(int)
    d['expn'] = d.exp_label.str.split('_').str[1].astype(int)
    if filt == 'f062':
        d = d[~((d.vkey < 400) & (d.expn == 1))]          # bad first F062 exposure of EP3
    d['segment'] = np.where(d.vkey >= 402, 2, 1)
    c = pd.read_csv(COG, usecols=['exp_label', 'sca', 'ratio_r10'])
    c = c[c.sca == sca]
    c = c[c.exp_label.isin(d.exp_label.unique())].copy()
    c['factor_cog'] = c.ratio_r10.median() / c.ratio_r10
    d = d.merge(c[['exp_label', 'factor_cog']], on='exp_label', how='inner')
    return d.reset_index(drop=True)


class Optics:
    """Per detection: v3 r0 (L), film wavenumbers, b, d_eff, band weight W, on F062's grid."""

    def __init__(self, d, sca, filt, js):
        m, core, _ = rip.load_release('v3')
        self.core = core
        lam, w0 = rip.band_grid(filt.upper(), sca, m)
        self.lam = lam
        xd = np.clip(np.round(d.x.to_numpy() + rip.BORDER).astype(int), 0, 4095)
        yd = np.clip(np.round(d.y.to_numpy() + rip.BORDER).astype(int), 0, 4095)
        sp = m.superpixel(np.full(len(d), sca), xd, yd)
        usp, inv = np.unique(sp, return_inverse=True)
        self.inv = inv
        self.r0 = core.reflectance(m._amp[usp], m.wavelength_nm, m._mean, m._modes, lam)  # (U, L)
        n_l, kap, b_l = core.optics_at(m.wavelength_nm, m._n, m._kappa, m._b, lam)
        self.k, self.ka = core.wavenumbers(lam, n_l, kap, m._cos_theta[usp], m._n_ref, m._snell)
        self.b = b_l
        times = rip.exposure_times(EXP, 's3-nexus/01043/exposures')
        dd = np.empty(len(d))
        for lab, j in d.groupby('exp_label').indices.items():
            dd[j] = m.thickness(np.full(j.size, sca), xd[j], yd[j], [str(times[lab])])[:, 0]
        self.d_eff = dd * m._cos_theta[sp]
        self.gray = np.ones(len(d))
        for lab, j in d.groupby('exp_label').indices.items():
            self.gray[j] = m.gray(np.full(j.size, sca), xd[j], yd[j], [str(times[lab])])[:, 0]
        seds = rip.SEDs(SEDS)
        fnu, _ = seds.weights(d.roman_source_id.to_numpy(), lam)
        q = rip.FlightQE(QE).shape(sca, xd, yd, lam)
        self.W = w0[None, :] * fnu * q
        self.B = basis(lam, js)
        self.d_nm = dd

    def S(self, r, k, ka, d):
        rho, phi = np.abs(r), np.angle(r)
        c, psi = np.abs(self.b)[None, :], np.angle(self.b)[None, :]
        A = np.exp(-2.0 * ka * d[:, None])
        return (1 - rho ** 2) * A / (1 + c ** 2 * rho ** 2 * A ** 2
                                     + 2 * c * rho * A * np.cos(phi + 2 * k * d[:, None] + psi))

    def factor(self, coef, norm, rows=None):
        nb = self.B.shape[0]
        mod = np.exp((coef[:nb] + 1j * coef[nb:]) @ self.B)                  # (L,)
        rows = np.arange(self.inv.size) if rows is None else rows
        i = self.inv[rows]
        r = self.r0[i] * mod[None, :]
        k, ka = self.k[i], self.ka[i]
        P = self.S(r, k, ka, self.d_eff[rows])
        if norm == 'clean':
            P = P / self.S(self.r0[i], k, ka, np.zeros(rows.size))
        else:
            P = P / self.S(r, k, ka, np.zeros(rows.size))
        W = self.W[rows]
        return np.sum(W * P, axis=1) / np.sum(W, axis=1) * self.gray[rows]


class MultiOptics:
    """One Optics per filter; rows of the concatenated table dispatched to their filter."""

    def __init__(self, d, sca, filters, js):
        self.n = len(d)
        self.parts = []
        fl = d['filter'].str.lower().to_numpy()
        self.local = np.empty(self.n, int)
        self.which = np.empty(self.n, int)
        for k, f in enumerate(filters):
            idx = np.flatnonzero(fl == f)
            self.parts.append((idx, Optics(d.iloc[idx].reset_index(drop=True), sca, f, js)))
            self.local[idx] = np.arange(idx.size)
            self.which[idx] = k
        self.d_nm = np.empty(self.n)
        for idx, o in self.parts:
            self.d_nm[idx] = o.d_nm

    def factor(self, coef, norm, rows=None):
        rows = np.arange(self.n) if rows is None else rows
        out = np.empty(rows.size)
        for k, (idx, o) in enumerate(self.parts):
            j = self.which[rows] == k
            if j.any():
                out[j] = o.factor(coef, norm, self.local[rows[j]])
        return out


def fit(opt, y, w, grp, use, norm, nb, x0, amp_bound=1.0):
    from scipy.optimize import least_squares
    rows = np.flatnonzero(use)
    g = grp[rows]
    ng = grp.max() + 1

    def resid(x):
        lp = np.log(opt.factor(x, norm, rows))
        e = y[rows] - lp
        sw = np.bincount(g, w[rows], ng)
        M = np.bincount(g, w[rows] * e, ng) / np.where(sw > 0, sw, 1)
        return (e - M[g]) * np.sqrt(w[rows])
    lo = np.r_[np.full(nb, -amp_bound), np.full(nb, -np.pi)]
    res = least_squares(resid, x0, bounds=(lo, -lo), x_scale=0.05, diff_step=1e-3, max_nfev=100)
    J = res.jac
    dof = max(rows.size - ng - x0.size, 1)
    chi2r = float(np.sum(res.fun ** 2) / dof)
    try:
        cov = np.linalg.inv(J.T @ J) * chi2r
        err = np.sqrt(np.diag(cov))
    except np.linalg.LinAlgError:
        err = np.full(x0.size, np.nan)
    return res.x, err, chi2r, float(np.sum(res.fun ** 2))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--sca', type=int, required=True)
    ap.add_argument('--out-dir', required=True)
    ap.add_argument('--filters', nargs='+', default=['f062'],
                    help='fitted jointly, shared coefficients (e.g. f062 f087)')
    ap.add_argument('--fit-filters', nargs='+', help='fit on these only (default: all --filters); '
                    'the others are evaluated with the fitted coefficients')
    ap.add_argument('--bases', type=int, nargs='+', default=[1])
    ap.add_argument('--norm', choices=('v3', 'clean'), default='v3')
    ap.add_argument('--floor', type=float, default=0.005, help='added error, ln flux')
    ap.add_argument('--clip', type=float, default=5.0)
    ap.add_argument('--amp-bound', type=float, default=1.0, help='|a| limit')
    ap.add_argument('--bumps', help='custom sin^2 bumps "LO:HI,LO:HI" in nm (replaces --bases), '
                    'e.g. 400:624,624:750 to stop before F087')
    a = ap.parse_args()
    global BUMPS
    if a.bumps:
        BUMPS = [tuple(map(float, b.split(':'))) for b in a.bumps.split(',')]
        a.bases = list(range(1, len(BUMPS) + 1))
    t0 = time.time()
    filters = [f.lower() for f in a.filters]
    d = pd.concat([load(a.sca, f) for f in filters], ignore_index=True)
    d['filter'] = d['filter'].str.lower()
    opt = MultiOptics(d, a.sca, filters, a.bases)
    nb = len(a.bases)
    y = np.log(d.flux_aper_dumo.to_numpy() * d.factor_cog.to_numpy())
    sig = np.hypot(d.flux_aper_dumo_err.to_numpy() / d.flux_aper_dumo.to_numpy(), a.floor)
    w = 1.0 / sig ** 2
    grp = d.groupby(['roman_source_id', 'filter', 'segment']).ngroup().to_numpy()
    # outliers from the v3 residuals (same rows for every fit)
    x0 = np.zeros(2 * nb)
    lp = np.log(opt.factor(x0, a.norm))
    e = y - lp
    M = pd.Series(e).groupby(grp).transform('median').to_numpy()
    z = (e - M) / sig
    mad = 1.4826 * np.median(np.abs(z))
    good = np.abs(z) < a.clip * mad
    cnt = np.bincount(grp, good, grp.max() + 1)
    good &= cnt[grp] >= 2
    print(f'[bluefit] SCA {a.sca}: {len(d)} detections, {good.sum()} used, '
          f'{d.roman_source_id.nunique()} stars', flush=True)
    seg = d.segment.to_numpy()
    if a.fit_filters:
        good_fit = good & d['filter'].isin([f.lower() for f in a.fit_filters]).to_numpy()
    else:
        good_fit = good
    fits = {}
    for name, use in (('fit1', good_fit & (seg == 1)), ('fit2', good_fit & (seg == 2)),
                      ('fitall', good_fit)):
        if use.sum() < 100:
            fits[name] = dict(x=x0.tolist(), err=[np.nan] * x0.size, chi2r=np.nan, n=int(use.sum()))
            continue
        x, err, chi2r, chi2 = fit(opt, y, w, grp, use, a.norm, nb, x0, a.amp_bound)
        fits[name] = dict(x=x.tolist(), err=err.tolist(), chi2r=chi2r, chi2=chi2, n=int(use.sum()))
        print(f'[bluefit] SCA {a.sca} {name}: a {np.round(x[:nb], 3)} +- {np.round(err[:nb], 3)}, '
              f'phi {np.round(x[nb:], 3)} +- {np.round(err[nb:], 3)}, chi2r {chi2r:.2f}', flush=True)
    out = d[['roman_source_id', 'exp_label', 'filter', 'sca', 'x', 'y']].copy()
    out['factor_v3'] = opt.factor(x0, a.norm)
    for name, f in fits.items():
        out[f'factor_{name}'] = opt.factor(np.array(f['x']), a.norm)
    out['factor'] = out['factor_fit1']
    out['d_nm'] = opt.d_nm
    out['factor_cog'] = d.factor_cog.to_numpy()
    out['used'] = good
    os.makedirs(os.path.join(a.out_dir, 'parts'), exist_ok=True)
    out.to_parquet(os.path.join(a.out_dir, 'parts', f'factors_sca{a.sca:02d}.parquet'), index=False)
    with open(os.path.join(a.out_dir, f'fit_sca{a.sca:02d}.json'), 'w') as f:
        json.dump(dict(sca=a.sca, bumps=BUMPS, filters=filters, fit_filters=a.fit_filters, bases=a.bases, norm=a.norm, floor=a.floor, amp_bound=a.amp_bound,
                       n=len(d), n_used=int(good.sum()), fits=fits,
                       seconds=round(time.time() - t0, 1)), f, indent=1)
    print(f'[bluefit] SCA {a.sca} done in {time.time() - t0:.0f} s', flush=True)
    return 0


if __name__ == '__main__':
    sys.exit(main())
