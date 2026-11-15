"""Parallel route: the CAR-201 "stellar photometry fit" of a detector-wide modulation of the
clean complex reflection, replicated on Zane's 1043 photometry.

Method: notebooks/ice_public/stellar_photometry_fit_methodology.md (the colleague's write-up).
Notes, commands and results: notes/stellar_modfit_2026-11-10.md.

Per detector (one SLURM task each):

  r_mod(lam)  = r_clean,tile(lam) * exp(sum_j (a_j + i phi_j) B_j(lam))
  B_j         = sin^2 bumps between consecutive RCS LED wavelengths (zero at the LEDs);
                the same 7 bases as the CAR-201 bundle (recovered exactly from it)
  I_sft       = sum_lam  S_s(lam) A_f(lam) P_mod(lam, d_t, tile) / P_clean,unmod(lam, 0, tile)
                (5 nm grid; S_s = photon SED  = F_nu / lam; A_f = reference throughput)
  p_sft       = -2.5 log10 I_sft + Z_f [t after the roll, EP4 P2 on]
  M_sf        = inverse-variance mean of (m - p) over the star/filter's usable visits (profiled)
  objective   = sum ((m - M - p) / sigma)^2 + w_a sum a_j^2 + w_phi sum (phi_j+1 - phi_j)^2

Two modes:
  bundle  the colleague's own forward model, read from the CAR-201 bundles
          (wfi_all_2nm_rank16[_modulated].npz: 256 px tiles, 20261106 spline d(t), their
          fitted a_j, phi_j); only Z (and M) are fitted. Replicates their section 7 numbers.
  refit   fit a_j, phi_j, Z ourselves. The bundle has no complex r_clean, so the clean
          optical state is the v3 release's (complex r and film optics, averaged over the
          tile's 256 superpixels); d(t) = the bundle's 20261106 per-tile history
          (--thickness bundle, default) or v3's (--thickness v3).

Subcommands
  seds   SEDs for the list's Gaia stars from its CAR-201 Teff / A_V (BOSZ+MIST library)
  fit    one detector -> OUT/fit_scaNN.json, OUT/meas_scaNN.parquet
  plots  cumulative comparison (their section 8), scorecard, coefficients

python -I stellar_modfit.py seds --list car201_modulation_fit_stars.csv --lib model_lib.npz \
    --sed-fit sed_fit.csv --catalog 01043_catalog.csv --out SEDS.npz
python -I stellar_modfit.py fit --mode refit --sca N --zane-dir DIR --list CSV --seds SEDS.npz --out-dir OUT
python -I stellar_modfit.py plots --out-dir OUT
"""
import argparse
import glob
import json
import os
import re
import sys
import time

import numpy as np
import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, REPO)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

BUNDLE_DIR = '/mnt/roman-s3-romcom/rges-pit/ice_model'
BUNDLE_MOD = os.path.join(BUNDLE_DIR, 'wfi_all_2nm_rank16_modulated.npz')
BUNDLE_UNMOD = os.path.join(BUNDLE_DIR, 'wfi_all_2nm_rank16.npz')
LED_EDGES_NM = (400.0, 624.0, 853.0, 1039.0, 1270.0, 1481.0, 1670.0, 2321.0)
FILTERS = ('F062', 'F087', 'F106', 'F129', 'F146', 'F158', 'F184', 'F213')
ROLL_VKEY = 402             # EP4 P2 on = after the roll
LAM_STEP = 5.0              # nm, as the methodology
LAM_RANGE = (475.0, 2350.0)  # v3 model grid (inside the bundle's 470-2700)
DQ_DO_NOT_USE, DQ_SATURATED = 1, 2
MJD0 = np.datetime64('1858-11-17T00:00:00')
CASES = ('noice', 'unmod', 'mod')
CASE_LABEL = {'noice': 'no ice correction', 'unmod': 'unmodulated ice correction',
              'mod': 'modulated ice correction', 'theirs': 'their a, phi in v3 optics'}
CASE_COLOR = {'noice': '#52514e', 'unmod': '#2a78d6', 'mod': '#eb6834', 'theirs': '#1baf7a'}


def _log(msg):
    print(f'[stellar_modfit] {msg}', flush=True)


def basis(lam):
    """(7, L) sin^2 bumps between consecutive LED_EDGES_NM, zero at every LED."""
    lam = np.asarray(lam, float)
    out = np.zeros((len(LED_EDGES_NM) - 1, lam.size))
    for j, (lo, hi) in enumerate(zip(LED_EDGES_NM[:-1], LED_EDGES_NM[1:])):
        x = (lam - lo) / (hi - lo)
        on = (x > 0) & (x < 1)
        out[j, on] = np.sin(np.pi * x[on]) ** 2
    return out


def mjd_to_dt(mjd):
    return MJD0 + (np.asarray(mjd, float) * 86400e3).astype('int64').astype('timedelta64[ms]')


# --------------------------------------------------------------------------- #
# SEDs from CAR-201 Teff / A_V
# --------------------------------------------------------------------------- #
def run_seds(a):
    s = pd.read_csv(a.list)
    p = s.groupby('gaia_dr3_source_id').agg(teff=('sed_teff_k_median', 'median'),
                                            av=('sed_av_mag_median', 'median')).reset_index()
    p = p[np.isfinite(p.teff) & np.isfinite(p.av)].reset_index(drop=True)
    # our logg / [Fe/H] where the star is in our catalog + fit, else a dwarf at solar
    p['logg'], p['feh'] = 4.4, 0.0
    if a.catalog and a.sed_fit:
        c = pd.read_csv(a.catalog, usecols=['roman_source_id', 'gaia_source_id']).dropna()
        c['gaia_source_id'] = c.gaia_source_id.astype('int64')
        f = pd.read_csv(a.sed_fit, usecols=['roman_source_id', 'logg', 'feh'])
        cf = c.merge(f, on='roman_source_id').drop_duplicates('gaia_source_id')
        g = p.merge(cf, left_on='gaia_dr3_source_id', right_on='gaia_source_id', how='left',
                    suffixes=('', '_ours'))
        has = g.logg_ours.notna().to_numpy()
        p.loc[has, 'logg'] = g.logg_ours[has].to_numpy()
        p.loc[has, 'feh'] = g.feh_ours[has].to_numpy()
        _log(f'{has.sum()} of {len(p)} stars take logg/[Fe/H] from our SED fits')
    L = np.load(a.lib)
    fehs = np.unique(L['feh'])
    lt, lg = np.log10(L['teff']), L['logg']
    idx = np.empty(len(p), int)
    for i, r in enumerate(p.itertuples()):
        k = np.flatnonzero(L['feh'] == fehs[np.argmin(np.abs(fehs - r.feh))])
        d = ((lt[k] - np.log10(r.teff)) / 0.01) ** 2 + ((lg[k] - r.logg) / 0.25) ** 2
        idx[i] = k[np.argmin(d)]
    logfnu = L['lfnu'][idx] - 0.4 * p.av.to_numpy()[:, None] * L['a_um'][None, :]
    ids = p.gaia_dr3_source_id.to_numpy(np.int64)
    np.savez(a.out, roman_source_id=ids, gaia_source_id=ids, lam_um=L['lam_um'],
             logfnu=logfnu.astype(np.float32))
    p['teff_lib'] = L['teff'][idx]
    p.to_csv(os.path.splitext(a.out)[0] + '_params.csv', index=False)
    _log(f'{len(p)} SEDs -> {a.out}; |Teff_lib - Teff| median '
         f'{np.median(np.abs(p.teff_lib - p.teff)):.0f} K')
    return 0


# --------------------------------------------------------------------------- #
# data
# --------------------------------------------------------------------------- #
def load_measurements(a, sca, sed_ids):
    """Zane's measurements on one detector after the methodology's cuts (section 1)."""
    det = f'WFI{sca:02d}'
    parts = []
    for f in sorted(glob.glob(os.path.join(a.zane_dir, 'ep*_pass*_master.parquet'))):
        ep, ps = map(int, re.search(r'ep(\d+)_pass(\d+)', os.path.basename(f)).groups())
        d = pd.read_parquet(f)
        d = d[d.sca == det].copy()
        d['vkey'], d['visit'] = ep * 100 + ps, f'EP{ep} P{ps}'
        parts.append(d)
    d = pd.concat(parts, ignore_index=True)
    d['gaia'] = d.gaia_id.str.replace('Gaia DR3 ', '', regex=False).astype('int64')
    d['filter'] = d['filter'].str.upper()
    n0 = len(d)
    log = {'raw': n0}
    d = d[np.isfinite(d.mag_obs) & np.isfinite(d.mag_err) & (d.mag_err > 0)]
    sat = d.loc[(d.dq_flag & DQ_SATURATED) > 0, 'gaia'].unique()
    d = d[~d.gaia.isin(sat)]
    log['after_saturated_star_cut'] = len(d)
    d = d[(d.dq_flag & DQ_DO_NOT_USE) == 0]
    log['after_do_not_use'] = len(d)
    if a.list and a.stars != 'all':
        s = pd.read_csv(a.list)
        s = s[s.detector == det]
        d = d[d.gaia.isin(set(s.gaia_dr3_source_id))]
        if a.stars == 'flags':
            # their per star x detector "used" flags for the filter and the pass
            s = s.set_index('gaia_dr3_source_id')
            ok = np.zeros(len(d), bool)
            for i, (g, f, v) in enumerate(zip(d.gaia, d['filter'], d.visit)):
                ep, ps = v[2], v.split('P')[-1]
                ok[i] = bool(s.at[g, f'used_{f}']) and bool(s.at[g, f'used_ep{ep}_pass{ps}'])
            d = d[ok]
        log['after_star_list'] = len(d)
    d = d[d.gaia.isin(sed_ids)]
    log['after_sed'] = len(d)
    d = min_count(d)
    log['after_min2'] = len(d)
    d = d.sort_values(['filter', 'gaia', 'vkey']).reset_index(drop=True)
    d['post'] = d.vkey >= ROLL_VKEY
    d['x'], d['y'] = d.x_pixel, d.y_pixel
    xd = np.clip(np.floor(d.x + 4).astype(int), 0, 4095)
    yd = np.clip(np.floor(d.y + 4).astype(int), 0, 4095)
    d['tile'] = (yd // 256) * 16 + xd // 256
    return d[['gaia', 'filter', 'vkey', 'visit', 'mjd', 'x', 'y', 'tile', 'dq_flag', 'mag_obs',
              'mag_err', 'post']], log


def min_count(d, col=None):
    keep = d if col is None else d[d[col]]
    n = keep.groupby(['gaia', 'filter']).mag_obs.transform('size')
    return keep[n >= 2]


def band(filt, sca, mode):
    import roman_ice
    lam_um, s = roman_ice.throughput(filt, sca if mode == 'sca' else None)
    lam = lam_um * 1e3
    on = s > 1e-3 * s.max()
    lo, hi = max(lam[on].min(), LAM_RANGE[0]), min(lam[on].max(), LAM_RANGE[1])
    grid = np.arange(np.ceil(lo / LAM_STEP) * LAM_STEP, hi + 1e-9, LAM_STEP)
    return grid, np.interp(grid, lam, s)


# --------------------------------------------------------------------------- #
# optics
# --------------------------------------------------------------------------- #
class BundleD:
    """Per-tile d(t) and grey from a CAR-201 bundle (one SCA)."""

    def __init__(self, path, sca):
        from paterson_factors import Bundle
        self.b = Bundle(path, sca)

    def day(self, mjd):
        return (np.asarray(mjd) - (self.b.t0 - MJD0) / np.timedelta64(1, 's') / 86400.0)

    def thickness(self, tiles, mjd):
        day = self.day(mjd)
        out = np.empty(len(tiles))
        for t in np.unique(tiles):
            j = tiles == t
            out[j] = np.interp(day[j], self.b.days, self.b.d[t])
        return out

    def gray(self, tiles, mjd):
        day = self.day(mjd)
        g = np.where(day >= self.b.reset_day, self.b.off_reset[tiles], 0.0)
        g = g + np.where(day >= self.b.decon3_day, self.b.off_decon3[tiles], 0.0)
        return np.exp(g)


class V3Optics:
    """Tile-averaged clean optical state of the v3 release; the film on a modulated r."""

    def __init__(self, sca):
        import roman_ice_public as rip
        self.m, self.core, _ = rip.load_release('v3')
        m = self.m
        sub = 8 + 16 * np.arange(16)
        self.amp = np.empty((256, m._amp.shape[1]), m._amp.dtype)
        self.cos = np.empty(256)
        self.centre = np.empty((256, 2), int)
        for t in range(256):
            ty, tx = divmod(t, 16)
            X, Y = np.meshgrid(tx * 256 + sub, ty * 256 + sub)
            sp = m.superpixel(sca, X.ravel(), Y.ravel())
            self.amp[t] = m._amp[sp].mean(axis=0)       # r is linear in amp: = mean of r
            self.cos[t] = m._cos_theta[sp].mean()
            self.centre[t] = tx * 256 + 128, ty * 256 + 128
        self.sca = sca

    def prepare(self, lam):
        c, m = self.core, self.m
        r = c.reflectance(self.amp, m.wavelength_nm, m._mean, m._modes, lam)        # (256, L)
        n_l, kap, b_l = c.optics_at(m.wavelength_nm, m._n, m._kappa, m._b, lam)
        k, ka = c.wavenumbers(lam, n_l, kap, self.cos, m._n_ref, m._snell)          # (256, L)
        s0 = c.no_ice_transmission(r, b_l[None, :])
        return dict(r=r, b=b_l, k=k, ka=ka, s0=s0)

    @staticmethod
    def ratio(pre, tiles, d_eff, mod):
        """P(d; r_clean * mod) / P(0; r_clean) per measurement, (n, L)."""
        r = pre['r'][tiles] * mod[None, :]
        rho, phi = np.abs(r), np.angle(r)
        c, psi = np.abs(pre['b'])[None, :], np.angle(pre['b'])[None, :]
        dd = d_eff[:, None]
        A = np.exp(-2.0 * pre['ka'][tiles] * dd)
        G = phi + 2.0 * pre['k'][tiles] * dd + psi
        s_d = (1 - rho ** 2) * A / (1 + c ** 2 * rho ** 2 * A ** 2 + 2 * c * rho * A * np.cos(G))
        return s_d / pre['s0'][tiles]

    def thickness(self, tiles, mjd):
        out = np.empty(len(tiles))
        t = mjd_to_dt(mjd)
        for tile in np.unique(tiles):
            j = np.flatnonzero(tiles == tile)
            x, y = self.centre[tile]
            ut, inv = np.unique(t[j], return_inverse=True)
            out[j] = self.m.thickness(self.sca, np.array([x]), np.array([y]), ut)[0][inv]
        return out


# --------------------------------------------------------------------------- #
# the fit
# --------------------------------------------------------------------------- #
class Problem:
    """Measurements of one detector, grouped by filter, with fixed per-row band weights."""

    def __init__(self, d, seds, sca, a):
        self.d = d
        self.filters = [f for f in FILTERS if (d['filter'] == f).any()]
        self.rows, self.lam, self.W, self.B = {}, {}, {}, {}
        for f in self.filters:
            j = np.flatnonzero(d['filter'].to_numpy() == f)
            lam, A = band(f, sca, a.throughput)
            fnu, _ = seds.weights(d.gaia.to_numpy()[j], lam)
            self.rows[f], self.lam[f] = j, lam
            self.W[f] = A[None, :] * fnu / lam[None, :]          # photon SED x effective area
            self.B[f] = basis(lam)
        g = d.groupby(['gaia', 'filter'], sort=False).ngroup().to_numpy()
        self.group, self.ngroup = g, g.max() + 1
        self.m = d.mag_obs.to_numpy()
        self.w = 1.0 / d.mag_err.to_numpy() ** 2
        self.post = d.post.to_numpy()
        self.fidx = np.array([self.filters.index(f) for f in d['filter']])
        self.use = np.ones(len(d), bool)
        self._sw = None

    def profile(self, p):
        """M per star/filter (inverse-variance over used rows) and normalised residuals."""
        w = self.w * self.use
        sw = np.bincount(self.group, w, self.ngroup)
        M = np.bincount(self.group, w * (self.m - p), self.ngroup) / np.where(sw > 0, sw, 1)
        return M, (self.m - M[self.group] - p) * np.sqrt(self.w)

    def links(self):
        """Per filter: star/filter groups with used rows both before and after the roll."""
        out = {}
        for i, f in enumerate(self.filters):
            j = (self.fidx == i) & self.use
            pre = set(self.group[j & ~self.post])
            out[f] = len(pre & set(self.group[j & self.post]))
        return out


def fit_case(P, I_fn, n_mod, a, x0, fit_Z, theirs=None):
    """least_squares over [a(7), phi(7)] (n_mod = 14, or 0 = fixed) + Z per linked filter."""
    from scipy.optimize import least_squares
    zf = [i for i, f in enumerate(P.filters) if fit_Z[f]]

    def unpack(x):
        am, ph = (x[:7], x[7:14]) if n_mod else (theirs[0], theirs[1]) if theirs else (None, None)
        Z = np.zeros(len(P.filters))
        Z[zf] = x[n_mod:]
        return am, ph, Z

    def pred(x):
        am, ph, Z = unpack(x)
        return -2.5 * np.log10(I_fn(am, ph)) + Z[P.fidx] * P.post

    def resid(x):
        _, r = P.profile(pred(x))
        out = [r[P.use]]
        if n_mod:
            out += [np.sqrt(a.w_amp) * x[:7], np.sqrt(a.w_phase) * np.diff(x[7:14])]
        return np.concatenate(out)

    x = np.concatenate([x0[:n_mod], np.zeros(len(zf))])
    if x.size:
        lo = np.concatenate([np.full(7, -a.amp_bound), np.full(7, -np.pi)])[:n_mod]
        hi = -lo
        lo = np.concatenate([lo, np.full(len(zf), -0.5)])
        hi = np.concatenate([hi, np.full(len(zf), 0.5)])
        res = least_squares(resid, np.clip(x, lo, hi), bounds=(lo, hi), method='trf',
                            x_scale=np.concatenate([np.full(n_mod, 0.05), np.full(len(zf), 0.005)]),
                            diff_step=1e-3, max_nfev=a.max_nfev)
        x, nfev, status = res.x, res.nfev, int(res.status)
    else:
        nfev, status = 0, 1
    p = pred(x)
    M, r = P.profile(p)
    am, ph, Z = unpack(x)
    chi2 = float(np.sum(r[P.use] ** 2))
    reg = float(a.w_amp * np.sum(am ** 2) + a.w_phase * np.sum(np.diff(ph) ** 2)) if n_mod else 0.0
    return dict(x=x, p=p, M=M, resid=r, Z=Z, a=am, phi=ph, chi2=chi2, reg=reg, nfev=nfev,
                status=status)


def run_fit(a):
    import roman_ice_public as rip
    sca = a.sca
    t0 = time.time()
    seds = rip.SEDs(a.seds)
    d, cuts = load_measurements(a, sca, set(seds.index))
    _log(f'SCA {sca}: {len(d)} measurements, {d.gaia.nunique()} stars; cuts {cuts}')
    P = Problem(d, seds, sca, a)
    tiles = d.tile.to_numpy()
    mjd = d.mjd.to_numpy()
    bm = BundleD(BUNDLE_MOD, sca)
    zb = np.load(BUNDLE_MOD, allow_pickle=True)
    k = list(zb['modulation_detectors']).index(f'WFI{sca:02d}')
    theirs = (zb['modulation_log_amplitude_coefficients'][k].astype(float),
              zb['modulation_phase_coefficients'][k].astype(float))
    gray = bm.gray(tiles, mjd) if a.gray else np.ones(len(d))
    I_cache = {}

    if a.mode == 'bundle':
        from paterson_factors import Bundle
        b_mod, b_un = bm.b, Bundle(BUNDLE_UNMOD, sca)
        dd = bm.thickness(tiles, mjd)
        d_un = BundleD.__new__(BundleD)
        d_un.b = b_un
        _log(f'd(t) modulated vs unmodulated bundle: max |diff| '
             f'{np.max(np.abs(dd - d_un.thickness(tiles, mjd))):.3g} nm')
        Im, Iu = np.empty(len(d)), np.empty(len(d))
        for f in P.filters:
            j, lam, W = P.rows[f], P.lam[f], P.W[f]
            Lm, Lu = b_mod.left_at(tiles[j], dd[j]), b_un.left_at(tiles[j], dd[j])
            for t in np.unique(tiles[j]):
                s = tiles[j] == t
                rm, cm = b_mod.right_at(int(t), f, lam)
                ru, cu = b_un.right_at(int(t), f, lam)
                Rm = cm / cu * np.exp(Lm[s] @ rm)        # P_mod(d) / P_clean,unmod(0)
                Ru = np.exp(Lu[s] @ ru)
                Im[j[s]] = np.sum(W[s] * Rm, axis=1)
                Iu[j[s]] = np.sum(W[s] * Ru, axis=1)
        I_cache = dict(noice=np.ones(len(d)) * 1.0, unmod=Iu * gray, mod=Im * gray)
        fns = {c: (lambda am, ph, c=c: I_cache[c]) for c in CASES}
        n_mod = {c: 0 for c in CASES}
    else:
        opt = V3Optics(sca)
        dd = bm.thickness(tiles, mjd) if a.thickness == 'bundle' else opt.thickness(tiles, mjd)
        pre = {f: opt.prepare(P.lam[f]) for f in P.filters}
        deff = dd * opt.cos[tiles]

        def I_mod(am, ph):
            out = np.empty(len(d))
            for f in P.filters:
                j = P.rows[f]
                mod = np.exp((am + 1j * ph) @ P.B[f])
                out[j] = np.sum(P.W[f] * opt.ratio(pre[f], tiles[j], deff[j], mod), axis=1)
            return out * gray
        Iu = I_mod(np.zeros(7), np.zeros(7))
        fns = dict(noice=lambda am, ph: np.ones(len(d)), unmod=lambda am, ph: Iu, mod=I_mod,
                   theirs=I_mod)
        n_mod = dict(noice=0, unmod=0, mod=14, theirs=0)

    # roll offsets only where stars link the two sides (else fixed at 0 and flagged)
    links = P.links()
    fit_Z = {f: links[f] >= a.min_links for f in P.filters}
    x0 = np.concatenate(theirs) if a.init == 'theirs' else np.zeros(14)
    cases = list(fns)
    res = {}
    for rnd in range(a.clip_rounds + 1):
        # outliers from the main case, then refit (their "repeat-photometry outliers")
        main = 'mod'
        res[main] = fit_case(P, fns[main], n_mod[main], a, x0, fit_Z,
                             theirs=theirs if a.mode == 'refit' else None)
        if rnd == a.clip_rounds:
            break
        bad = np.abs(res[main]['resid']) > a.clip
        new = P.use & ~bad
        # still >= 2 used rows per star/filter
        cnt = np.bincount(P.group, new, P.ngroup)
        new &= cnt[P.group] >= 2
        _log(f'clip round {rnd + 1}: {np.sum(P.use & ~new)} rows out (|z| > {a.clip})')
        if np.array_equal(new, P.use):
            break
        P.use = new
        x0 = res[main]['x'][:14] if n_mod[main] else x0
        links = P.links()
        fit_Z = {f: links[f] >= a.min_links for f in P.filters}
    for c in cases:
        if c != 'mod':
            res[c] = fit_case(P, fns[c], n_mod[c], a, x0, fit_Z,
                              theirs=theirs if c == 'theirs' else None)
        _log(f'SCA {sca} {c:7s}: chi2 {res[c]["chi2"]:.0f} / {P.use.sum()} rows '
             f'(chi2/row {res[c]["chi2"] / P.use.sum():.2f}), reg {res[c]["reg"]:.2f}, '
             f'Z {np.round(res[c]["Z"] * 1e3, 1).tolist()} mmag')

    out = d.copy()
    out['d_nm'], out['gray'], out['used'] = dd, gray, P.use
    for c in cases:
        out[f'I_{c}'] = fns[c](res[c]['a'], res[c]['phi']) if n_mod[c] else fns[c](*theirs)
        out[f'Z_{c}'] = res[c]['Z'][P.fidx] * P.post
        out[f'resid_{c}'] = res[c]['resid']
    os.makedirs(a.out_dir, exist_ok=True)
    out.to_parquet(os.path.join(a.out_dir, f'meas_sca{sca:02d}.parquet'), index=False)
    summ = dict(sca=sca, mode=a.mode, thickness=a.thickness if a.mode == 'refit' else 'bundle',
                gray=a.gray, throughput=a.throughput, stars_mode=a.stars, cuts=cuts,
                n_rows=int(len(d)), n_used=int(P.use.sum()),
                n_stars=int(d.gaia[P.use].nunique()), links=links,
                roll_fitted={f: bool(v) for f, v in fit_Z.items()},
                filters=P.filters, theirs_a=theirs[0].tolist(), theirs_phi=theirs[1].tolist(),
                w_amp=a.w_amp, w_phase=a.w_phase, seconds=round(time.time() - t0, 1),
                cases={c: dict(chi2=res[c]['chi2'], reg=res[c]['reg'], a=list(map(float, res[c]['a'])) if res[c]['a'] is not None else None,
                               phi=list(map(float, res[c]['phi'])) if res[c]['phi'] is not None else None,
                               Z_mmag=dict(zip(P.filters, (res[c]['Z'] * 1e3).round(3).tolist())),
                               nfev=res[c]['nfev'], status=res[c]['status']) for c in cases})
    with open(os.path.join(a.out_dir, f'fit_sca{sca:02d}.json'), 'w') as f:
        json.dump(summ, f, indent=1)
    _log(f'SCA {sca} done in {time.time() - t0:.0f} s')
    return 0


# --------------------------------------------------------------------------- #
# plots (their section 7 + 8)
# --------------------------------------------------------------------------- #
def cumulative(m, cases, z_from='mod'):
    """Change vs each star's own EP3 P1 magnitude, per detector/filter/visit, per case.
    Observations roll-adjusted with the modulated fit's Z for every case (as theirs)."""
    m = m[m.used].copy()
    m['sca'] = m.sca.astype(int)
    ref = m[m.vkey == 301].set_index(['sca', 'gaia', 'filter'])
    key = pd.MultiIndex.from_frame(m[['sca', 'gaia', 'filter']])
    have = key.isin(ref.index)
    m = m[have].copy()
    key = pd.MultiIndex.from_frame(m[['sca', 'gaia', 'filter']])
    r = ref.reindex(key)
    dm_adj = (m.mag_obs - m[f'Z_{z_from}']).to_numpy() - r.mag_obs.to_numpy()
    rows = []
    for c in cases:
        dm_ice = -2.5 * np.log10(m[f'I_{c}'].to_numpy() / r[f'I_{c}'].to_numpy())
        dF = 100 * (10 ** (-0.4 * (dm_adj - dm_ice)) - 1)
        t = pd.DataFrame(dict(sca=m.sca.to_numpy(), filter=m['filter'].to_numpy(),
                              vkey=m.vkey.to_numpy(), visit=m.visit.to_numpy(), dF=dF))
        g = t.groupby(['sca', 'filter', 'vkey', 'visit']).dF
        s = pd.DataFrame(dict(median=g.median(), p16=g.quantile(0.16), p84=g.quantile(0.84),
                              n=g.size())).reset_index()
        s['case'] = c
        rows.append(s)
    return pd.concat(rows, ignore_index=True)


def run_plots(a):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fits = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(a.out_dir, 'fit_sca*.json')))]
    m = pd.concat([pd.read_parquet(f).assign(sca=int(re.search(r'sca(\d+)', f).group(1)))
                   for f in sorted(glob.glob(os.path.join(a.out_dir, 'meas_sca*.parquet')))],
                  ignore_index=True)
    cases = [c for c in ('noice', 'unmod', 'mod', 'theirs') if f'I_{c}' in m]
    cum = cumulative(m, cases)
    cum.to_csv(os.path.join(a.out_dir, 'cumulative.csv'), index=False)
    visits = sorted(cum.vkey.unique())
    vlab = {v: f'{v // 100}.{v % 100}' for v in visits}
    plt.rcParams.update({'axes.edgecolor': '#b5b4ae', 'axes.labelcolor': '#52514e',
                         'xtick.color': '#52514e', 'ytick.color': '#52514e',
                         'axes.grid': True, 'grid.color': '#e8e7e2', 'grid.linewidth': 0.6})
    # 1) per filter: 18 detectors, median and 16-84 % per visit, one line per case
    for f in FILTERS:
        c_f = cum[cum['filter'] == f]
        if c_f.empty:
            continue
        fig, axs = plt.subplots(3, 6, figsize=(18, 8.5), sharex=True, sharey=True)
        for s, ax in zip(range(1, 19), axs.ravel()):
            for k, c in enumerate(cases):
                q = c_f[(c_f.sca == s) & (c_f.case == c)].sort_values('vkey')
                if q.empty:
                    continue
                x = np.searchsorted(visits, q.vkey) + (k - 1) * 0.12
                ax.fill_between(x, q.p16, q.p84, color=CASE_COLOR[c], alpha=0.12, lw=0)
                ax.plot(x, q['median'], '-o', ms=3.5, lw=1.6, color=CASE_COLOR[c],
                        label=CASE_LABEL[c])
            ax.axhline(0, color='#52514e', lw=0.8)
            ax.axvline(np.searchsorted(visits, ROLL_VKEY) - 0.5, color='#b5b4ae', lw=0.8, ls='--')
            ax.set_title(f'WFI{s:02d}', fontsize=9, color='#0b0b0b')
        for ax in axs[-1]:
            ax.set_xticks(range(len(visits)))
            ax.set_xticklabels([vlab[v] for v in visits], rotation=90, fontsize=7)
        for ax in axs[:, 0]:
            ax.set_ylabel('flux change vs EP3 P1 (%)')
        lim = np.nanpercentile(np.abs(c_f[['p16', 'p84']].to_numpy()), 98)
        axs[0, 0].set_ylim(-max(lim, 0.5), max(lim, 0.5))
        axs[0, 0].legend(loc='lower left', fontsize=7, frameon=False)
        fig.suptitle(f'{f}: star flux change vs its own EP3 P1, median and 16-84 % '
                     f'(dashed = roll); {os.path.basename(a.out_dir.rstrip("/"))}', fontsize=11)
        fig.tight_layout()
        fig.savefig(os.path.join(a.out_dir, f'cumulative_{f}.png'), dpi=110)
        plt.close(fig)
    # 2) scorecard: field bias (median of detector medians) and detector rms, pre-roll visits
    pre = cum[(cum.vkey > 301) & (cum.vkey < ROLL_VKEY)]
    sc = pre.groupby(['filter', 'case', 'vkey'])['median'].agg(
        bias='median', sca_rms=lambda v: np.sqrt(np.mean((v - v.median()) ** 2))).reset_index()
    card = sc.groupby(['filter', 'case']).agg(bias_max=('bias', lambda v: np.max(np.abs(v))),
                                              sca_rms_mean=('sca_rms', 'mean')).reset_index()
    card.to_csv(os.path.join(a.out_dir, 'scorecard.csv'), index=False)
    fig, axs = plt.subplots(2, 1, figsize=(9, 6.5), sharex=True)
    xf = np.arange(len(FILTERS))
    for k, c in enumerate(cases):
        q = card[card.case == c].set_index('filter').reindex(FILTERS)
        for ax, col in zip(axs, ('bias_max', 'sca_rms_mean')):
            ax.bar(xf + (k - (len(cases) - 1) / 2) * 0.2, q[col], width=0.18,
                   color=CASE_COLOR[c], label=CASE_LABEL[c])
    axs[0].set_ylabel('max |field bias| (%)')
    axs[1].set_ylabel('mean detector rms (%)')
    axs[0].axhline(0.2, color='#52514e', lw=0.8, ls='--')
    axs[1].axhline(0.5, color='#52514e', lw=0.8, ls='--')
    axs[1].set_xticks(xf)
    axs[1].set_xticklabels(FILTERS)
    axs[0].legend(fontsize=8, frameon=False)
    axs[0].set_title('EP3 P2-EP4 P1 (pre-roll), vs each star\'s EP3 P1; dashed = 0.2 / 0.5 % targets',
                     fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(a.out_dir, 'scorecard.png'), dpi=120)
    plt.close(fig)
    # 3) coefficients, ours vs theirs (refit mode)
    if any(fi['cases'].get('mod', {}).get('a') for fi in fits):
        lam = np.arange(475, 2350, 2.0)
        B = basis(lam)
        fig, axs = plt.subplots(2, 2, figsize=(12, 7.5))
        for fi in fits:
            for row, (ours, th) in enumerate(((fi['cases']['mod']['a'], fi['theirs_a']),
                                              (fi['cases']['mod']['phi'], fi['theirs_phi']))):
                axs[row, 0].plot(th, ours, 'o', ms=5, color='#2a78d6', alpha=0.7)
                axs[row, 1].plot(lam, np.asarray(ours) @ B, lw=1.2, color='#eb6834', alpha=0.6)
                axs[row, 1].plot(lam, np.asarray(th) @ B, lw=1.2, color='#52514e', alpha=0.4)
        for row, name in enumerate(('log-amplitude a_j', 'phase phi_j (rad)')):
            lim = axs[row, 0].get_xlim()
            axs[row, 0].plot(lim, lim, color='#b5b4ae', lw=0.8)
            axs[row, 0].set_xlabel(f'theirs: {name}')
            axs[row, 0].set_ylabel(f'ours: {name}')
            axs[row, 1].set_ylabel('sum_j coef_j B_j(lambda)')
            for led in LED_EDGES_NM[1:-1]:
                axs[row, 1].axvline(led, color='#b5b4ae', lw=0.6, ls=':')
        axs[1, 1].set_xlabel('wavelength (nm)')
        axs[0, 1].plot([], [], color='#eb6834', label='ours (refit)')
        axs[0, 1].plot([], [], color='#52514e', label='theirs (bundle)')
        axs[0, 1].legend(fontsize=8, frameon=False)
        fig.suptitle('Modulation coefficients per detector (dotted = LED wavelengths)', fontsize=11)
        fig.tight_layout()
        fig.savefig(os.path.join(a.out_dir, 'coefficients.png'), dpi=120)
        plt.close(fig)
    # 4) table of fits
    rows = []
    for fi in fits:
        r = dict(sca=fi['sca'], n_stars=fi['n_stars'], n_used=fi['n_used'],
                 links_min=min(fi['links'].values()) if fi['links'] else 0)
        for c, v in fi['cases'].items():
            r[f'chi2_row_{c}'] = v['chi2'] / fi['n_used']
        rows.append(r)
    pd.DataFrame(rows).to_csv(os.path.join(a.out_dir, 'fits_summary.csv'), index=False)
    _log(f'plots + tables -> {a.out_dir}')
    print(card.pivot(index='filter', columns='case').round(3).to_string())
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest='cmd', required=True)
    s = sub.add_parser('seds')
    s.add_argument('--list', required=True)
    s.add_argument('--lib', required=True)
    s.add_argument('--sed-fit')
    s.add_argument('--catalog')
    s.add_argument('--out', required=True)
    f = sub.add_parser('fit')
    f.add_argument('--mode', choices=('bundle', 'refit'), default='refit')
    f.add_argument('--sca', type=int, required=True)
    f.add_argument('--zane-dir', required=True)
    f.add_argument('--list', help='car201_modulation_fit_stars.csv')
    f.add_argument('--stars', choices=('list', 'flags', 'all'), default='list',
                   help='list = star x detector in the list; flags = + their used_<filter>, '
                        'used_<pass> flags; all = every star passing the cuts')
    f.add_argument('--seds', required=True)
    f.add_argument('--out-dir', required=True)
    f.add_argument('--thickness', choices=('bundle', 'v3'), default='bundle')
    f.add_argument('--throughput', choices=('ref', 'sca'), default='ref',
                   help='ref = one reference curve (embedded WFI01); sca = stpsf per SCA')
    f.add_argument('--gray', action='store_true', help="apply the bundle's grey tile offsets")
    f.add_argument('--init', choices=('zero', 'theirs'), default='zero')
    f.add_argument('--w-amp', type=float, default=1000.0)
    f.add_argument('--w-phase', type=float, default=100.0)
    f.add_argument('--amp-bound', type=float, default=0.3)
    f.add_argument('--clip', type=float, default=5.0)
    f.add_argument('--clip-rounds', type=int, default=2)
    f.add_argument('--min-links', type=int, default=1)
    f.add_argument('--max-nfev', type=int, default=200)
    p = sub.add_parser('plots')
    p.add_argument('--out-dir', required=True)
    a = ap.parse_args(argv)
    return dict(seds=run_seds, fit=run_fit, plots=run_plots)[a.cmd](a)


if __name__ == '__main__':
    sys.exit(main())
