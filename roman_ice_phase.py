#!/usr/bin/env python
"""Star-calibrated corrections on top of a public ice model release, judged by
leave-one-out (notebooks/ice_public_phase_led12_plan.md).

Corrections (all optional, combined in a variant):
  k      growth scale on the ice grown within each decon cycle:
         d' = d_off(episode) + k (d - d_off(episode)); one k ('k1'), one per cycle
         ('kep'), or one per SCA ('ksca')
  phase  delta-phi(lambda) on the detector reflectance, r' = r exp(i dphi), cubic
         B-splines strictly inside a wavelength window (default 650-790 nm, the RCS
         gap between LED1 599-645 and LED2 794-871 nm), zero value and slope at both
         ends; 'amp' adds the same splines on ln |r|

Per SCA: an 8 x 8 superpixel sample, band factors (filter throughput x the SCA's
median star SED x S(0) weight, the release's own film physics, gray), change since
the trend's reference epoch. A correction changes a corrected residual r (R1 trend,
%) to (1 + r) R0 / R(params) - 1, R0 = the release as is on the same sample.

    python -I roman_ice_phase.py check --out-dir DIR             # zero test + guard rails
    python -I roman_ice_phase.py fit --raw R0_TREND --corr R1_TREND --seds SEDS.npz \\
        --factors V3_FACTORS --out-dir DIR [--variants ...] [--workers N]

Imports roman_ice_public read-only; changes nothing it uses.
"""
import argparse
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import roman_ice_public as rip          # noqa: E402

FILTERS = ('f062', 'f087', 'f106', 'f129', 'f146', 'f158', 'f184', 'f213')
SAMPLE = 8
WINDOW = (650.0, 790.0)
FLOOR_PCT = 0.10             # fixed error floor (%) for every fold
MJD0 = np.datetime64('1858-11-17T00:00:00')


def _log(msg):
    print(f'[roman_ice_phase] {msg}', flush=True)


def _utc(mjd):
    return str(MJD0 + np.timedelta64(int(round(mjd * 86400e3)), 'ms'))


# --------------------------------------------------------------------------- #
# splines
# --------------------------------------------------------------------------- #
def window_basis(lam, n, window=WINDOW):
    """(n, L) cubic B-splines on `window`, the ones with nonzero value or slope at
    either end dropped: n functions, 0 outside the window, C1 at its edges."""
    from scipy.interpolate import BSpline
    a, b = window
    nseg = n + 1
    inner = np.linspace(a, b, nseg + 1)
    t = np.r_[[a] * 3, inner, [b] * 3]
    nb = len(t) - 4                        # = nseg + 3
    out = []
    for j in range(nb):
        c = np.zeros(nb)
        c[j] = 1.0
        out.append(BSpline(t, c, 3, extrapolate=False)(lam))
    B = np.nan_to_num(np.array(out))
    return B[2:nb - 2][:n]                 # drop 2 at each end (value / slope at the edges)


# --------------------------------------------------------------------------- #
# the forward model on a superpixel sample
# --------------------------------------------------------------------------- #
class Sample:
    """Everything fixed for one SCA: superpixels, thickness and offsets at the trend
    epochs, per-filter band grids, reflectance, optics, weights."""

    def __init__(self, m, core, sca, times, seds_fnu, windows):
        g = ((np.arange(SAMPLE) + 0.5) * 4096 / SAMPLE).astype(int)
        gx, gy = [v.ravel() for v in np.meshgrid(g, g)]
        s = np.full(gx.size, sca)
        self.sca = sca
        self.sp = m.superpixel(s, gx, gy)
        self.cos = m._cos_theta[self.sp]
        self.d = m.thickness(s, gx, gy, times)                         # (n, T)
        ep = rip._episode(m, times)
        doff = m._d_off[self.sp]
        self.d_off = doff[:, ep] if doff.shape[1] else np.zeros_like(self.d)
        self.episode = ep
        self.gray = m.gray(s, gx, gy, times)                           # (n, T)
        self.bands = {}
        for f in FILTERS:
            lam, w0 = rip.band_grid(f.upper(), sca, m)
            mu, V = core.basis_at(m.wavelength_nm, m._mean, m._modes, lam)
            r = mu[None, :] + m._amp[self.sp] @ V
            fnu = seds_fnu(lam)
            B = {name: window_basis(lam, n, win) for name, (n, win) in windows.items()}
            self.bands[f] = dict(lam=lam, w=w0 * fnu, r=r, B=B, V=V)
        self.amp = m._amp[self.sp]
        self.m, self.core = m, core
        self.leds = None
        mu, V = core.basis_at(m.wavelength_nm, m._mean, m._modes, PHYS_LAM)
        pick = np.linspace(0, self.sp.size - 1, PHYS_N).astype(int)
        self.phys_V = V
        self.phys_r = mu[None, :] + self.amp[pick] @ V                 # (PHYS_N, Lp)

    def set_rcs(self, rcs_times):
        """LED band quadrature (the release's led_bands, no SED) at the RCS epochs used
        by the joint 'modes' variants."""
        m, core = self.m, self.core
        s = np.full(self.sp.size, self.sca)
        g = ((np.arange(SAMPLE) + 0.5) * 4096 / SAMPLE).astype(int)
        gx, gy = [v.ravel() for v in np.meshgrid(g, g)]
        self.d_rcs = m.thickness(s, gx, gy, rcs_times)
        self.leds = []
        for j in range(m.led_weight.shape[0]):
            lam = m.led_nodes_nm[j]
            mu, V = core.basis_at(m.wavelength_nm, m._mean, m._modes, lam)
            self.leds.append(dict(lam=lam, w=m.led_weight[j], mu=mu, V=V))

    def led_response(self, dmode=None):
        """(6, T_rcs) median LED band response (no gray: it cancels in the ratio to
        the release) with mode amplitudes amp + dmode."""
        m, core = self.m, self.core
        amp = self.amp if dmode is None else self.amp + np.asarray(dmode)[None, :]
        out = []
        for b in self.leds:
            rr = b['mu'][None, :] + amp @ b['V']
            P = core.relative_response(rr, b['lam'], self.d_rcs, self.cos, m.wavelength_nm,
                                       m._n, m._kappa, m._b, m._n_ref, m._snell)
            _, _, b_l = core.optics_at(m.wavelength_nm, m._n, m._kappa, m._b, b['lam'])
            W = b['w'][None, :] * rip.no_ice_transmission(core, rr, b_l[None, :])
            out.append(np.nanmedian(np.einsum('plt,pl->pt', P, W) / W.sum(axis=1)[:, None], axis=0))
        return np.array(out)

    def factors(self, k=None, dphi=None, dlnr=None, dmode=None):
        """{filter: (T,) median band factor} with growth scale k (scalar or (T,)) and
        reflectance corrections dphi / dlnr: {window name: coefficients}."""
        m, core = self.m, self.core
        d = self.d if k is None else self.d_off + np.asarray(k) * (self.d - self.d_off)
        out = {}
        for f, b in self.bands.items():
            # bands the window doesn't reach are unchanged when k is not fitted
            if k is None and dmode is None and getattr(self, 'base', None) is not None and not any(
                    np.any(b['B'].get(n, np.zeros(1))) for n in list(dphi or {}) + list(dlnr or {})):
                out[f] = self.base[f]
                continue
            lam, r = b['lam'], b['r']
            if dmode is not None:
                r = r + (np.asarray(dmode)[None, :] @ b['V'])
            ph = np.zeros(lam.size)
            la = np.zeros(lam.size)
            for name, c in (dphi or {}).items():
                ph = ph + np.asarray(c) @ b['B'][name]
            for name, c in (dlnr or {}).items():
                la = la + np.asarray(c) @ b['B'][name]
            rr = r * np.exp(la + 1j * ph)[None, :]
            P = core.relative_response(rr, lam, d, self.cos, m.wavelength_nm, m._n, m._kappa,
                                       m._b, m._n_ref, m._snell)          # (n, L, T)
            _, _, b_l = core.optics_at(m.wavelength_nm, m._n, m._kappa, m._b, lam)
            W = b['w'][None, :] * rip.no_ice_transmission(core, rr, b_l[None, :])
            F = np.einsum('plt,pl->pt', P, W) / W.sum(axis=1)[:, None] * self.gray
            out[f] = np.nanmedian(F, axis=0)
        return out


# --------------------------------------------------------------------------- #
# data
# --------------------------------------------------------------------------- #
def load_residuals(raw_dir, corr_dir):
    """Per SCA x filter x epoch: corrected residual (%), its error, ref epoch, MJD,
    segment; plus {epoch: MJD} for every epoch (segment references included)."""
    import roman_ice_public_plots as rpp
    raw = rpp._trend(raw_dir)
    corr = rpp._trend(corr_dir, mjd_from=raw)
    mjd = rpp.epoch_mjd(raw_dir)
    c = corr[(corr.sca > 0) & (corr.cell_x < 0) & (corr.epoch != corr.ref_epoch)]
    t = c[['filter', 'sca', 'epoch', 'ref_epoch', 'segment', 'pct', 'pct_err']].copy()
    t['mjd'] = t.epoch.map(mjd)
    return t.reset_index(drop=True), mjd


def sca_seds(seds_path, factors_dir):
    """{sca: callable(lam_nm) -> relative F_nu}: median log F_nu over the SCA's stars."""
    z = np.load(seds_path, allow_pickle=True)
    idx = {s: i for i, s in enumerate(z['roman_source_id'])}
    lf = z['logfnu'].astype(float)
    lf[~np.isfinite(lf)] = np.nan
    lam0 = z['lam_um'] * 1e3
    out = {}
    for sca in range(1, 19):
        p = os.path.join(factors_dir, 'parts', f'factors_sca{sca:02d}.parquet')
        ids = pd.read_parquet(p, columns=['roman_source_id']).roman_source_id.unique()
        rows = [idx[s] for s in ids if s in idx]
        med = np.nanmedian(lf[rows], axis=0)

        def f(lam, med=med):
            v = np.interp(np.log(lam), np.log(lam0), med)
            return 10 ** (v - v[v.size // 2])
        out[sca] = f
    return out


# --------------------------------------------------------------------------- #
# variants and fits
# --------------------------------------------------------------------------- #
# name: dict(k='none'|'k1'|'kep'|'ksca', phase=n splines or 0, amp=bool, window=(a, b))
VARIANTS = {
    'base': dict(k='none', phase=0),
    'k1': dict(k='k1', phase=0),
    'kep': dict(k='kep', phase=0),
    'ksca': dict(k='ksca', phase=0),
    'p2': dict(k='none', phase=2),
    'p3': dict(k='none', phase=3),
    'p4': dict(k='none', phase=4),
    'p3amp': dict(k='none', phase=3, amp=True),
    'k1p3': dict(k='k1', phase=3),
    'kepp3': dict(k='kep', phase=3),
    'kscap3': dict(k='ksca', phase=3),
    'null_blue_p3': dict(k='none', phase=3, window=(500.0, 560.0)),
    # bounds study (handoff step 2): the +-1.5 rad fits sat on the bounds
    'p2w': dict(k='none', phase=2, bound=np.pi),
    'p3w': dict(k='none', phase=3, bound=np.pi),
    'p4w': dict(k='none', phase=4, bound=np.pi),
    'p3ampw': dict(k='none', phase=3, amp=True, bound=np.pi, amp_bound=3.0),
    # inside the plan's guard rail: |dphi| <= 0.5 rad, |r| within x/1.35
    'p3g': dict(k='none', phase=3, bound=0.5),
    'p3ampg': dict(k='none', phase=3, amp=True, bound=0.5, amp_bound=0.3),
    # the release's own 10 complex reflectance modes (v3 author's suggestion,
    # 2026-11-02): one shared amplitude shift da (20 real numbers, in units of each
    # mode's rms amplitude), stars + the RCS LED bands (kept at the release's LED
    # response within the RCS noise) jointly; 'm10stars' = stars only
    'm10': dict(k='none', phase=0, modes=10, rcs=True),
    'm10stars': dict(k='none', phase=0, modes=10, rcs=False),
    'm5': dict(k='none', phase=0, modes=5, rcs=True),
    # physical m10 (framework review item 1, 2026-11-07): m10 + a soft penalty, on
    # 480-2340 nm (the blue end no LED sees included), on R = |r|^2 above the
    # release's own max and on |dphi| / |d ln r| beyond phys_bound / phys_amp
    'm10p': dict(k='none', phase=0, modes=10, rcs=True, phys=True, phys_bound=0.5, phys_amp=0.3),
    'm10pl': dict(k='none', phase=0, modes=10, rcs=True, phys=True, phys_bound=1.0, phys_amp=0.5),
}

PHYS_LAM = np.arange(480.0, 2341.0, 20.0)     # penalty grid (nm), inside the model grid 475-2350
PHYS_N = 16                                   # superpixels per SCA in the penalty


def n_params(v, episodes):
    nk = {'none': 0, 'k1': 1, 'kep': len(episodes), 'ksca': 18}[v['k']]
    return nk + v['phase'] * (2 if v.get('amp') else 1) + 2 * v.get('modes', 0)


def unpack(p, v, episodes):
    """(k params, phase coefs, ln|r| coefs or None, mode coefs (2 nm,) or None)."""
    nk = {'none': 0, 'k1': 1, 'kep': len(episodes), 'ksca': 18}[v['k']]
    kp, rest = p[:nk], p[nk:]
    n = v['phase']
    na = n if v.get('amp') else 0
    nm = v.get('modes', 0)
    return (kp, rest[:n], (rest[n:n + na] if v.get('amp') else None),
            (rest[n + na:n + na + 2 * nm] if nm else None))


class Problem:
    def __init__(self, samples, res, mjd, ref_epoch, epochs, mode_rms=None, rcs_sig=None):
        self.samples, self.res = samples, res
        self.mode_rms = mode_rms            # (10,) rms |amplitude| per mode (parameter unit)
        self.rcs_sig = rcs_sig              # (6,) RCS noise per LED (fraction)
        self.led0 = {}
        self.epochs = epochs                      # trend epochs in sample time order
        self.ei = {e: i for i, e in enumerate(epochs)}
        self.ref_i = self.ei[ref_epoch]
        self.base = {}
        for s, smp in samples.items():
            smp.base = None
            self.base[s] = smp.factors()
            smp.base = self.base[s]
        self.episodes = sorted(set(int(e) for smp in samples.values() for e in smp.episode))
        for s, smp in samples.items():
            if smp.leds is not None:
                self.led0[s] = smp.led_response()
        self.r2max = float(max(np.nanmax(np.abs(smp.phys_r) ** 2) for smp in samples.values()))

    def phys_resid(self, p, v):
        """Soft guard rail on the mode shift: zero while R <= the release's max and
        |dphi| <= phys_bound, |d ln|r|| <= phys_amp; steep beyond."""
        dm = self.dmode(unpack(p, v, self.episodes)[3], v)
        out = []
        for smp in self.samples.values():
            r0 = smp.phys_r
            r1 = r0 + (dm[None, :] @ smp.phys_V)
            q = r1 / r0
            out += [np.maximum(np.abs(r1) ** 2 - self.r2max, 0) / 0.01,
                    np.maximum(np.abs(np.angle(q)) - v['phys_bound'], 0) / 0.05,
                    np.maximum(np.abs(np.log(np.abs(q))) - v['phys_amp'], 0) / 0.03]
        return np.concatenate([o.ravel() for o in out])

    def phys_check(self, p, v, out):
        """Report max R, |dphi|, |d ln r| of the fitted shift on the penalty grid,
        in and below 600 nm."""
        dm = self.dmode(unpack(p, v, self.episodes)[3], v)
        R, ph, la = [], [], []
        for smp in self.samples.values():
            r0 = smp.phys_r
            r1 = r0 + (dm[None, :] @ smp.phys_V)
            R.append(np.abs(r1) ** 2)
            ph.append(np.abs(np.angle(r1 / r0)))
            la.append(np.abs(np.log(np.abs(r1 / r0))))
        R, ph, la = (np.concatenate(x) for x in (R, ph, la))
        blue = PHYS_LAM < 600
        out.update(phys_r2_max=float(R.max()), phys_r2_release_max=self.r2max,
                   phys_dphi_max=float(ph.max()), phys_dphi_max_blue=float(ph[:, blue].max()),
                   phys_dlnr_max=float(la.max()), phys_dlnr_max_blue=float(la[:, blue].max()))

    def dmode(self, mp, v):
        if mp is None:
            return None
        nm = v['modes']
        d = np.zeros(self.mode_rms.size, complex)
        d[:nm] = (np.asarray(mp[:nm]) + 1j * np.asarray(mp[nm:])) * self.mode_rms[:nm]
        return d

    def rcs_resid(self, p, v):
        """Change of each SCA's LED band responses (relative to the release, ratio to
        the first RCS epoch) over the RCS noise: the RCS side of the joint fit."""
        dm = self.dmode(unpack(p, v, self.episodes)[3], v)
        out = []
        for s, smp in self.samples.items():
            L = smp.led_response(dm) / self.led0[s]
            q = L / L[:, :1] - 1
            out.append((q[:, 1:] / self.rcs_sig[:, None]).ravel())
        return np.concatenate(out)

    def predict(self, p, v, rows):
        """New corrected residuals (%) for `rows` of the residual table."""
        kp, ph, am, mp = unpack(p, v, self.episodes)
        dm = self.dmode(mp, v)
        win = {'w': (v['phase'], v.get('window', WINDOW))} if v['phase'] else {}
        out = np.empty(len(rows))
        for sca, idx in rows.groupby('sca').groups.items():
            smp = self.samples[sca]
            if v['k'] == 'none':
                k = None
            elif v['k'] == 'k1':
                k = kp[0]
            elif v['k'] == 'kep':
                k = np.array([kp[self.episodes.index(int(e))] for e in smp.episode])
            else:
                k = kp[sca - 1]
            F = smp.factors(k=k, dphi={'w': ph} if v['phase'] else None,
                            dlnr={'w': am} if am is not None else None, dmode=dm)
            F0 = self.base[sca]
            sub = rows.loc[idx]
            for j, (i, r) in enumerate(sub.iterrows()):
                f, e = r['filter'], self.ei[r.epoch]
                R0 = F0[f][e] / F0[f][self.ref_i]
                R = F[f][e] / F[f][self.ref_i]
                out[rows.index.get_loc(i)] = ((1 + r.pct / 100) * R0 / R - 1) * 100
        return out

    def fit(self, v, train):
        from scipy.optimize import least_squares
        npar = n_params(v, self.episodes)
        sig = np.sqrt(train.pct_err ** 2 + FLOOR_PCT ** 2).to_numpy()
        if npar == 0:
            return np.zeros(0), self.predict(np.zeros(0), v, train)
        nm2 = 2 * v.get('modes', 0)
        nk = npar - v['phase'] * (2 if v.get('amp') else 1) - nm2

        def resid(p):
            r = self.predict(p, v, train) / sig
            if v.get('rcs'):
                r = np.r_[r, self.rcs_resid(p, v)]
            return np.r_[r, self.phys_resid(p, v)] if v.get('phys') else r

        if nm2:
            lo, hi = np.full(npar, -3.0), np.full(npar, 3.0)
            sol = least_squares(resid, np.zeros(npar), bounds=(lo, hi), x_scale=0.1, diff_step=1e-3)
            return sol.x, self.predict(sol.x, v, train)

        starts = []
        for ph0 in ([0.0, -0.3, 0.3] if v['phase'] else [0.0]):
            p0 = np.r_[np.ones(nk), np.full(v['phase'], ph0),
                       np.zeros(v['phase'] if v.get('amp') else 0)]
            starts.append(p0)
        if v.get('bound', 1.5) > 1.5:
            # wide bounds: also start from larger offsets and a -1.5 .. +1.5 ramp
            # (the shape the +-1.5 rad fits ended on)
            for ph in ([-1.0], [1.0], list(np.linspace(-1.5, 1.5, v['phase']))):
                p0 = np.r_[np.ones(nk), np.resize(ph, v['phase']),
                           np.zeros(v['phase'] if v.get('amp') else 0)]
                starts.append(p0)
        best = None
        for p0 in starts:
            na = v['phase'] if v.get('amp') else 0
            bp, ba = v.get('bound', 1.5), v.get('amp_bound', v.get('bound', 1.5))
            hi = np.r_[np.full(nk, 1.3), np.full(v['phase'], bp), np.full(na, ba)]
            lo = np.r_[np.full(nk, 0.7), -hi[nk:]]
            p0 = np.clip(p0, lo + 1e-9, hi - 1e-9)
            sol = least_squares(resid, p0, bounds=(lo, hi), x_scale=0.05, diff_step=1e-3)
            if best is None or sol.cost < best.cost:
                best = sol
        return best.x, self.predict(best.x, v, train)


def folds(res):
    """(name, train mask, test mask) for every leave-one-out fold."""
    out = [('all', np.ones(len(res), bool), np.zeros(len(res), bool))]
    for seg in sorted(res.segment.unique()):
        out.append((f'seg{seg}', (res.segment != seg).to_numpy(), (res.segment == seg).to_numpy()))
    for e in sorted(res.epoch.unique()):
        out.append((f'ep:{e}', (res.epoch != e).to_numpy(), (res.epoch == e).to_numpy()))
    for s in range(1, 19):
        out.append((f'sca:{s}', (res.sca != s).to_numpy(), (res.sca == s).to_numpy()))
    for f in FILTERS:
        out.append((f'filt:{f}', (res['filter'] != f).to_numpy(), (res['filter'] == f).to_numpy()))
    return out


_P = None


def _init(args):
    global _P
    _P = build_problem(args)


def build_problem(args):
    m, core, man = rip.load_release(args.version)
    res, mjd = load_residuals(args.raw, args.corr)
    epochs = sorted(set(res.epoch) | set(res.ref_epoch), key=lambda e: mjd[e])
    times = [_utc(mjd[e]) for e in epochs]
    seds = sca_seds(args.seds, args.factors)
    samples = {}
    wins = {(v['phase'], v.get('window', WINDOW)) for v in VARIANTS.values() if v['phase']}
    for sca in range(1, 19):
        smp = Sample(m, core, sca, times, seds[sca], {})
        # spline bases for every (n, window) any variant uses; _set_basis picks one
        smp.bases = {}
        for (n, win) in wins:
            smp.bases[(n, win)] = {f: window_basis(b['lam'], n, win) for f, b in smp.bands.items()}
        samples[sca] = smp
    mode_rms = rcs_sig = None
    if any(VARIANTS[v].get('modes') for v in (args.variants or VARIANTS)):
        ok = np.asarray(m._reportable).astype(bool)
        mode_rms = np.sqrt(np.mean(np.abs(m._amp[ok]) ** 2, axis=0))
        ts = m._timestamps if hasattr(m, '_timestamps') else None
        if ts is None:
            import h5py
            with h5py.File(m.path, 'r') as f:
                ts = [x.decode()[:23] for x in f['deposition/timestamp_utc'][()]]
        idx = np.unique(np.linspace(0, len(ts) - 1, args.rcs_epochs).astype(int))
        rcs_times = [str(ts[i])[:23].replace('+00:00', '') for i in idx]
        for smp in samples.values():
            smp.set_rcs(rcs_times)
        rcs_sig = np.resize(np.asarray(args.rcs_sig_pct, float), 6) / 100
    ref = res.ref_epoch.iloc[0]
    return Problem(samples, res, mjd, ref, epochs, mode_rms, rcs_sig)


def _set_basis(problem, v):
    if not v['phase']:
        return
    key = (v['phase'], v.get('window', WINDOW))
    for smp in problem.samples.values():
        for f, b in smp.bands.items():
            b['B'] = {'w': smp.bases[key][f]}


def run_one(job):
    vname, fname = job
    P = _P
    v = VARIANTS[vname]
    _set_basis(P, v)
    res = P.res
    fl = {n: (tr, te) for n, tr, te in folds(res)}
    tr, te = fl[fname]
    t0 = time.time()
    p, _ = P.fit(v, res[tr])
    pred_te = P.predict(p, v, res[te]) if te.any() else np.zeros(0)
    pred_tr = P.predict(p, v, res[tr])
    out = dict(variant=vname, fold=fname, params=[float(x) for x in p], n_params=len(p),
               seconds=round(time.time() - t0, 1))
    if v.get('modes'):
        rr = P.rcs_resid(p, v).reshape(18, 6, -1) * P.rcs_sig[None, :, None] * 100
        out['rcs_change_rms_pct_per_led'] = np.sqrt(np.mean(rr ** 2, axis=(0, 2))).tolist()
        out['rcs_change_max_pct'] = float(np.max(np.abs(rr)))
        P.phys_check(p, v, out)
    rows = []
    for which, mask, pred in (('train', tr, pred_tr), ('test', te, pred_te)):
        if not mask.any():
            continue
        sub = res[mask].assign(new=pred)
        for f, g in sub.groupby('filter'):
            fb = g.groupby('epoch').new.median()
            rows.append(dict(variant=vname, fold=fname, set=which, filter=f, n=len(g),
                             rms_pct=float(np.sqrt(np.mean(g.new ** 2))),
                             rms_before_pct=float(np.sqrt(np.mean(g.pct ** 2))),
                             field_bias_rms_pct=float(np.sqrt(np.mean(fb ** 2)))))
    out['scores'] = rows
    return out


def run_fit(args):
    os.makedirs(os.path.join(args.out_dir, 'fits'), exist_ok=True)
    P = build_problem(args)
    res = P.res
    res.to_csv(os.path.join(args.out_dir, 'residuals_in.csv'), index=False)
    variants = args.variants or list(VARIANTS)
    fold_names = [n for n, _, _ in folds(res)]
    if args.folds:
        fold_names = [n for n in fold_names if any(n.startswith(x) for x in args.folds)]
    jobs = [(v, f) for v in variants for f in fold_names
            if not (f.startswith('filt:') and VARIANTS[v]['k'] == 'none')]
    _log(f'{len(res)} residual rows, epochs {P.epochs}, episodes {P.episodes}; '
         f'{len(jobs)} fits ({len(variants)} variants x {len(fold_names)} folds)')
    results = []
    with ProcessPoolExecutor(args.workers, initializer=_init, initargs=(args,)) as ex:
        for r in ex.map(run_one, jobs):
            results.append(r)
            if r['fold'] in ('all', 'seg1', 'seg2'):
                _log(f"{r['variant']:14s} {r['fold']:8s} params {np.round(r['params'], 3).tolist()} "
                     f"({r['seconds']} s)")
            with open(os.path.join(args.out_dir, 'fits', f"{r['variant']}__{r['fold'].replace(':', '_').replace(' ', '')}.json"), 'w') as f:
                json.dump(r, f, indent=1)
    sc = pd.DataFrame([row for r in results for row in r['scores']])
    sc.to_csv(os.path.join(args.out_dir, 'fit_scores.csv'), index=False)
    summarize(sc, args.out_dir)
    with open(os.path.join(args.out_dir, 'phase.json'), 'w') as f:
        json.dump(dict(version=args.version, raw=args.raw, corr=args.corr, seds=args.seds,
                       factors=args.factors, floor_pct=FLOOR_PCT, window_nm=WINDOW,
                       sample=SAMPLE, variants={k: VARIANTS[k] for k in variants},
                       folds=fold_names), f, indent=1, default=str)
    return 0


def summarize(sc, out):
    """Cross-validated residual per variant x fold type x filter (test sets pooled)."""
    t = sc[sc.set == 'test'].copy()
    t['fold_type'] = t.fold.str.split(':').str[0].str.replace(r'seg\d', 'seg', regex=True)
    t['sq'] = t.rms_pct ** 2 * t.n
    t['sq0'] = t.rms_before_pct ** 2 * t.n
    g = t.groupby(['variant', 'fold_type', 'filter'])
    cv = pd.DataFrame(dict(cv_rms_pct=np.sqrt(g.sq.sum() / g.n.sum()),
                           before_rms_pct=np.sqrt(g.sq0.sum() / g.n.sum()))).reset_index()
    cv.to_csv(os.path.join(out, 'cv_summary.csv'), index=False)
    for ft in ('seg', 'ep', 'sca', 'filt'):
        u = cv[cv.fold_type == ft].pivot_table(index='variant', columns='filter', values='cv_rms_pct')
        if len(u):
            _log(f'CV rms (%), leave-one-{ft}-out:\n' + u.round(3).to_string())


# --------------------------------------------------------------------------- #
# checks
# --------------------------------------------------------------------------- #
def run_check(args):
    """Zero test (a = 0, k = 1 reproduces roman_ice_public's per-detection factors on
    the same positions) and guard rails (LED band responses with a phase correction)."""
    os.makedirs(args.out_dir, exist_ok=True)
    m, core, man = rip.load_release(args.version)
    rep = {}
    # zero test against roman_ice_public.detection_factors (flat SED) on a grid
    import types
    g = np.arange(100, 4000, 400)
    gx, gy = [v.ravel() for v in np.meshgrid(g, g)]
    det = pd.DataFrame(dict(roman_source_id=['x'] * gx.size, x=gx - 4.0, y=gy - 4.0, sca=5,
                            filter='f062'))
    t = '2026-10-08T03:00'
    ref = rip.detection_factors(m, core, det, np.datetime64(t), rip.SEDs(None))['factor']
    lam, w0 = rip.band_grid('F062', 5, m)
    sp = m.superpixel(np.full(gx.size, 5), gx, gy)
    r = core.reflectance(m._amp[sp], m.wavelength_nm, m._mean, m._modes, lam)
    d = m.thickness(np.full(gx.size, 5), gx, gy, [t])
    P = core.relative_response(r, lam, d, m._cos_theta[sp], m.wavelength_nm, m._n, m._kappa,
                               m._b, m._n_ref, m._snell)
    _, _, b_l = core.optics_at(m.wavelength_nm, m._n, m._kappa, m._b, lam)
    W = w0[None, :] * rip.no_ice_transmission(core, r, b_l[None, :])
    mine = (np.einsum('plt,pl->pt', P, W) / W.sum(1)[:, None])[:, 0] * m.gray(np.full(gx.size, 5), gx, gy, [t])[:, 0]
    rep['zero_test_max_abs'] = float(np.max(np.abs(mine - ref)))
    # guard rail: LED1/LED2 band response with a 0.3 rad bump in the window, at 3 epochs
    if m.led_weight is None:
        raise SystemExit('release has no led_bands')
    for n in (2, 3, 4):
        worst = 0.0
        for j in (0, 1):                                     # LED1, LED2
            lamj, wj = m.led_nodes_nm[j], m.led_weight[j]
            B = window_basis(lamj, n)
            ph = np.full(n, 0.3) @ B
            for t in ('2026-09-28T06:00', '2026-10-08T03:00', '2026-10-27T05:30'):
                dd = m.thickness(np.full(gx.size, 5), gx, gy, [t])
                rr = core.reflectance(m._amp[sp], m.wavelength_nm, m._mean, m._modes, lamj)
                vals = []
                for rx in (rr, rr * np.exp(1j * ph)[None, :]):
                    Pj = core.relative_response(rx, lamj, dd, m._cos_theta[sp], m.wavelength_nm,
                                                m._n, m._kappa, m._b, m._n_ref, m._snell)
                    _, _, bj = core.optics_at(m.wavelength_nm, m._n, m._kappa, m._b, lamj)
                    Wj = wj[None, :] * rip.no_ice_transmission(core, rx, bj[None, :])
                    vals.append(np.einsum('plt,pl->pt', Pj, Wj)[:, 0] / Wj.sum(1))
                worst = max(worst, float(np.max(np.abs(vals[1] / vals[0] - 1))))
        rep[f'led12_max_change_pct_{n}splines_0.3rad'] = worst * 100
    _log(json.dumps(rep, indent=1))
    with open(os.path.join(args.out_dir, 'checks.json'), 'w') as f:
        json.dump(rep, f, indent=1)
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest='cmd', required=True)
    c = sub.add_parser('check')
    c.add_argument('--version', default='v3')
    c.add_argument('--out-dir', required=True)
    f = sub.add_parser('fit')
    f.add_argument('--version', default='v3')
    f.add_argument('--raw', required=True)
    f.add_argument('--corr', required=True)
    f.add_argument('--seds', required=True)
    f.add_argument('--factors', required=True, help='release factors folder (star -> SCA)')
    f.add_argument('--variants', nargs='+')
    f.add_argument('--folds', nargs='+', help='fold name prefixes (all, seg, ep, sca, filt)')
    f.add_argument('--workers', type=int, default=8)
    f.add_argument('--rcs-epochs', type=int, default=30,
                   help="RCS epochs (spread over the release's) for the modes variants")
    f.add_argument('--rcs-sig-pct', type=float, nargs='+', default=[0.05],
                   help='RCS noise per LED (%%), 1 or 6 values')
    f.add_argument('--out-dir', required=True)
    a = ap.parse_args(argv)
    return {'check': run_check, 'fit': run_fit}[a.cmd](a)


if __name__ == '__main__':
    sys.exit(main())
