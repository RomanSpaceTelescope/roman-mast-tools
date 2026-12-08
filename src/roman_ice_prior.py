"""roman-ice --ice-prior: the ice fit with the car-190 RCS ice response model as
a prior.

The public model (ice_response_model / ice_response_core, release h5) was fitted
to the RCS LED spectra. It gives, per 64 x 64-px superpixel, the detector's
complex reflectance r0(lambda) (amplitude AND phase, which the stars alone can't
separate from the rate) and the ice thickness d(t). Here the stars refine it:

    r(lambda) = r0_public(lambda) + delta(lambda)        per superpixel
    d(t)      = d_pub(t_ref) + k (d_pub(t) - d_pub(t_ref))
    change_f  = < S(r, d(t)) / S(r, d(t_ref)) >_f (1 + g_t) - 1

with S the public model's own film response (its n(lambda), Fresnel b,
absorption) at normal incidence (starlight; the RCS sees cos_theta 0.96-0.99),
band-averaged over the per-SCA stpsf throughput x the stars' SED, and the mean
over the region's superpixels. Per region (SCA, or --cell cell) the fit has:

  k         growth scale on the public thickness curve (keeps its rate blocks)
  delta     complex natural cubic spline, Re/Im at --ice-knots knots evenly in
            log lambda (as --ice-substrate spline), shared by the region's
            superpixels, Gaussian prior 0 +- sigma: --ice-prior-sigma IN,OUT,
            IN for knots inside the LED range (LED_UM), OUT outside (red end
            and blue edge, where the RCS says nothing)
  g_t       --ice-prior-gray: one achromatic offset per epoch (not the reference)

least_squares with the prior as extra residuals; errors from the Jacobian, x
sqrt(chi2r) when > 1. --ice-sys-pct (or auto) adds a floor to the trend errors.

Outputs ({prefix}_iceprior_*): rates.csv (k, rate, chi2 per region), model.csv
(every point: data, model, residual, model without the stars' correction),
r0.csv (public and fitted R0 / phase at the knots and per band), fit.json, and
fit.png (data and model per filter, residuals of every region).
"""

import json
import os
import sys

import numpy as np

import roman_ice

DEFAULT_CODE = None   # the car-190 ice-response code folder: pass code_dir or set $ICE_RESPONSE_DIR
LED_UM = (0.60, 1.70)           # RCS LED bands 622-1658 nm (+ half a band)
SIGMA_DEFAULT = (0.01, 0.10)    # prior on Re/Im of delta at a knot, inside / outside LED_UM
SAMPLE_DEFAULT = 16             # superpixels sampled per SCA side (of 64)
K_BOUNDS = (0.0, 3.0)


def _log(msg):
    print(f'[roman_ice_prior] {msg}', file=sys.stderr)


def load_public(h5, code_dir=None):
    """(IceResponseModel, ice_response_core) from the car-190 code folder."""
    code_dir = code_dir or os.environ.get('ICE_RESPONSE_DIR') or DEFAULT_CODE
    if not code_dir:
        raise RuntimeError('set $ICE_RESPONSE_DIR to the car-190 ice-response code folder '
                           '(the one holding ice_response_core.py)')
    if code_dir not in sys.path:
        sys.path.insert(0, code_dir)
    import ice_response_core as core
    from ice_response_model import IceResponseModel
    return IceResponseModel(h5), core


def parse_band_scale(spec):
    """'F184,F213=0.6' -> ({'f184': None, 'f213': 0.6}): None = fitted."""
    out = {}
    for tok in [t.strip() for t in (spec or '').split(',') if t.strip()]:
        f, _, v = tok.partition('=')
        out[f.strip().lower()] = float(v) if v else None
    return out


def fit_band_scales(regs, fits, fitted, floor):
    """One scale per fitted band over every region: weighted least squares
    of data on the unscaled model (fit rows only)."""
    out = {}
    for f in fitted:
        num = den = 0.0
        for (_, _, _, reg), fr in zip(regs, fits):
            r = reg.rows
            m = _fit_rows(r) & (r['filter'] == f).to_numpy()
            if not m.any():
                continue
            w = 1 / (r['pct_err'].to_numpy(float)[m] ** 2 + floor ** 2)
            mu = fr['model_unscaled'][m]
            num += float(np.sum(w * r['pct'].to_numpy(float)[m] * mu))
            den += float(np.sum(w * mu * mu))
        out[f] = num / den if den > 0 else 1.0
    return out


def parse_sigma(spec):
    v = [float(x) for x in str(spec).split(',')]
    return (v[0], v[0]) if len(v) == 1 else (v[0], v[1])


def _mjd_utc(mjd):
    return (np.datetime64('1858-11-17T00:00:00')
            + (np.asarray(mjd, float) * 86400e6).astype('timedelta64[us]'))


def _seds(rows, sed, star_colors, sed_file=None):
    """{group: PivotSED, CompositeSED or None}: 0 = all stars, else the colour
    group's median (stars) or mean of measured SEDs (measured)."""
    groups = sorted(set(rows['group']))
    if sed == 'measured':
        by, info = roman_ice.measured_seds(sed_file, star_colors)
        missing = [g for g in groups if g not in by]
        if missing:
            raise SystemExit(f'[roman_ice_prior] --ice-sed measured: no stars for group(s) {missing}')
        _log('measured SEDs from ' + str(sed_file) + ': ' + '; '.join(
            f'{g}: {info[g]["n_stars"]} stars, {info[g]["n_measured"]} measured '
            f'({info[g]["n_xp"]} Gaia XP)' for g in groups))
        return {g: by[g] for g in groups}
    if sed != 'stars':
        return {g: None for g in groups}
    import pandas as pd
    by, _ = roman_ice.star_seds(star_colors)
    s = pd.read_csv(star_colors)
    fs = [f for f in roman_ice.SED_FILTERS if f'mag_{f.lower()}' in s]
    cols = [f'mag_{f.lower()}' for f in fs]
    s = s[s[cols].notna().all(axis=1) & s['color_group'].gt(0)]
    m = s[cols].sub(s['mag_f158'], axis=0).median()
    by[0] = roman_ice.PivotSED([roman_ice.PIVOT_UM[f] for f in fs], m.to_numpy(float))
    return {g: by[g] for g in groups}


class Region:
    """One SCA or cell: its superpixels, per-filter band grids and public terms."""

    def __init__(self, pm, core, rows, sca, box, seds, n_knots, sample):
        self.rows = rows.reset_index(drop=True)
        self.core, self.pm = core, pm
        x0, x1, y0, y1 = box
        step = max((x1 - x0) // sample, pm.superpixel_px)
        gx, gy = np.meshgrid(np.arange(x0 + step // 2, x1, step), np.arange(y0 + step // 2, y1, step))
        gx, gy = gx.ravel(), gy.ravel()
        s = np.full(gx.size, sca)
        ok = pm.quality(s, gx, gy)['reportable']
        if not ok.any():
            ok[:] = True
        sp = pm.superpixel(s[ok], gx[ok], gy[ok])
        self.sp, self.n_sp = sp, sp.size
        lo, hi = pm.wavelength_nm[0], pm.wavelength_nm[-1]
        self.bands = {}
        for f, t in self.rows.groupby('filter'):
            lam_um, w0 = roman_ice.band_weights(f.upper(), sca)
            keep = (lam_um * 1e3 >= lo) & (lam_um * 1e3 <= hi)
            lam_um, w0 = lam_um[keep], w0[keep]
            lam = lam_um * 1e3
            r0 = core.reflectance(pm._amp[sp], pm.wavelength_nm, pm._mean, pm._modes, lam)
            n_l, kap, b_l = core.optics_at(pm.wavelength_nm, pm._n, pm._kappa, pm._b, lam)
            kw, ka = core.wavenumbers(lam, n_l, kap, np.ones(1), pm._n_ref, False)
            # every epoch of this filter (each group has the same epochs)
            ep = t.drop_duplicates('epoch').sort_values('mjd')
            d = core.thickness(pm.hours(_mjd_utc(ep['mjd'].to_numpy())), pm._log_a[sp],
                               pm._d_off[sp], pm._t_epoch, pm._episode, pm._blocks,
                               pm._mult, pm._tau, pm._offset_episodes)
            i0 = int(np.flatnonzero(ep['epoch'].to_numpy() == ep['ref_epoch'].iloc[0])[0])
            w = {}
            for g in sorted(set(t['group'])):
                wg = w0 * (seds[g](lam_um) if seds[g] is not None else 1.0)
                w[g] = wg / wg.sum()
            self.bands[f] = dict(lam_um=lam_um, r0=r0, kw=kw[0], ka=ka[0], b=b_l, d=d, i0=i0,
                                 epochs=list(ep['epoch']), mjd=ep['mjd'].to_numpy(), w=w,
                                 basis=roman_ice.spline_basis(n_knots, lam_um))
        # public rate over the trend's span (nm/day), for k -> rate
        tt = _mjd_utc([self.rows['mjd'].min(), self.rows['mjd'].max()])
        dd = core.thickness(pm.hours(tt), pm._log_a[sp], pm._d_off[sp], pm._t_epoch,
                            pm._episode, pm._blocks, pm._mult, pm._tau, pm._offset_episodes)
        span = float(np.diff(self.rows['mjd'].agg(['min', 'max']).to_numpy())[0])
        self.public_rate = float(np.median(dd[:, 1] - dd[:, 0]) / span) if span > 0 else np.nan
        self.d_ref = float(np.median(dd[:, 0]))
        self.epochs = sorted(set(self.rows['epoch']) - {self.rows['ref_epoch'].iloc[0]},
                             key=lambda e: self.rows.loc[self.rows.epoch == e, 'mjd'].min())

    def spectrum(self, k, delta, lam_um, mjd_ref, mjd_last):
        """Monochromatic % change between mjd_ref and mjd_last at lam_um
        (inside the public model's range), mean over the region's superpixels."""
        pm, core = self.pm, self.core
        lam = lam_um * 1e3
        r0 = core.reflectance(pm._amp[self.sp], pm.wavelength_nm, pm._mean, pm._modes, lam)
        r = r0 + (roman_ice.spline_basis(len(delta), lam_um) @ delta)[None, :]
        n_l, kap, b_l = core.optics_at(pm.wavelength_nm, pm._n, pm._kappa, pm._b, lam)
        kw, ka = core.wavenumbers(lam, n_l, kap, np.ones(1), pm._n_ref, False)
        d = core.thickness(pm.hours(_mjd_utc(np.array([mjd_ref, mjd_last]))), pm._log_a[self.sp],
                           pm._d_off[self.sp], pm._t_epoch, pm._episode, pm._blocks, pm._mult,
                           pm._tau, pm._offset_episodes)
        d = d[:, :1] + k * (d - d[:, :1])
        S = core.film_response(r, kw[0], ka[0], np.broadcast_to(b_l, r.shape), d)
        return 100 * (np.mean(S[:, :, 1] / S[:, :, 0], axis=0) - 1), \
            float(np.median(d[:, 0])), float(np.median(d[:, 1]))

    def predict(self, k, delta, gray=None, scaled=True):
        """% change per row of self.rows; scaled: × the band scales in
        self.scale (filter -> s; --ice-prior-band-scale), else the public
        model's own change."""
        out = np.zeros(len(self.rows))
        for f, B in self.bands.items():
            r = B['r0'] + (B['basis'] @ delta)[None, :]
            d = B['d'][:, [B['i0']]] + k * (B['d'] - B['d'][:, [B['i0']]])
            S = self.core.film_response(r, B['kw'], B['ka'], np.broadcast_to(B['b'], r.shape), d)
            # S(d)/S(0); the change since t_ref is the ratio of the two
            for g, w in B['w'].items():
                band = np.einsum('slt,l->st', S, w)
                ch = np.mean(band / band[:, [B['i0']]], axis=0)
                sel = (self.rows['filter'] == f) & (self.rows['group'] == g)
                idx = np.flatnonzero(sel)
                pos = [B['epochs'].index(e) for e in self.rows.loc[sel, 'epoch']]
                out[idx] = ch[pos]
        out = out - 1
        if scaled and getattr(self, 'scale', None):
            out = out * self.rows['filter'].map(self.scale).fillna(1.0).to_numpy(float)
        if gray is not None:
            gmap = dict(zip(self.epochs, gray))
            out = (1 + out) * (1 + np.array([gmap.get(e, 0.0) for e in self.rows['epoch']])) - 1
        return out * 100


def knot_um(n_knots):
    return np.geomspace(roman_ice.SPLINE_UM[1], roman_ice.SPLINE_UM[0], n_knots)


def _fit_rows(rows, skip_filters=()):
    """Rows the fit uses: not the reference epoch, not held out, not in
    skip_filters (bands whose scale is fitted: they set their scale, not k)."""
    use = (rows['epoch'] != rows['ref_epoch']).to_numpy().copy()
    if 'held_out' in rows:
        use &= ~rows['held_out'].to_numpy(bool)
    if len(skip_filters):
        use &= ~rows['filter'].isin(list(skip_filters)).to_numpy()
    return use


def holdout_mask(tr, spec):
    """Rows matching any comma-separated token of spec: an epoch label
    ('EP4 P1') or a filter ('F213')."""
    m = np.zeros(len(tr), bool)
    for tok in [t.strip() for t in (spec or '').split(',') if t.strip()]:
        hit = (tr['epoch'] == tok) | (tr['filter'].str.lower() == tok.lower())
        if not hit.any():
            raise SystemExit(f'[roman_ice_prior] --ice-prior-holdout {tok!r} matches no epoch '
                             f'or filter')
        m |= hit.to_numpy()
    return m


def fit_region(reg, n_knots, sigma, fit_gray, sys_pct):
    from scipy.optimize import least_squares
    lam_k = knot_um(n_knots)
    inside = (lam_k >= LED_UM[0]) & (lam_k <= LED_UM[1])
    sig = np.where(inside, sigma[0], sigma[1])
    free = sig > 0                       # knots with σ = 0 keep δr0 = 0
    n_free = int(free.sum())
    fixed_delta = n_free == 0
    n_g = len(reg.epochs) if fit_gray else 0
    y = reg.rows['pct'].to_numpy(float)
    use = _fit_rows(reg.rows, getattr(reg, 'scale_fitted', ()))
    e = np.where(use, np.hypot(reg.rows['pct_err'].to_numpy(float), sys_pct), 1.0)   # ref rows: 0

    def unpack(p):
        k = p[0]
        if fixed_delta:
            delta = np.zeros(n_knots, complex)
            g = p[1:1 + n_g]
        else:
            delta = np.zeros(n_knots, complex)
            delta[free] = p[1:1 + n_free] + 1j * p[1 + n_free:1 + 2 * n_free]
            g = p[1 + 2 * n_free:]
        return k, delta, (g / 100 if n_g else None)

    def resid(p):
        k, delta, g = unpack(p)
        m = reg.predict(k, delta, g)
        r = ((y - m) / e)[use]
        if fixed_delta:
            return r
        return np.concatenate([r, delta.real[free] / sig[free], delta.imag[free] / sig[free]])

    p0 = np.concatenate([[1.0], np.zeros(2 * n_free), np.zeros(n_g)])
    lo = np.full(p0.size, -np.inf)
    hi = np.full(p0.size, np.inf)
    lo[0], hi[0] = K_BOUNDS
    sol = least_squares(resid, p0, bounds=(lo, hi), x_scale='jac')
    n_data = int(use.sum())
    chi2_data = float(np.sum(resid(sol.x)[:n_data] ** 2))
    dof = max(n_data - p0.size + 2 * n_free, 1)   # prior = data
    chi2r = chi2_data / dof
    try:
        cov = np.linalg.inv(sol.jac.T @ sol.jac) * max(1.0, chi2r)
        err = np.sqrt(np.diag(cov))
    except np.linalg.LinAlgError:
        err = np.full(p0.size, np.nan)
    k, delta, g = unpack(sol.x)
    # for the --ice-sys-pct auto floor: data points less the parameters without a prior
    dof_data = max(n_data - 1 - n_g, 1)
    return dict(p=sol.x, err=err, k=k, k_err=err[0], delta=delta, gray=g, chi2=chi2_data,
                n=n_data, dof=dof, dof_data=dof_data, chi2r=chi2r, model=reg.predict(k, delta, g),
                model_public=reg.predict(1.0, np.zeros(n_knots, complex), None, scaled=False),
                model_unscaled=reg.predict(k, delta, g, scaled=False),
                sigma=sig)


def _regions(tr, cell):
    """[(sca, cell_x, cell_y, rows, box)]: per SCA, or per cell when the table has them."""
    out = []
    if cell and (tr['cell_x'] >= 0).any():
        t = tr[(tr['cell_x'] >= 0) & (tr['sca'] > 0)]
        for (sca, cx, cy), d in t.groupby(['sca', 'cell_x', 'cell_y']):
            out.append((int(sca), int(cx), int(cy), d,
                        (cx * cell, (cx + 1) * cell, cy * cell, (cy + 1) * cell)))
    else:
        t = tr[(tr['cell_x'] < 0) & (tr['sca'] > 0)]
        for sca, d in t.groupby('sca'):
            out.append((int(sca), -1, -1, d, (0, 4096, 0, 4096)))
    return out


def band_r0(reg, delta):
    """{filter: (public R0, fitted R0)} band means of |r|^2 (flat weights)."""
    res = {}
    for f, B in reg.bands.items():
        w = next(iter(B['w'].values()))
        r = B['r0'] + (B['basis'] @ delta)[None, :]
        res[f] = (float(np.mean(np.abs(B['r0']) ** 2 @ w)), float(np.mean(np.abs(r) ** 2 @ w)))
    return res


def run(tr, out, *, h5=None, code_dir=None, cell=None, n_knots=8, sigma=SIGMA_DEFAULT,
        fit_gray=False, sys_pct=0.0, sed='flat', sed_stars=None, sed_file=None,
        sample=SAMPLE_DEFAULT,
        title='', holdout=None, band_scale=None):
    import pandas as pd
    pm, core = load_public(h5, code_dir)
    _log(f'{pm!r}')
    tr = tr.copy()
    if 'segment' in tr:
        tr = tr[tr['segment'] == 1]
    tr['group'] = tr['color_group'].astype(int) if 'color_group' in tr else 0
    tr['held_out'] = holdout_mask(tr, holdout)
    if tr['held_out'].any():
        if fit_gray and tr.groupby('epoch')['held_out'].all().any():
            raise SystemExit('[roman_ice_prior] --ice-prior-gray with a held-out epoch: its '
                             'gray offset has no data')
        _log(f'holding out {int(tr["held_out"].sum())} of {len(tr)} trend points '
             f'({holdout}): predicted, not fitted')
    seds = _seds(tr, sed, sed_stars, sed_file)
    t_last = (np.datetime64(core._datetime64_utc(pm.t_last_utc)) - np.datetime64('1858-11-17')) \
        / np.timedelta64(1, 'D')
    late = tr.loc[tr['mjd'] > t_last, 'epoch'].unique()
    if len(late):
        _log(f'epochs after the release\'s last RCS epoch ({pm.t_last_utc[:16]}), on its '
             f'extrapolated rate: {", ".join(late)}')
    auto = sys_pct == 'auto'
    floor = 0.0 if auto else float(sys_pct)
    regs = [(sca, cx, cy, Region(pm, core, d, sca, box, seds, n_knots, sample))
            for sca, cx, cy, d, box in _regions(tr, cell)]
    _log(f'{len(regs)} regions, {n_knots} knots, prior sigma {sigma[0]:g} inside '
         f'{LED_UM[0]}-{LED_UM[1]} um / {sigma[1]:g} outside, gray {fit_gray}, SED {sed}')
    scales = parse_band_scale(band_scale)
    fitted = [f for f, v in scales.items() if v is None]
    cur = {f: (1.0 if v is None else v) for f, v in scales.items()}
    for it in range(4 if auto else 1):
        for j in range(6 if fitted else 1):
            for _, _, _, reg in regs:
                reg.scale, reg.scale_fitted = cur, fitted
            fits = [fit_region(reg, n_knots, sigma, fit_gray, floor) for _, _, _, reg in regs]
            if not fitted:
                break
            new_s = fit_band_scales(regs, fits, fitted, floor)
            _log('band scales: ' + ', '.join(f'{f.upper()} {v:.4f}' for f, v in new_s.items()))
            done = all(abs(new_s[f] - cur[f]) < 1e-3 for f in fitted)
            cur = {**cur, **new_s}
            if done:
                break
        if not auto:
            break
        res = np.concatenate([(f['model'] - reg.rows['pct'].to_numpy())[_fit_rows(reg.rows)]
                              for f, (_, _, _, reg) in zip(fits, regs)])
        err = np.concatenate([reg.rows['pct_err'].to_numpy()[_fit_rows(reg.rows)]
                              for _, _, _, reg in regs])
        dof = sum(f['dof_data'] for f in fits)
        if fitted:      # the scaled bands' rows are in res too, less one per scale
            dof += sum(int((_fit_rows(reg.rows) & reg.rows['filter'].isin(fitted).to_numpy())
                           .sum()) for _, _, _, reg in regs) - len(fitted)
        new = roman_ice.sys_floor(res, err, dof)
        _log(f'sys-pct auto, pass {it + 1}: floor {floor:.3f} -> {new:.3f} %')
        if abs(new - floor) < 0.005:
            floor = new
            break
        floor = new
    rate_rows, model_rows, r0_rows = [], [], []
    lam_k = knot_um(n_knots)
    for (sca, cx, cy, reg), f in zip(regs, fits):
        rate_rows.append(dict(sca=sca, cell_x=cx, cell_y=cy, k=f['k'], k_err=f['k_err'],
                              public_rate_nm_day=reg.public_rate,
                              rate_nm_day=f['k'] * reg.public_rate,
                              rate_err=f['k_err'] * reg.public_rate, d_ref_public_nm=reg.d_ref,
                              chi2=f['chi2'], n_points=f['n'], chi2r=f['chi2r'],
                              n_superpixels=reg.n_sp,
                              **({f'gray_{e.replace(" ", "_")}': 100 * g for e, g in
                                  zip(reg.epochs, f['gray'])} if f['gray'] is not None else {})))
        rr = reg.rows
        model_rows.append(pd.DataFrame(dict(
            group=rr['group'], filter=rr['filter'], sca=sca, cell_x=cx, cell_y=cy,
            epoch=rr['epoch'], mjd=rr['mjd'], data_pct=rr['pct'], data_err=rr['pct_err'],
            model_pct=f['model'], resid_pct=rr['pct'].to_numpy() - f['model'],
            model_public_pct=f['model_public'], sed=sed, held_out=rr['held_out'].to_numpy(),
            model_label='public model v1 as prior, refit to the stars')))
        # public r0 at the knots: mean over the region's superpixels
        pm_r0k = core.reflectance(pm._amp[reg.sp], pm.wavelength_nm, pm._mean, pm._modes,
                                  np.clip(lam_k * 1e3, pm.wavelength_nm[0],
                                          pm.wavelength_nm[-1])).mean(axis=0)
        for j, lk in enumerate(lam_k):
            r0_rows.append(dict(sca=sca, cell_x=cx, cell_y=cy, kind='knot', lam_um=lk,
                                filter='', prior_sigma=f['sigma'][j],
                                delta_re=f['delta'][j].real, delta_im=f['delta'][j].imag,
                                delta_err_re=f['err'][1 + j] if len(f['err']) > 1 + j else np.nan,
                                r0_public_mean_re=pm_r0k[j].real, r0_public_mean_im=pm_r0k[j].imag,
                                R0_public=abs(pm_r0k[j]) ** 2,
                                R0_fit=abs(pm_r0k[j] + f['delta'][j]) ** 2))
        for filt, (rp, rf) in band_r0(reg, f['delta']).items():
            r0_rows.append(dict(sca=sca, cell_x=cx, cell_y=cy, kind='band', filter=filt,
                                R0_public=rp, R0_fit=rf))
    rates = pd.DataFrame(rate_rows)
    model = pd.concat(model_rows, ignore_index=True)
    r0 = pd.DataFrame(r0_rows)
    rates.to_csv(out('iceprior_rates.csv'), index=False)
    model.to_csv(out('iceprior_model.csv'), index=False)
    r0.to_csv(out('iceprior_r0.csv'), index=False)
    ok = (model['epoch'] != tr['ref_epoch'].iloc[0]) & ~model['held_out']
    ho = model[model['held_out'] & (model['epoch'] != tr['ref_epoch'].iloc[0])]
    rms = lambda c: model[ok].groupby('filter')[c].apply(lambda v: float(np.sqrt(np.mean(v ** 2))))  # noqa: E731
    summary = dict(
        h5=str(pm.path), release=pm.version, n_knots=n_knots, sigma_in=sigma[0],
        sigma_out=sigma[1], led_um=LED_UM, gray=fit_gray, sed=sed, sed_file=sed_file,
        sys_pct=floor,
        sys_pct_auto=auto, normal_incidence=True, n_regions=len(regs),
        k_median=float(rates['k'].median()), rate_median=float(rates['rate_nm_day'].median()),
        chi2r_total=float(rates['chi2'].sum() / sum(f['dof'] for f in fits)),
        rms_resid_pct=rms('resid_pct').round(4).to_dict(),
        rms_resid_public_pct=(model[ok].assign(x=model['data_pct'] - model['model_public_pct'])
                              .groupby('filter').x.apply(lambda v: float(np.sqrt(np.mean(v ** 2))))
                              .round(4).to_dict()),
        holdout=holdout or '',
        band_scale={f.upper(): round(float(v), 5) for f, v in cur.items()},
        band_scale_fitted=[f.upper() for f in fitted],
        rms_heldout_pct=(ho.groupby('filter')['resid_pct'].apply(
            lambda v: float(np.sqrt(np.mean(v ** 2)))).round(4).to_dict()),
        rms_heldout_public_pct=(ho.assign(x=ho['data_pct'] - ho['model_public_pct'])
                                .groupby('filter').x.apply(lambda v: float(np.sqrt(np.mean(v ** 2))))
                                .round(4).to_dict()))
    if len(ho):
        print('held-out rms (% of flux), public as is -> refit prediction:')
        print(pd.DataFrame({'public': summary['rms_heldout_public_pct'],
                            'refit': summary['rms_heldout_pct']}).round(3).to_string())
    with open(out('iceprior_fit.json'), 'w') as fh:
        json.dump(summary, fh, indent=1)
    plot_fit(model, rates, out('iceprior_fit.png'), title=title, ref=tr['ref_epoch'].iloc[0])
    spec = spectra(pm, regs, [(f['k'], f['delta']) for f in fits])
    spec.to_csv(out('iceprior_spectrum.csv'), index=False, float_format='%.5f')
    plot_spectrum(model, spec, out('iceprior_spectrum.png'), title=title)
    plot_spectrum_resid(model, out('iceprior_spectrum_resid.png'), title=title)
    for p in ('rates.csv', 'model.csv', 'r0.csv', 'fit.json', 'fit.png', 'spectrum.csv',
              'spectrum.png', 'spectrum_resid.png'):
        _log(f'wrote {out("iceprior_" + p)}')
    with pd.option_context('display.width', 200):
        print(rates.round(4).to_string(index=False))
    print('rms resid per filter (% of flux), public model as is -> refit:')
    print(pd.DataFrame({'public': summary['rms_resid_public_pct'],
                        'refit': summary['rms_resid_pct']}).round(3).to_string())
    print(f"k median {summary['k_median']:.3f}, rate median {summary['rate_median']:.2f} nm/day, "
          f"chi2r {summary['chi2r_total']:.2f} (floor {floor:.3f} %)")
    return summary


def spectra(pm, regs, params, step_um=0.005):
    """Per region: monochromatic % change from the reference to the last epoch,
    refit (k, delta) and public as is, on a 5 nm grid over the public range."""
    import pandas as pd
    lo, hi = pm.wavelength_nm[0] / 1e3, pm.wavelength_nm[-1] / 1e3
    lam = np.clip(np.arange(lo, hi + step_um / 2, step_um), lo, hi)
    out = []
    for (sca, cx, cy, reg), (k, delta) in zip(regs, params):
        rr = reg.rows
        t_ref = float(rr.loc[rr['epoch'] == rr['ref_epoch'], 'mjd'].min())
        t_last = float(rr['mjd'].max())
        fit, d0, d1 = reg.spectrum(k, delta, lam, t_ref, t_last)
        pub, _, _ = reg.spectrum(1.0, np.zeros_like(delta), lam, t_ref, t_last)
        out.append(pd.DataFrame(dict(sca=sca, cell_x=cx, cell_y=cy, lam_um=lam, pct_fit=fit,
                                     pct_public=pub, d_ref_nm=d0, d_last_nm=d1,
                                     days=t_last - t_ref)))
    return pd.concat(out, ignore_index=True)


def _spectrum_panel(ax, sp, last, *, label=True, fs=9):
    ax.plot(sp.lam_um, sp.pct_public, '--', color='0.55', lw=0.9, label='public as is')
    ax.plot(sp.lam_um, sp.pct_fit, '-', color='0.15', lw=1.1, label='monochromatic')
    for a in last.itertuples():
        x = roman_ice.PIVOT_UM[a.filter.upper()]
        ax.errorbar(x, a.data, a.err, fmt='s', color='C0', ms=4, capsize=2, zorder=5)
        ax.plot(x, a.model, 'o', mfc='none', color='#e5a039', ms=8, mew=1.3, zorder=6)
    ax.axhline(0, color='k', lw=0.6)
    ax.grid(alpha=0.3)
    if label:
        ax.text(0.03, 0.04, 'line: monochromatic (dashed: public as is)\nsquare: measured\n'
                'ring: band model', transform=ax.transAxes, fontsize=fs - 1, va='bottom')


def _last_points(d):
    """Per filter at its last epoch: median data / model and data error over rows."""
    last = d[d['mjd'] == d.groupby('filter')['mjd'].transform('max')]
    return last.groupby('filter').agg(data=('data_pct', 'median'), model=('model_pct', 'median'),
                                      err=('data_err', 'median')).reset_index()


def plot_spectrum(model, spec, path, *, title=''):
    """Change vs wavelength at the last epoch: field (median over regions) and,
    for per-SCA fits, one panel per SCA."""
    import matplotlib.pyplot as plt
    per_sca = (spec['cell_x'] < 0).all()
    scas = sorted(spec['sca'].unique()) if per_sca else []
    ncol = 6
    nrow = 1 + -(-len(scas) // ncol)
    fig = plt.figure(figsize=(2.6 * ncol, 3.2 + 2.2 * (nrow - 1)))
    gs = fig.add_gridspec(nrow, ncol, height_ratios=[1.6] + [1] * (nrow - 1))
    ax = fig.add_subplot(gs[0, 1:ncol - 1])
    field = spec.groupby('lam_um')[['pct_fit', 'pct_public']].median().reset_index()
    _spectrum_panel(ax, field, _last_points(model))
    d0, d1, days = (spec.groupby(['sca', 'cell_x', 'cell_y']).first()[c].median()
                    for c in ('d_ref_nm', 'd_last_nm', 'days'))
    ax.set_title(f'field (median over {spec.groupby(["sca", "cell_x", "cell_y"]).ngroups} '
                 f'regions): ice {d0:.1f} -> {d1:.1f} nm in {days:.1f} d', fontsize=10)
    ax.set_xlabel('wavelength (um)', fontsize=9)
    ax.set_ylabel('change at last epoch (%)', fontsize=9)
    lims = ax.get_ylim()
    for i, s in enumerate(scas):
        a = fig.add_subplot(gs[1 + i // ncol, i % ncol])
        sp = spec[spec['sca'] == s]
        _spectrum_panel(a, sp, _last_points(model[model['sca'] == s]), label=False)
        a.set_ylim(lims)
        a.set_title(f'WFI{s:02d}: {sp.d_ref_nm.iloc[0]:.0f} -> {sp.d_last_nm.iloc[0]:.0f} nm',
                    fontsize=8)
        a.tick_params(labelsize=7)
    fig.suptitle(f'{title}: change vs wavelength at the last epoch (public model as prior)',
                 fontsize=11)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def plot_spectrum_resid(model, path, *, title=''):
    """Data − band model of the refit vs wavelength at the last epoch, field
    (median over regions) + one panel per SCA."""
    import matplotlib.pyplot as plt

    def pts(d):
        last = d[d['mjd'] == d.groupby('filter')['mjd'].transform('max')]
        return last.groupby('filter').agg(res=('resid_pct', 'median'),
                                          err=('data_err', 'median')).reset_index()

    def panel(ax, p, fs=9):
        x = np.array([roman_ice.PIVOT_UM[f.upper()] for f in p['filter']])
        ax.errorbar(x, p['res'], p['err'], fmt='s', color='C0', ms=4, capsize=2)
        ax.axhline(0, color='k', lw=0.6)
        ax.grid(alpha=0.3)
        ax.set_xlim(0.45, 2.35)
        ax.text(0.03, 0.04, f'rms {np.sqrt(np.mean(p["res"] ** 2)):.2f} %',
                transform=ax.transAxes, fontsize=fs - 1, va='bottom')

    def lim(ps):
        v = np.concatenate([np.abs(np.r_[p['res'] + p['err'], p['res'] - p['err']]) for p in ps])
        return max(0.1, float(np.nanmax(v))) * 1.15

    per_sca = (model['cell_x'] < 0).all()
    scas = sorted(model['sca'].unique()) if per_sca else []
    ncol = 6
    nrow = 1 + -(-len(scas) // ncol)
    fig = plt.figure(figsize=(2.6 * ncol, 3.2 + 2.2 * (nrow - 1)))
    gs = fig.add_gridspec(nrow, ncol, height_ratios=[1.6] + [1] * (nrow - 1))
    ax = fig.add_subplot(gs[0, 1:ncol - 1])
    field = pts(model)
    panel(ax, field)
    ax.set_ylim(-lim([field]), lim([field]))
    ax.set_title(f'field (median over {model.groupby(["sca", "cell_x", "cell_y"]).ngroups} '
                 f'regions)', fontsize=10)
    ax.set_xlabel('wavelength (um)', fontsize=9)
    ax.set_ylabel('data − band model\nat last epoch (%)', fontsize=9)
    allp = [pts(model[model['sca'] == s]) for s in scas]
    yl = lim(allp) if allp else None
    for i, (s, p) in enumerate(zip(scas, allp)):
        a = fig.add_subplot(gs[1 + i // ncol, i % ncol])
        panel(a, p, fs=8)
        a.set_ylim(-yl, yl)
        a.set_title(f'WFI{s:02d}', fontsize=8)
        a.tick_params(labelsize=7)
    fig.suptitle(f'{title}: refit residuals vs wavelength at the last epoch '
                 f'(public model as prior)', fontsize=11)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def replot(fit_dir, trend_csv, *, h5=None, code_dir=None, star_colors=None, sample=None,
           sed_file=None):
    """iceprior_spectrum.{csv,png} for a finished fit folder (k from the rates,
    delta from the r0 knots; settings from the fit json), no refit."""
    import glob
    import pandas as pd
    js = glob.glob(os.path.join(fit_dir, '*_iceprior_fit.json'))[0]
    prefix = js[:-len('fit.json')]
    with open(js) as fh:
        summ = json.load(fh)
    pm, core = load_public(h5 or summ['h5'], code_dir)
    rates = pd.read_csv(prefix + 'rates.csv')
    r0 = pd.read_csv(prefix + 'r0.csv')
    model = pd.read_csv(prefix + 'model.csv')
    tr = pd.read_csv(trend_csv)
    if 'segment' in tr:
        tr = tr[tr['segment'] == 1]
    tr['group'] = tr['color_group'].astype(int) if 'color_group' in tr else 0
    seds = _seds(tr, summ.get('sed', 'flat'), star_colors, sed_file or summ.get('sed_file'))
    cell = (rates['cell_x'] >= 0).any()
    n_knots = int(summ['n_knots'])
    sample = sample or (8 if cell else SAMPLE_DEFAULT)
    cellpx = None
    if cell:
        cellpx = 4096 // int(tr.loc[tr['cell_x'] >= 0, 'cell_x'].max() + 1)
    regs, params = [], []
    for sca, cx, cy, d, box in _regions(tr, cellpx):
        r = rates[(rates.sca == sca) & (rates.cell_x == cx) & (rates.cell_y == cy)]
        kn = r0[(r0.sca == sca) & (r0.cell_x == cx) & (r0.cell_y == cy) & (r0.kind == 'knot')]
        if r.empty or len(kn) != n_knots:
            continue
        regs.append((sca, cx, cy, Region(pm, core, d, sca, box, seds, n_knots, sample)))
        params.append((float(r['k'].iloc[0]),
                       kn['delta_re'].to_numpy() + 1j * kn['delta_im'].to_numpy()))
    spec = spectra(pm, regs, params)
    spec.to_csv(prefix + 'spectrum.csv', index=False, float_format='%.5f')
    title = os.path.basename(prefix).rstrip('_').replace('_iceprior', '')
    plot_spectrum(model, spec, prefix + 'spectrum.png', title=title)
    plot_spectrum_resid(model, prefix + 'spectrum_resid.png', title=title)
    _log(f'wrote {prefix}spectrum.csv, {prefix}spectrum.png, {prefix}spectrum_resid.png')


def plot_fit(model, rates, path, *, title='', ref='EP3 P1'):
    import matplotlib.pyplot as plt
    m = model.copy()
    m['day'] = m['mjd'] - m['mjd'].min()
    filters = sorted(m['filter'].unique(), key=lambda f: int(f[1:]))
    fig, axs = plt.subplots(3, len(filters), figsize=(2.6 * len(filters), 8.5), sharex=True,
                            gridspec_kw=dict(height_ratios=[2, 1, 1.4]))
    axs = np.atleast_2d(axs)
    cmap = plt.get_cmap('tab20')
    for j, f in enumerate(filters):
        d = m[m['filter'] == f]
        fd = d.groupby('epoch').agg(day=('day', 'median'), data=('data_pct', 'median'),
                                    model=('model_pct', 'median'),
                                    pub=('model_public_pct', 'median'),
                                    res=('resid_pct', 'median')).sort_values('day')
        a = axs[0, j]
        a.plot(fd.day, fd.data, 'o', color='C0', label='data (median)')
        a.plot(fd.day, fd.pub, '--', color='0.5', label='public model as is')
        a.plot(fd.day, fd.model, '-', color='C3', label='refit with prior')
        a.set_title(f.upper())
        a.grid(alpha=0.3)
        b = axs[1, j]
        b.plot(fd.day, fd.data - fd.pub, 'o--', color='0.5', ms=3)
        b.plot(fd.day, fd.res, 'o-', color='C3', ms=3)
        b.axhline(0, color='k', lw=0.7)
        b.grid(alpha=0.3)
        c = axs[2, j]
        for i, ((sca, cx, cy), s) in enumerate(d.groupby(['sca', 'cell_x', 'cell_y'])):
            s = s.groupby('epoch').agg(day=('day', 'median'), res=('resid_pct', 'median'))
            s = s.sort_values('day')
            c.plot(s.day, s.res, '-', lw=0.8, color=cmap((sca - 1) % 20), alpha=0.8)
        c.axhline(0, color='k', lw=0.7)
        rms = np.sqrt(np.mean(d.loc[d.epoch != ref, 'resid_pct'] ** 2))
        c.set_title(f'rms {rms:.2f} % of flux', fontsize=8)
        c.grid(alpha=0.3)
        c.set_xlabel('days since ' + ref)
    axs[0, 0].set_ylabel('flux change (%)')
    axs[1, 0].set_ylabel('data − model\n(field, % of flux)')
    axs[2, 0].set_ylabel('data − model\n(every region)')
    axs[0, 0].legend(fontsize=7)
    fig.suptitle(f'{title}: public RCS ice model as prior, k median {rates.k.median():.3f}, '
                 f'rate median {rates.rate_nm_day.median():.2f} nm/day')
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)
