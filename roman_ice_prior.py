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

DEFAULT_CODE = '/home/mrizzo/RST_commissioning/activities/car-190-rcs-spectro-trending'
LED_UM = (0.60, 1.70)           # RCS LED bands 622-1658 nm (+ half a band)
SIGMA_DEFAULT = (0.01, 0.10)    # prior on Re/Im of delta at a knot, inside / outside LED_UM
SAMPLE_DEFAULT = 16             # superpixels sampled per SCA side (of 64)
K_BOUNDS = (0.0, 3.0)


def _log(msg):
    print(f'[roman_ice_prior] {msg}', file=sys.stderr)


def load_public(h5, code_dir=None):
    """(IceResponseModel, ice_response_core) from the car-190 code folder."""
    code_dir = code_dir or os.environ.get('ICE_RESPONSE_DIR') or DEFAULT_CODE
    if code_dir not in sys.path:
        sys.path.insert(0, code_dir)
    import ice_response_core as core
    from ice_response_model import IceResponseModel
    return IceResponseModel(h5), core


def parse_sigma(spec):
    v = [float(x) for x in str(spec).split(',')]
    return (v[0], v[0]) if len(v) == 1 else (v[0], v[1])


def _mjd_utc(mjd):
    return (np.datetime64('1858-11-17T00:00:00')
            + (np.asarray(mjd, float) * 86400e6).astype('timedelta64[us]'))


def _seds(rows, sed, star_colors):
    """{group: PivotSED or None}: 0 = all stars, else the colour group's median."""
    groups = sorted(set(rows['group']))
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
        self.core = core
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

    def predict(self, k, delta, gray=None):
        """% change per row of self.rows."""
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
        if gray is not None:
            gmap = dict(zip(self.epochs, gray))
            out = out * (1 + np.array([gmap.get(e, 0.0) for e in self.rows['epoch']]))
        return (out - 1) * 100


def knot_um(n_knots):
    return np.geomspace(roman_ice.SPLINE_UM[1], roman_ice.SPLINE_UM[0], n_knots)


def fit_region(reg, n_knots, sigma, fit_gray, sys_pct):
    from scipy.optimize import least_squares
    lam_k = knot_um(n_knots)
    inside = (lam_k >= LED_UM[0]) & (lam_k <= LED_UM[1])
    sig = np.where(inside, sigma[0], sigma[1])
    fixed_delta = np.all(sig <= 0)
    n_g = len(reg.epochs) if fit_gray else 0
    y = reg.rows['pct'].to_numpy(float)
    e = np.hypot(reg.rows['pct_err'].to_numpy(float), sys_pct)
    use = (reg.rows['epoch'] != reg.rows['ref_epoch']).to_numpy()

    def unpack(p):
        k = p[0]
        if fixed_delta:
            delta = np.zeros(n_knots, complex)
            g = p[1:1 + n_g]
        else:
            delta = p[1:1 + n_knots] + 1j * p[1 + n_knots:1 + 2 * n_knots]
            g = p[1 + 2 * n_knots:]
        return k, delta, (g / 100 if n_g else None)

    def resid(p):
        k, delta, g = unpack(p)
        m = reg.predict(k, delta, g)
        r = ((y - m) / e)[use]
        if fixed_delta:
            return r
        return np.concatenate([r, delta.real / sig, delta.imag / sig])

    p0 = np.concatenate([[1.0], np.zeros(0 if fixed_delta else 2 * n_knots), np.zeros(n_g)])
    lo = np.full(p0.size, -np.inf)
    hi = np.full(p0.size, np.inf)
    lo[0], hi[0] = K_BOUNDS
    sol = least_squares(resid, p0, bounds=(lo, hi), x_scale='jac')
    n_data = int(use.sum())
    chi2_data = float(np.sum(resid(sol.x)[:n_data] ** 2))
    dof = max(n_data - p0.size + (0 if fixed_delta else 2 * n_knots), 1)   # prior = data
    chi2r = chi2_data / dof
    try:
        cov = np.linalg.inv(sol.jac.T @ sol.jac) * max(1.0, chi2r)
        err = np.sqrt(np.diag(cov))
    except np.linalg.LinAlgError:
        err = np.full(p0.size, np.nan)
    k, delta, g = unpack(sol.x)
    return dict(p=sol.x, err=err, k=k, k_err=err[0], delta=delta, gray=g, chi2=chi2_data,
                n=n_data, dof=dof, chi2r=chi2r, model=reg.predict(k, delta, g),
                model_public=reg.predict(1.0, np.zeros(n_knots, complex), None),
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
        fit_gray=False, sys_pct=0.0, sed='flat', sed_stars=None, sample=SAMPLE_DEFAULT,
        title=''):
    import pandas as pd
    pm, core = load_public(h5, code_dir)
    _log(f'{pm!r}')
    tr = tr.copy()
    if 'segment' in tr:
        tr = tr[tr['segment'] == 1]
    tr['group'] = tr['color_group'].astype(int) if 'color_group' in tr else 0
    seds = _seds(tr, sed, sed_stars)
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
    for it in range(4 if auto else 1):
        fits = [fit_region(reg, n_knots, sigma, fit_gray, floor) for _, _, _, reg in regs]
        if not auto:
            break
        res = np.concatenate([(f['model'] - reg.rows['pct'].to_numpy())[reg.rows['epoch'] != reg.rows['ref_epoch']]
                              for f, (_, _, _, reg) in zip(fits, regs)])
        err = np.concatenate([reg.rows['pct_err'].to_numpy()[reg.rows['epoch'] != reg.rows['ref_epoch']]
                              for _, _, _, reg in regs])
        dof = sum(f['dof'] for f in fits)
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
            model_public_pct=f['model_public'], sed=sed,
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
    ok = model['epoch'] != tr['ref_epoch'].iloc[0]
    rms = lambda c: model[ok].groupby('filter')[c].apply(lambda v: float(np.sqrt(np.mean(v ** 2))))  # noqa: E731
    summary = dict(
        h5=str(pm.path), release=pm.version, n_knots=n_knots, sigma_in=sigma[0],
        sigma_out=sigma[1], led_um=LED_UM, gray=fit_gray, sed=sed, sys_pct=floor,
        sys_pct_auto=auto, normal_incidence=True, n_regions=len(regs),
        k_median=float(rates['k'].median()), rate_median=float(rates['rate_nm_day'].median()),
        chi2r_total=float(rates['chi2'].sum() / sum(f['dof'] for f in fits)),
        rms_resid_pct=rms('resid_pct').round(4).to_dict(),
        rms_resid_public_pct=(model[ok].assign(x=model['data_pct'] - model['model_public_pct'])
                              .groupby('filter').x.apply(lambda v: float(np.sqrt(np.mean(v ** 2))))
                              .round(4).to_dict()))
    with open(out('iceprior_fit.json'), 'w') as fh:
        json.dump(summary, fh, indent=1)
    plot_fit(model, rates, out('iceprior_fit.png'), title=title, ref=tr['ref_epoch'].iloc[0])
    for p in ('rates.csv', 'model.csv', 'r0.csv', 'fit.json', 'fit.png'):
        _log(f'wrote {out("iceprior_" + p)}')
    with pd.option_context('display.width', 200):
        print(rates.round(4).to_string(index=False))
    print('rms resid per filter (% of flux), public model as is -> refit:')
    print(pd.DataFrame({'public': summary['rms_resid_public_pct'],
                        'refit': summary['rms_resid_pct']}).round(3).to_string())
    print(f"k median {summary['k_median']:.3f}, rate median {summary['rate_median']:.2f} nm/day, "
          f"chi2r {summary['chi2r_total']:.2f} (floor {floor:.3f} %)")
    return summary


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
