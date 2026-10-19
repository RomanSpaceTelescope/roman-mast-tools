#!/usr/bin/env python
"""Ice on the WFI detectors: a thin-film model of the throughput change, fitted
to roman-trend's per-filter photometric trend.

Water ice that condenses on a cold detector adds a thin transparent layer on
top of its anti-reflection (A/R) coating. It hardly absorbs at 0.5-2.3 um,
but it changes how much light the coated detector reflects, and so how much
it detects. The change depends on the wavelength (the phase the light picks
up crossing the layers), so each filter sees its own change; for a layer much
thinner than the wavelength it grows linearly with the thickness.

The stack, top to bottom (normal incidence, characteristic-matrix method):

    vacuum | ice (n_ice, d) | A/R coating (n_c, t_c) | HgCdTe (n_sub)

The detected fraction is 1 - R (the films do not absorb; HgCdTe absorbs what
enters). The base A/R coating is one layer whose index n_c and thickness t_c
are fitted, which fixes its complex reflectance r0(lambda) = |r0| e^{i phi}
(written out as R0 = |r0|^2 and phi per wavelength). Each filter's change is
the band average over the system throughput (stpsf WFI curves, photon-weighted
for a flat F_nu source):

    change_f(t) = <1 - R(lambda, d(t))>_f / <1 - R(lambda, d(t_ref))>_f - 1

with the ice thickness growing linearly, d(t) = d0 + rate x (t - t_ref);
d0 = the ice already there at the reference epoch (--ice-d0: a value, one
fitted value for every SCA, or by default fit-region, one per SCA and cell;
a negative rate with d0 > 0 is ice that sublimates). A layer of a few
hundred nm puts interference fringes into the spectrum; as it grows they
move, so neighbouring filters can change in opposite directions.

Fit (roman-trend --ice, or roman-ice TREND.csv):

1. Joint fit over every filter and epoch of the per-SCA trend points: the
   coating (n_c, t_c, shared by all SCAs) and one growth rate per SCA, plus,
   with --ice-grey, one grey offset per epoch shared by every filter and SCA
   (a throughput or calibration change that is the same at all wavelengths).
   Starts from a grid over (n_c, t_c) with the rates solved in the linear
   (thin-ice) limit, then a non-linear least-squares fit; errors from the
   Jacobian, scaled up by sqrt(chi2r) when chi2r > 1.
2. With the coating (and grey offsets) fixed, one rate for the whole field
   and, with --cell, one per superpixel cell.

Outputs (in roman-trend's output folder, prefix = its prefix):

    {prefix}_ice_fit.json       coating, grey offsets, chi2, options
    {prefix}_ice_rates.csv      rate (nm/day) per SCA, for the field and per cell
    {prefix}_ice_model.csv      every trend point used, with the model and residual
    {prefix}_ice_coating.csv    R0, phase of r0, and R with the fitted ice at the
                                last epoch, per wavelength
    {prefix}_ice_fit.png        data vs model per filter, the change vs
                                wavelength, the coating reflectance
    {prefix}_ice_rate_scas.png  rate per SCA on the focal plane
    {prefix}_ice_rate_cells.png rate per cell on the focal plane (--cell), and
    {prefix}_ice_rate_cells_err.png its error
    {prefix}_ice_d0_cells.png   ice at the reference epoch per cell (fit-region)

Usage
-----
    roman-trend PHOT/01043 --flux aper_dumo --drop-exposures F062:1 --ice --cell 1024
    roman-trend PHOT/01043 --flux aper_dumo --ice --ice-grey   # + grey offset per epoch
    roman-ice PHOT/01043/analysis/trend/01043_aper_dumo_trend.csv --cell 1024 --ice-grey
    roman-ice TREND.csv --ice-coating 1.9,160               # fixed coating, rates only

Limits: one-layer coating (a real multi-layer coating has more structure in
r0(lambda)); no absorption in the ice (water ice's 1.5 and 2.0 um bands add
< 0.1 % for 100 nm); ice index constant with wavelength; the band average
uses a flat-F_nu spectrum for every star.
"""

import argparse
import functools
import json
import os
import sys
from collections import namedtuple

import numpy as np

import roman_cmdlog

N_ICE = 1.29            # water ice, 0.6-2.3 um (porous vapour-deposited ice can be lower)
N_SUB = 3.5             # HgCdTe (2.5 um cutoff), near-IR
STEP_UM = 0.01          # sampling of the embedded throughput table
FINE_UM = 0.002         # band-average grid

Coating = namedtuple('Coating', 'layers n_sub')    # layers: ((n, t_nm), ...) from the top


# System throughput (telescope x filter x detector) of WFI01 from stpsf
# (WFI/filters/WFI01/{F}_throughput.fits, SRC_DATE 2024-11-01), sampled every
# 0.01 um from the start wavelength (um), x 1000. Other SCAs differ by band
# shifts of ~0.01 um; throughput() reads the per-SCA file when $STPSF_PATH has it.
_THROUGHPUT = {
    'F062': (0.47, '''
        0 65 322 315 320 337 360 386 411 431 447 462 476 490 510 531 547 557 564 568
        569 568 563 559 555 554 550 547 548 381 0
        '''),
    'F087': (0.75, '''
        0 60 566 573 574 578 580 584 591 594 600 607 617 628 637 641 642 642 644 650
        656 662 667 652 0
        '''),
    'F106': (0.93, '''
        11 647 656 662 667 671 674 677 680 683 685 686 687 686 685 684 683 683 683 684
        685 685 685 685 684 683 681 369 0
        '''),
    'F129': (1.12, '''
        0 538 685 685 685 684 683 681 680 678 677 677 676 674 673 672 671 669 669 669
        669 669 670 670 670 669 668 666 666 664 662 663 663 623 2
        '''),
    'F146': (0.92, '''
        1 526 650 656 662 667 671 674 677 680 683 685 686 687 686 685 684 683 683 683
        684 685 685 685 685 684 683 681 680 678 677 677 676 674 673 672 671 669 669
        669 669 669 670 670 670 669 668 666 666 664 662 663 663 664 664 665 665 666
        667 668 669 670 671 672 672 673 673 674 675 676 678 680 682 683 684 685 687
        688 689 691 694 696 698 699 701 701 702 702 703 705 705 708 710 712 713 712
        713 713 713 713 712 713 713 713 713 715 715 715 547 5
        '''),
    'F158': (1.37, '''
        0 12 584 666 664 662 663 663 664 664 665 665 666 667 668 669 670 671 672 672
        673 673 674 675 676 678 680 682 683 684 685 687 688 689 691 694 696 698 699
        701 701 627 71 0
        '''),
    'F184': (1.67, '''
        0 99 594 621 623 625 626 628 630 631 631 632 632 633 634 635 638 640 641 642
        641 642 642 642 642 641 642 642 641 642 643 644 641 534 131 3
        '''),
    'F213': (1.95, '''
        0 123 614 644 643 644 643 641 640 640 640 642 645 649 653 656 657 659 659 659
        660 660 661 663 663 664 664 664 664 663 663 663 663 661 661 654 471 55 0
        '''),
}

COATING_BOUNDS = ((1.2, 3.0), (10.0, 600.0))     # per layer: index, thickness (nm)
# Start grids over the coating: one layer fine, two layers coarse.
GRID_1 = [(n, t) for n in np.arange(1.3, 2.81, 0.1) for t in np.arange(20.0, 501.0, 20.0)]
_G2 = [(n, t) for n in (1.4, 1.7, 2.0, 2.3, 2.6) for t in (40.0, 100.0, 160.0, 240.0, 340.0)]
GRID_2 = [a + b for a in _G2 for b in _G2]
R0_MAX = 0.10           # mean bare-coating reflectance allowed over the 8 WFI bands
R0_SOFT = 0.0005        # penalty scale above R0_MAX (one sigma per 0.05 %: nearly a hard limit)


def _log(msg):
    print(f'[roman_ice] {msg}', file=sys.stderr)


# ---------------------------------------------------------------------------
# Optics
# ---------------------------------------------------------------------------

def throughput(filt, sca=None):
    """(lambda in um, system throughput) of a WFI filter: the stpsf per-SCA
    file under $STPSF_PATH when there is one, else the embedded WFI01 table."""
    f = filt.upper()
    root = os.environ.get('STPSF_PATH')
    if sca and root:
        path = os.path.join(root, 'WFI', 'filters', f'WFI{int(sca):02d}', f'{f}_throughput.fits')
        if os.path.exists(path):
            from astropy.io import fits
            d = fits.getdata(path)
            return np.asarray(d['WAVELENGTH'], float) / 1e4, np.asarray(d['THROUGHPUT'], float)
    if f not in _THROUGHPUT:
        raise KeyError(f'no throughput for {filt!r}; filters: {", ".join(_THROUGHPUT)}')
    start, vals = _THROUGHPUT[f]
    v = np.array(vals.split(), float) / 1000.0
    return start + STEP_UM * np.arange(len(v)), v


def band_weights(filt, sca=None):
    """(lambda grid in um, weights summing to 1): photon-counting band average
    of a flat-F_nu source, throughput / lambda."""
    lam, s = throughput(filt, sca)
    on = np.flatnonzero(s > 0)
    grid = np.arange(lam[on[0] - 1 if on[0] else 0], lam[min(on[-1] + 1, len(lam) - 1)], FINE_UM)
    w = np.interp(grid, lam, s) / grid
    return grid, w / w.sum()


def coating_from(params, n_sub=N_SUB):
    """Coating from a flat (n1, t1, n2, t2, ...) sequence, top layer first."""
    p = [float(v) for v in params]
    return Coating(tuple(zip(p[0::2], p[1::2])), float(n_sub))


def coating_label(coat):
    return ' / '.join(f'n={n:.2f}, t={t:.0f} nm' for n, t in coat.layers)


def admittance(lam_um, layers, n_sub):
    """Input optical admittance (in vacuum units) of thin films on a substrate:
    layers = [(index, thickness in nm), ...] from the top; normal incidence."""
    lam_nm = 1000.0 * np.asarray(lam_um, float)
    b = np.ones(lam_nm.shape, complex)
    c = np.full(lam_nm.shape, complex(n_sub))
    for n, d in reversed(layers):
        delta = 2.0 * np.pi * n * d / lam_nm
        cs, sn = np.cos(delta), np.sin(delta)
        b, c = cs * b + 1j * sn / n * c, 1j * n * sn * b + cs * c
    return c / b


def reflection(lam_um, d_ice_nm, coating, n_ice=N_ICE):
    """Complex amplitude reflectance from vacuum of ice (d_ice_nm) on the coated
    detector; d_ice_nm = 0 gives the bare coating's r0."""
    layers = list(coating.layers)
    if d_ice_nm:
        layers.insert(0, (n_ice, d_ice_nm))
    y = admittance(lam_um, layers, coating.n_sub)
    return (1.0 - y) / (1.0 + y)


class IceModel:
    """Band-averaged detected fraction <1 - R>_f for a set of filters."""

    def __init__(self, filters, n_ice=N_ICE, sca=None):
        self.n_ice = n_ice
        self.bands = {f.upper(): band_weights(f, sca) for f in filters}

    def band_T(self, filt, d_nm, coating):
        lam, w = self.bands[filt.upper()]
        r = reflection(lam, d_nm, coating, self.n_ice)
        return float(np.sum(w * (1.0 - np.abs(r) ** 2)))

    def change_pct(self, filt, d_nm, d_ref_nm, coating):
        """Throughput change (%) at ice thickness d vs d_ref (+ = more light)."""
        return 100.0 * (self.band_T(filt, d_nm, coating)
                        / self.band_T(filt, d_ref_nm, coating) - 1.0)


# ---------------------------------------------------------------------------
# Fit
# ---------------------------------------------------------------------------

def _region_key(t):
    return list(zip(t['sca'].astype(int), t['cell_x'].astype(int), t['cell_y'].astype(int)))


def fit_rows(tr):
    """Trend points the fit uses (not the reference epoch itself), with the
    reference time of each (filter, region): the arrays every fit needs."""
    import pandas as pd
    if (tr['ref_epoch'] == 'mean').any():
        raise SystemExit('[roman_ice] the ice fit needs a reference epoch (not --ref-epoch mean)')
    t = tr.copy()
    keys = ['filter', 'sca', 'cell_x', 'cell_y']
    ref = t[t['epoch'] == t['ref_epoch']].set_index(keys)['mjd'].rename('mjd_ref')
    # Fall back to the filter's whole-field reference time where a region has no
    # reference point of its own (all its stars were too faint there).
    fref = t[(t['epoch'] == t['ref_epoch'])].groupby('filter')['mjd'].median()
    t = t.join(ref, on=keys)
    t['mjd_ref'] = t['mjd_ref'].fillna(t['filter'].map(fref))
    t = t[(t['epoch'] != t['ref_epoch']) & t['pct'].notna() & t['pct_err'].gt(0)
          & t['mjd_ref'].notna()].copy()
    return t.reset_index(drop=True) if len(t) else pd.DataFrame(columns=t.columns)


@functools.lru_cache(maxsize=1)
def _all_bands():
    return IceModel(list(_THROUGHPUT))


def mean_r0(coat):
    """Mean reflectance of the bare coating over the eight WFI imaging bands
    (whatever filters are fitted: the coating is the same)."""
    m = _all_bands()
    return 1.0 - float(np.mean([m.band_T(f, 0.0, coat) for f in m.bands]))


class _Problem:
    """Residuals of the trend points for the parameters
    [n_c, t_c per layer] (unless the coating is fixed) + d0 (one with fit_d0
    'global', one per region with 'region') + grey per epoch (fit_grey) + one
    rate per region. Ice thickness d = d0 + rate (t - t_ref)."""

    def __init__(self, rows, model, *, coating=None, n_sub=N_SUB, n_layers=1, d0=0.0,
                 fit_d0=False, grey=None, fit_grey=False, sys_pct=0.0, r0_max=R0_MAX):
        self.rows, self.model, self.n_sub, self.r0_max = rows, model, n_sub, r0_max
        self.fixed = coating
        self.f = rows['filter'].str.upper().to_numpy()
        self.t = rows['mjd'].to_numpy(float)
        self.tref = rows['mjd_ref'].to_numpy(float)
        self.y = rows['pct'].to_numpy(float)
        self.sig = np.hypot(rows['pct_err'].to_numpy(float), sys_pct)
        self.regions = sorted(set(_region_key(rows)))
        rmap = {r: i for i, r in enumerate(self.regions)}
        self.ireg = np.array([rmap[r] for r in _region_key(rows)])
        n_r = len(self.regions)
        # d0: a number, or {region: nm} (missing regions get the mean)
        if isinstance(d0, dict):
            mean = float(np.mean(list(d0.values()))) if d0 else 0.0
            self.d0 = np.array([float(d0.get(r, mean)) for r in self.regions])
        else:
            self.d0 = np.full(n_r, float(d0))
        self.fit_d0 = fit_d0
        self.fit_grey = fit_grey
        t_ep = rows.groupby('epoch')['mjd'].median()
        self.epochs = sorted(rows['epoch'].unique(), key=lambda e: t_ep[e])
        emap = {e: i for i, e in enumerate(self.epochs)}
        self.iep = rows['epoch'].map(emap).to_numpy()
        self.grey_fixed = np.array([(grey or {}).get(e, 0.0) for e in self.epochs])
        self.n_layers = len(coating.layers) if coating is not None else n_layers
        self.n_coat = 0 if coating is not None else 2 * n_layers
        self.n_d0 = {'global': 1, 'region': n_r}.get(fit_d0, 0)
        self.n_grey = len(self.epochs) if fit_grey else 0
        self.n_glob = self.n_coat + self.n_d0 + self.n_grey

    def split(self, p):
        """(coating, d0 per region, grey per epoch, rate per region)."""
        p = np.asarray(p, float)
        coat = self.fixed or coating_from(p[:self.n_coat], self.n_sub)
        k = self.n_coat
        d0 = (np.full(len(self.regions), p[k]) if self.fit_d0 == 'global'
              else p[k:k + self.n_d0] if self.fit_d0 == 'region' else self.d0)
        k += self.n_d0
        grey = p[k:k + self.n_grey] if self.fit_grey else self.grey_fixed
        rates = p[self.n_glob:]
        return coat, d0, grey, rates

    def predict(self, p):
        coat, d0, grey, rates = self.split(p)
        r, dref = rates[self.ireg], d0[self.ireg]
        d = dref + r * (self.t - self.tref)
        cache = {}
        out = np.empty(len(self.y))
        for i in range(len(self.y)):
            for dd in (d[i], dref[i]):
                k = (self.f[i], round(float(dd), 9))
                if k not in cache:
                    cache[k] = self.model.band_T(self.f[i], dd, coat)
            out[i] = 100.0 * (cache[(self.f[i], round(float(d[i]), 9))]
                              / cache[(self.f[i], round(float(dref[i]), 9))] - 1.0)
        return out + grey[self.iep]

    def mean_r0(self, coat):
        return mean_r0(coat)

    def resid(self, p):
        r = (self.predict(p) - self.y) / self.sig
        if self.fixed is None and self.r0_max:
            # An A/R coating: the detector QE (~0.9) leaves no room for a coating
            # that reflects much. Without this the fit can trade a thick, strongly
            # reflecting layer (R0 up to 30 %) against the rates.
            pen = max(0.0, self.mean_r0(self.split(p)[0]) - self.r0_max) / R0_SOFT
            r = np.append(r, pen)
        return r

    def linear_start(self, coat, d0=None):
        """Grey offsets (fit_grey) and rates solving the thin-ice linear model
        for a given coating and d0 (a number or one per region): weighted least
        squares, closed form."""
        if d0 is None:
            d0 = self.d0
        else:
            d0 = np.broadcast_to(np.asarray(d0, float), (len(self.regions),))
        h = 0.5
        slope = {}
        s = np.empty(len(self.y))
        for i, (f, dd) in enumerate(zip(self.f, d0[self.ireg])):
            k = (f, float(dd))
            if k not in slope:
                slope[k] = 100.0 * (self.model.band_T(f, dd + h, coat)
                                    / self.model.band_T(f, dd, coat) - 1.0) / h
            s[i] = slope[k]
        n_r = len(self.regions)
        a = np.zeros((len(self.y), self.n_grey + n_r))
        a[np.arange(len(self.y)), self.n_grey + self.ireg] = s * (self.t - self.tref)
        if self.fit_grey:
            a[np.arange(len(self.y)), self.iep] = 1.0
        y = self.y - (0.0 if self.fit_grey else self.grey_fixed[self.iep])
        w = 1.0 / self.sig
        sol, *_ = np.linalg.lstsq(a * w[:, None], y * w, rcond=None)
        chi2 = float(np.sum(((a @ sol - y) * w) ** 2))
        return sol, chi2


# d0 start grid: up to 2 um, fine enough to land in the right interference
# fringe (a 1 um layer shifts its fringes by a full period for ~ lambda / 2.6).
D0_GRID = tuple(np.arange(0.0, 2001.0, 20.0))
D0_BOUNDS = (0.0, 2000.0)


def _grid_start(prob):
    """Start values [coating?, d0?, grey?, rates] from a grid over the coating
    (when free) and one d0 (when fitted), rates from the linear model; with
    fit_d0 'region', then each region's d0 on the grid in turn."""
    coats = ([prob.fixed] if prob.fixed is not None else
             [coating_from(c, prob.n_sub) for c in (GRID_1 if prob.n_layers == 1 else GRID_2)])
    best = None
    for coat in coats:
        if prob.fixed is None and prob.r0_max and prob.mean_r0(coat) > prob.r0_max:
            continue
        for d0 in (D0_GRID if prob.fit_d0 else (None,)):
            sol, chi2 = prob.linear_start(coat, d0)
            if best is None or chi2 < best[0]:
                best = (chi2, coat, d0, sol)
    chi2, coat, d0, sol = best
    d0s = np.full(len(prob.regions), 0.0 if d0 is None else d0)
    if prob.fit_d0 == 'region' and len(prob.regions) > 1:
        for i in range(len(prob.regions)):
            for v in D0_GRID:
                trial = d0s.copy()
                trial[i] = v
                s, c = prob.linear_start(coat, trial)
                if c < chi2:
                    chi2, d0s, sol = c, trial, s
    head = [] if prob.fixed is not None else [v for layer in coat.layers for v in layer]
    d0p = {'global': d0s[:1], 'region': d0s}.get(prob.fit_d0, [])
    return np.concatenate([head, d0p, sol])


def _solve(prob, p0, lo, hi):
    from scipy.optimize import least_squares
    p0 = np.clip(p0, np.asarray(lo) + 1e-9, np.asarray(hi) - 1e-9)
    res = least_squares(prob.resid, p0, bounds=(lo, hi), x_scale='jac', diff_step=1e-4)
    dof = max(1, len(prob.y) - len(res.x))
    chi2 = float(np.sum(res.fun[:len(prob.y)] ** 2))
    try:
        cov = np.linalg.inv(res.jac.T @ res.jac) * max(1.0, chi2 / dof)
        err = np.sqrt(np.clip(np.diag(cov), 0, None))
    except np.linalg.LinAlgError:
        cov, err = None, np.full(len(res.x), np.nan)
    return res.x, err, cov, chi2, dof


def _bounds(prob):
    lo, hi = [], []
    if prob.fixed is None:
        lo += [COATING_BOUNDS[0][0], COATING_BOUNDS[1][0]] * prob.n_layers
        hi += [COATING_BOUNDS[0][1], COATING_BOUNDS[1][1]] * prob.n_layers
    lo += [D0_BOUNDS[0]] * prob.n_d0
    hi += [D0_BOUNDS[1]] * prob.n_d0
    n = prob.n_grey + len(prob.regions)
    return lo + [-np.inf] * n, hi + [np.inf] * n


def fit_global(rows, model, *, coating=None, n_sub=N_SUB, n_layers=1, d0=0.0, fit_d0=False,
               fit_grey=False, sys_pct=0.0, r0_max=R0_MAX):
    """Stage 1: coating (unless given) + d0 (fit_d0 'global' or 'region') +
    grey offsets (fit_grey) + one rate per region of `rows`, jointly over every
    filter and epoch. The coating's mean reflectance over the eight bands is
    held below r0_max (0 = no limit)."""
    prob = _Problem(rows, model, coating=coating, n_sub=n_sub, n_layers=n_layers, d0=d0,
                    fit_d0=fit_d0, fit_grey=fit_grey, sys_pct=sys_pct, r0_max=r0_max)
    n_r = len(prob.regions)
    p, err, cov, chi2, dof = _solve(prob, _grid_start(prob), *_bounds(prob))
    coat, d0s, grey, rates = prob.split(p)
    k = prob.n_coat
    if fit_d0 == 'global':
        d0_err = np.full(n_r, err[k])
    elif fit_d0 == 'region':
        d0_err = err[k:k + n_r]
    else:
        d0_err = np.zeros(n_r)
    out = {
        'coating': {'layers': [{'n': float(n), 't_nm': float(t),
                                'n_err': float(err[2 * i]) if k else 0.0,
                                't_nm_err': float(err[2 * i + 1]) if k else 0.0}
                               for i, (n, t) in enumerate(coat.layers)],
                    'n_sub': float(coat.n_sub), 'fitted': coating is None,
                    'mean_R0_pct': 100.0 * float(prob.mean_r0(coat))},
        'd0': d0s, 'd0_errs': d0_err,
        'grey_pct': ({e: float(g) for e, g in zip(prob.epochs, grey)} if fit_grey else {}),
        'grey_pct_err': ({e: float(v) for e, v in
                          zip(prob.epochs, err[k + prob.n_d0:k + prob.n_d0 + prob.n_grey])}
                         if fit_grey else {}),
        'chi2': chi2, 'dof': dof, 'n_points': int(len(prob.y)),
        'regions': prob.regions, 'rates': rates, 'rate_errs': err[prob.n_glob:],
        'prob': prob, 'p': p,
    }
    if cov is not None and prob.n_glob and n_r:
        sd = np.sqrt(np.diag(cov))
        corr = cov / np.outer(sd, sd)
        out['corr_rate_global'] = float(np.nanmax(np.abs(corr[prob.n_glob:, :prob.n_glob])))
    return out


def fit_rates(rows, model, coating, *, d0=0.0, fit_d0=False, grey=None, sys_pct=0.0,
              min_points=3):
    """Stage 2: per region, the rate (and with fit_d0 its own d0, started on
    the grid) with the coating and grey offsets fixed. d0 = a number or
    {(sca, cell_x, cell_y): nm}; a cell without its own entry starts from its
    SCA's. Returns a table: sca, cell_x, cell_y, rate_nm_day, rate_err, d0_nm,
    d0_err, chi2r, n_points, n_filters, n_stars_med."""
    import pandas as pd
    out = []
    for key, g in rows.groupby(['sca', 'cell_x', 'cell_y'], sort=True):
        key = tuple(int(v) for v in key)
        if len(g) < min_points + (1 if fit_d0 else 0):
            continue
        dd = d0 if not isinstance(d0, dict) else d0.get(key, d0.get((key[0], -1, -1),
                                                                    np.mean(list(d0.values()))))
        prob = _Problem(g.reset_index(drop=True), model, coating=coating, d0=dd, grey=grey,
                        fit_d0='region' if fit_d0 else False, sys_pct=sys_pct)
        p0 = _grid_start(prob)
        p, err, _, chi2, dof = _solve(prob, p0, *_bounds(prob))
        _, d0s, _, rates = prob.split(p)
        out.append({'sca': key[0], 'cell_x': key[1], 'cell_y': key[2],
                    'rate_nm_day': float(rates[0]), 'rate_err': float(err[-1]),
                    'd0_nm': float(d0s[0]), 'd0_err': float(err[0]) if fit_d0 else 0.0,
                    'chi2r': chi2 / dof, 'n_points': int(len(g)),
                    'n_filters': int(g['filter'].nunique()),
                    'n_stars_med': float(g['n_stars'].median())})
    return pd.DataFrame(out)


def run(tr, out, *, title='', cell=None, n_ice=N_ICE, d0=0.0, fit_d0=False, coating=None,
        n_sub=N_SUB, n_layers=1, fit_grey=False, sys_pct=0.0, r0_max=R0_MAX):
    """The ice fit on a roman-trend trend table; writes the outputs (out(name) ->
    path) and returns the fit dict. fit_d0: False (d0 fixed), 'global' (one
    for every SCA) or 'region' (one per SCA, and per cell / for the field in
    stage 2)."""
    import pandas as pd
    rows = fit_rows(tr)
    if rows.empty:
        _log('no trend points after the reference epoch: no ice fit')
        return None
    filters = sorted(rows['filter'].str.upper().unique())
    model = IceModel(filters, n_ice=n_ice)
    sca_rows = rows[(rows['sca'] > 0) & (rows['cell_x'] < 0)]
    if sca_rows.empty:          # --region: its box is the only region
        sca_rows = rows[rows['cell_x'] < 0]
    _log(f'joint fit: {len(sca_rows)} points, {sca_rows["filter"].nunique()} filters, '
         f'{sca_rows["epoch"].nunique()} epochs, {sca_rows["sca"].nunique()} SCA(s)'
         + (', grey offset per epoch' if fit_grey else '')
         + (f', d0 fitted ({fit_d0})' if fit_d0 else ''))
    g = fit_global(sca_rows, model, coating=coating, n_sub=n_sub, n_layers=n_layers, d0=d0,
                   fit_d0=fit_d0, fit_grey=fit_grey, sys_pct=sys_pct, r0_max=r0_max)
    coat = coating_from([v for la in g['coating']['layers'] for v in (la['n'], la['t_nm'])],
                        n_sub)
    grey = g['grey_pct'] or None
    _log('coating (top first) ' + '; '.join(
        f'n = {la["n"]:.3f} ± {la["n_err"]:.3f}, t = {la["t_nm"]:.1f} ± {la["t_nm_err"]:.1f} nm'
        for la in g['coating']['layers'])
        + f' (mean R0 {g["coating"]["mean_R0_pct"]:.1f} %); chi2 = {g["chi2"]:.1f} / '
          f'{g["dof"]} dof')
    rates = pd.DataFrame([{'level': 'sca', 'sca': r[0], 'cell_x': r[1], 'cell_y': r[2],
                           'rate_nm_day': float(v), 'rate_err': float(e),
                           'd0_nm': float(a), 'd0_err': float(b)}
                          for r, v, e, a, b in zip(g['regions'], g['rates'], g['rate_errs'],
                                                   g['d0'], g['d0_errs'])])
    # Per-SCA chi2 / point counts from the joint fit's residuals.
    prob = g['prob']
    res = prob.resid(g['p'])[:len(prob.y)]
    rr = pd.DataFrame({'i': prob.ireg, 'r2': res ** 2})
    agg = rr.groupby('i').agg(chi2=('r2', 'sum'), n_points=('r2', 'size'))
    rates['chi2r'] = (agg['chi2'] / agg['n_points'].clip(lower=1)).to_numpy()
    rates['n_points'] = agg['n_points'].to_numpy()
    by = sca_rows.groupby(['sca', 'cell_x', 'cell_y'])
    rates['n_filters'] = [by.get_group(r)['filter'].nunique() for r in prob.regions]
    rates['n_stars_med'] = [float(by.get_group(r)['n_stars'].median()) for r in prob.regions]
    parts = [rates]
    # Stage 2 d0: fixed (the global value) unless fitted per region; cells
    # then start from their SCA's.
    d0_reg = {r: float(v) for r, v in zip(g['regions'], g['d0'])}
    d0_fixed = float(g['d0'][0]) if len(g['d0']) else float(d0)
    per_region = fit_d0 == 'region'
    d0_stage2 = d0_reg if per_region else d0_fixed
    field = rows[(rows['sca'] == 0) & (rows['cell_x'] < 0)]
    if len(field):
        parts.append(fit_rates(field, model, coat, d0=d0_stage2, fit_d0=per_region, grey=grey,
                               sys_pct=sys_pct).assign(level='field'))
    cells = rows[rows['cell_x'] >= 0]
    if len(cells):
        parts.append(fit_rates(cells, model, coat, d0=d0_stage2, fit_d0=per_region, grey=grey,
                               sys_pct=sys_pct).assign(level='cell'))
    allr = pd.concat(parts, ignore_index=True)
    cols = ['level', 'sca', 'cell_x', 'cell_y', 'rate_nm_day', 'rate_err', 'd0_nm', 'd0_err',
            'chi2r', 'n_points', 'n_filters', 'n_stars_med']
    allr = allr[[c for c in cols if c in allr]]
    if cell:
        allr.insert(4, 'cell', np.where(allr['level'] == 'cell', cell, -1))
    allr.to_csv(out('ice_rates.csv'), index=False, float_format='%.5f')
    _log(f'wrote {out("ice_rates.csv")}')

    # Every point with its model (per-SCA rows from the joint fit, field and
    # cell rows with their own stage-2 rate).
    ra = {(int(a.sca), int(a.cell_x), int(a.cell_y)): (a.rate_nm_day, a.d0_nm)
          for a in allr.itertuples()}
    keys = _region_key(rows)
    rows = rows.assign(rate_nm_day=[ra.get(k, (np.nan, np.nan))[0] for k in keys],
                       d0_nm=[ra.get(k, (np.nan, np.nan))[1] for k in keys])
    rows = rows[rows['rate_nm_day'].notna()].reset_index(drop=True)
    rows['model_pct'] = predict_rows(rows, model, coat, grey)
    rows['resid_sigma'] = (rows['pct'] - rows['model_pct']) / np.hypot(rows['pct_err'], sys_pct)
    keep = ['filter', 'sca', 'cell_x', 'cell_y', 'epoch', 'ref_epoch', 'mjd', 'mjd_ref',
            'n_stars', 'pct', 'pct_err', 'rate_nm_day', 'd0_nm', 'model_pct', 'resid_sigma']
    rows[keep].to_csv(out('ice_model.csv'), index=False, float_format='%.5f')
    _log(f'wrote {out("ice_model.csv")}')

    fld = allr[allr['level'] == 'field']
    if len(fld):
        rate_f, d_ref = float(fld['rate_nm_day'].iloc[0]), float(fld['d0_nm'].iloc[0])
    else:
        rate_f, d_ref = float(np.median(g['rates'])), float(np.median(g['d0']))
    t_last = float((rows['mjd'] - rows['mjd_ref']).max())
    d_last = d_ref + rate_f * t_last
    lam = np.arange(0.45, 2.40, 0.005)
    r0 = reflection(lam, 0.0, coat, n_ice)
    r_last = reflection(lam, d_last, coat, n_ice)
    r_ref = reflection(lam, d_ref, coat, n_ice)
    pd.DataFrame({'lambda_um': lam, 'R0_pct': 100 * np.abs(r0) ** 2,
                  'phase0_deg': np.degrees(np.angle(r0)),
                  'R_ref_pct': 100 * np.abs(r_ref) ** 2,
                  'R_last_pct': 100 * np.abs(r_last) ** 2,
                  'change_last_pct': 100 * ((1 - np.abs(r_last) ** 2)
                                            / (1 - np.abs(r_ref) ** 2) - 1)}).to_csv(
        out('ice_coating.csv'), index=False, float_format='%.5f')
    _log(f'wrote {out("ice_coating.csv")}')

    per_day = {f: model.change_pct(f, d_ref + rate_f, d_ref, coat) for f in filters}
    summary = {
        'model': f'vacuum | ice | {len(coat.layers)}-layer A/R coating | HgCdTe, normal '
                 'incidence; band average over the stpsf throughput, flat F_nu',
        'n_ice': n_ice, 'coating': g['coating'], 'r0_max_pct': 100.0 * r0_max,
        'fit_d0': fit_d0 or 'fixed', 'd0_nm_field': d_ref,
        'd0_nm_sca': {f'{r[0]}': float(v) for r, v in zip(g['regions'], g['d0'])},
        'd0_nm_sca_err': {f'{r[0]}': float(v) for r, v in zip(g['regions'], g['d0_errs'])},
        'fit_grey': fit_grey, 'grey_pct': g['grey_pct'], 'grey_pct_err': g['grey_pct_err'],
        'chi2': g['chi2'], 'dof': g['dof'], 'chi2r': g['chi2'] / g['dof'],
        'n_points': g['n_points'], 'filters': filters, 'sys_pct': sys_pct,
        'field_rate_nm_day': rate_f,
        'field_rate_err': float(fld['rate_err'].iloc[0]) if len(fld) else None,
        'days_last': t_last, 'ice_last_nm': d_last,
        'change_per_day_pct': per_day,
        'corr_rate_global_max': g.get('corr_rate_global'),
    }
    with open(out('ice_fit.json'), 'w') as fh:
        json.dump(summary, fh, indent=2, default=float)
    _log(f'wrote {out("ice_fit.json")}')
    print(allr[allr['level'] != 'cell'].to_string(
        index=False, float_format=lambda v: f'{v:.4f}'))
    print('change per day of ice growth at the field rate (%): '
          + ', '.join(f'{f} {v:+.3f}' for f, v in per_day.items()))

    plot_fit(rows, allr, summary, coat, model, out('ice_fit.png'), title=title)
    plot_rate_map(allr[allr['level'] == 'sca'], 4096, out('ice_rate_scas.png'),
                  title=f'{title}: ice growth rate per SCA')
    if cell and (allr['level'] == 'cell').any():
        cl = allr[allr['level'] == 'cell']
        plot_rate_map(cl, cell, out('ice_rate_cells.png'),
                      title=f'{title}: ice growth rate, {cell}-px cells')
        plot_rate_map(cl, cell, out('ice_rate_cells_err.png'),
                      title=f'{title}: error of the ice growth rate, {cell}-px cells',
                      value='rate_err')
        if per_region:
            plot_rate_map(cl, cell, out('ice_d0_cells.png'),
                          title=f'{title}: ice at the reference epoch, {cell}-px cells',
                          value='d0_nm')
    return summary


def predict_rows(rows, model, coat, grey=None):
    """Model change (%) for trend rows with rate_nm_day and d0_nm columns."""
    r = rows['rate_nm_day'].to_numpy(float)
    dref = rows['d0_nm'].to_numpy(float)
    d = dref + r * (rows['mjd'].to_numpy(float) - rows['mjd_ref'].to_numpy(float))
    out = np.array([model.change_pct(f, a, b, coat)
                    for f, a, b in zip(rows['filter'].str.upper(), d, dref)])
    if grey:
        out = out + rows['epoch'].map(grey).fillna(0.0).to_numpy(float)
    return out


# ---------------------------------------------------------------------------
# Plots
# ---------------------------------------------------------------------------

PIVOT_UM = {'F062': 0.620, 'F087': 0.869, 'F106': 1.060, 'F129': 1.293, 'F146': 1.464,
            'F158': 1.577, 'F184': 1.842, 'F213': 2.115}


def plot_fit(rows, rates, summary, coat, model, path, *, title=''):
    """Per filter: measured change per SCA (and the field) vs time with the model;
    then the change vs wavelength at the last epoch, and the coating reflectance."""
    import matplotlib
    import matplotlib.pyplot as plt
    import roman_catalog_plots as cp
    filters = [f for f in PIVOT_UM if f in set(rows['filter'].str.upper())]
    n = len(filters) + 2
    fig, axes = cp._grid(plt, n, panel=(4.0, 3.1), ncols=min(5, n))
    tab = matplotlib.colormaps['tab20']
    col = {s: tab((s - 1) % 20) for s in range(1, 19)}
    whole = rows[rows['cell_x'] < 0]
    grey = summary['grey_pct'] or {}
    t0 = float(rows['mjd_ref'].min())
    t_end = float(rows['mjd'].max())
    scas = sorted(s for s in whole['sca'].unique() if s > 0)
    for ax, f in zip(axes, filters):
        t = whole[whole['filter'].str.upper() == f]
        ax.set_title(f, fontsize=10)
        for s in scas + [0]:
            g = t[t['sca'] == s].sort_values('mjd')
            if g.empty:
                continue
            c = cp._INK if s == 0 else col[s]
            ax.errorbar(g['mjd'] - t0, g['pct'], g['pct_err'], fmt='s' if s == 0 else 'o',
                        color=c, ms=4 if s == 0 else 3, capsize=0, lw=1, zorder=5 if s == 0 else 3)
            # model line: dense in time, grey offsets drawn at the epochs only
            tt = np.linspace(float(g['mjd_ref'].iloc[0]), t_end, 40)
            r = float(g['rate_nm_day'].iloc[0])
            tref, dref = float(g['mjd_ref'].iloc[0]), float(g['d0_nm'].iloc[0])
            m = [model.change_pct(f, dref + r * (x - tref), dref, coat) for x in tt]
            ax.plot(tt - t0, m, '-' if s == 0 else '--', color=c, lw=1.4 if s == 0 else 0.9,
                    zorder=4)
            if grey:
                ax.plot(g['mjd'] - t0, g['model_pct'], 'x', color=c, ms=5)
        ax.axhline(0, color=cp._TEXT, lw=0.6)
        ax.set_xlabel('days since reference', fontsize=9)
        ax.set_ylabel('flux change (%)', fontsize=9)

    # Change vs wavelength at the last epoch, field rate.
    ax = axes[len(filters)]
    lam = np.arange(0.45, 2.40, 0.005)
    rate = summary['field_rate_nm_day']
    d_last = summary['ice_last_nm']
    d_ref = summary['d0_nm_field']
    r_ref = np.abs(reflection(lam, d_ref, coat, summary['n_ice'])) ** 2
    r_last = np.abs(reflection(lam, d_last, coat, summary['n_ice'])) ** 2
    ax.plot(lam, 100 * ((1 - r_last) / (1 - r_ref) - 1), color=cp._TEXT, lw=1,
            label='monochromatic')
    fld = rows[(rows['sca'] == 0) & (rows['cell_x'] < 0)]
    if fld.empty:
        fld = whole
    last = fld.sort_values('mjd').groupby('filter').tail(1)
    for a in last.itertuples():
        fu = a.filter.upper()
        ax.errorbar(PIVOT_UM[fu], a.pct, a.pct_err, fmt='s', color=cp._INK, ms=4, capsize=2)
        ax.plot(PIVOT_UM[fu], a.model_pct, 'o', mfc='none', color='#e5a039', ms=7)
    ax.axhline(0, color=cp._TEXT, lw=0.6)
    ax.set_xlabel('wavelength (um)', fontsize=9)
    ax.set_ylabel('change at last epoch (%)', fontsize=9)
    ax.set_title(f'ice {d_ref:.1f} -> {d_last:.1f} nm in {summary["days_last"]:.1f} d',
                 fontsize=10)
    cp._note(ax, 'line: monochromatic\nsquare: measured\nring: band model', loc='lower left')

    ax = axes[len(filters) + 1]
    ax.plot(lam, 100 * np.abs(reflection(lam, 0.0, coat, summary['n_ice'])) ** 2,
            color=cp._TEXT, lw=1.5)
    ax.plot(lam, 100 * r_last, '--', color='#e5a039', lw=1.2)
    ax.set_xlabel('wavelength (um)', fontsize=9)
    ax.set_ylabel('reflectance R (%)', fontsize=9)
    ax.set_title(f'A/R: {coating_label(coat)}', fontsize=10 if len(coat.layers) == 1 else 8)
    ax2 = ax.twinx()
    ax2.plot(lam, np.degrees(np.angle(reflection(lam, 0.0, coat, summary['n_ice']))), ':',
             color='#3987e5', lw=1)
    ax2.set_ylabel('phase of r0 (deg)', fontsize=8, color='#3987e5')
    ax2.tick_params(colors='#3987e5', labelsize=7)
    cp._note(ax, 'solid: bare coating R0\ndashed: + ice at last epoch\ndotted: phase of r0',
             loc='upper right')
    items = [(cp._INK, f'field ({rate:.2f} nm/d)', 's', '-')]
    for s in scas:
        r = rates.loc[(rates['level'] == 'sca') & (rates['sca'] == s), 'rate_nm_day']
        items.append((col[s], f'SCA {s} ({float(r.iloc[0]):.2f} nm/d)' if len(r) else f'SCA {s}',
                      'o', '--'))
    if grey:
        items.append((cp._TEXT, 'model incl. grey offset (lines: ice only)', 'x', ''))
    sub = (f'chi2r {summary["chi2r"]:.2f}'
           + (', grey offset per epoch' if grey else ''))
    cp._finish(fig, plt, path, f'{title}: ice model fit ({sub})', legend=cp._legend(plt, items),
               ncol=min(8, len(items)))


def plot_rate_map(rates, cell, path, *, title, value='rate_nm_day'):
    """Rate (or its error, value='rate_err') per SCA (cell 4096) or per cell on
    the WFI focal plane, in roman-phot's mosaic layout."""
    import matplotlib
    backend = matplotlib.get_backend()
    from roman_phot import make_bkg_mosaic_png      # switches matplotlib to Agg
    if matplotlib.get_backend() != backend:
        matplotlib.use(backend)
    n = 4096 // cell
    maps = {}
    for s, g in rates.groupby('sca'):
        a = np.full((n, n), np.nan)
        if cell >= 4096:
            a[0, 0] = float(g[value].iloc[0])
        else:
            a[g['cell_y'].to_numpy(int), g['cell_x'].to_numpy(int)] = g[value].to_numpy()
        maps[int(s)] = a
    vals = np.concatenate([m[np.isfinite(m)] for m in maps.values()]) if maps else []
    if not len(vals):
        return None
    note = (f'{len(vals)} {"SCAs" if cell >= 4096 else "cells"}: median {np.median(vals):.3f}, '
            f'range {vals.min():.3f} to {vals.max():.3f} nm/day')
    with matplotlib.rc_context():
        make_bkg_mosaic_png(maps, path, superpixel=cell, stretch_mode='percentile',
                            pct_lo=2, pct_hi=98, quiet=True, title=title,
                            cbar_label='ice growth rate (nm/day)' if value == 'rate_nm_day'
                            else 'error of the ice growth rate (nm/day)', note=note, dpi=130)
    _log(f'wrote {path}')
    return path


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def parse_coating(spec):
    """'N,T_NM[,N2,T2_NM...]' (top layer first) -> flat tuple; 'fit' / None -> None."""
    if spec is None or str(spec).lower() == 'fit':
        return None
    try:
        v = tuple(float(x) for x in str(spec).split(','))
    except ValueError:
        v = ()
    if not v or len(v) % 2:
        raise argparse.ArgumentTypeError('--ice-coating needs N,T_NM (e.g. 1.9,160), '
                                         'N1,T1,N2,T2 for two layers, or fit')
    return v


def parse_d0(spec):
    """--ice-d0: a thickness in nm, 'fit' (one for all) or 'fit-region'."""
    v = str(spec).lower()
    if v in ('fit', 'fit-region'):
        return v
    try:
        return float(spec)
    except ValueError:
        raise argparse.ArgumentTypeError('--ice-d0 needs a thickness in nm, fit or fit-region')


def add_ice_args(ap, prefix='--ice-'):
    """The ice-model options (shared by roman-trend --ice and roman-ice)."""
    ap.add_argument(f'{prefix}n', dest='ice_n', type=float, default=N_ICE,
                    help='Refractive index of the ice')
    ap.add_argument(f'{prefix}d0', dest='ice_d0', type=parse_d0, default='fit-region',
                    metavar='NM|fit|fit-region',
                    help='Ice already on the coating at the reference epoch (nm); fit = one '
                         'value for every SCA; fit-region = one per SCA, per cell and for the '
                         'field')
    ap.add_argument(f'{prefix}grey', dest='ice_grey', action='store_true',
                    help='Also fit one grey offset per epoch, shared by every filter and SCA')
    ap.add_argument(f'{prefix}coating', dest='ice_coating', type=parse_coating, default=None,
                    metavar='N,T_NM[,N2,T2]|fit',
                    help='Fix the A/R coating (index, thickness in nm per layer, top first) '
                         'instead of fitting it')
    ap.add_argument(f'{prefix}layers', dest='ice_layers', type=int, choices=(1, 2), default=1,
                    help='Layers in the fitted A/R coating')
    ap.add_argument(f'{prefix}substrate-n', dest='ice_substrate_n', type=float, default=N_SUB,
                    help='Refractive index of the detector material under the coating')
    ap.add_argument(f'{prefix}sys-pct', dest='ice_sys_pct', type=float, default=0.0,
                    help='Systematic error (%%) added in quadrature to every trend point')
    ap.add_argument(f'{prefix}max-r0', dest='ice_max_r0', type=float, default=100 * R0_MAX,
                    help='Largest mean reflectance (%%) of the bare A/R coating over the eight '
                         'WFI bands (a soft limit; 0 = none)')


def run_from_args(tr, out, args, *, title='', cell=None):
    coat = args.ice_coating
    return run(tr, out, title=title, cell=cell, n_ice=args.ice_n,
               d0=args.ice_d0 if isinstance(args.ice_d0, float) else 0.0,
               fit_d0={'fit': 'global', 'fit-region': 'region'}.get(args.ice_d0, False),
               coating=coating_from(coat, args.ice_substrate_n) if coat else None,
               n_sub=args.ice_substrate_n, n_layers=args.ice_layers, fit_grey=args.ice_grey,
               sys_pct=args.ice_sys_pct,
               r0_max=args.ice_max_r0 / 100.0)


def build_parser():
    ap = argparse.ArgumentParser(
        prog='roman-ice',
        description='Fit a thin-film ice model (ice on a one-layer A/R coating on HgCdTe, '
                    'thickness growing linearly in time) to a roman-trend trend table: the '
                    'coating, and the ice growth rate per SCA and per cell.',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument('trend_csv', help="roman-trend's {prefix}_trend.csv")
    ap.add_argument('--cell', type=int, default=None,
                    help='Cell size the trend table was made with (for the cell map)')
    ap.add_argument('--filter', default=None, help='Filters to fit, e.g. F087,F106 (default: all)')
    ap.add_argument('--scas', default=None, help='SCAs to fit (default: all)')
    ap.add_argument('--out-dir', default=None, help='Output folder (default: next to the table)')
    ap.add_argument('--name', default=None,
                    help='Output prefix (default: the table name without _trend.csv)')
    add_ice_args(ap)
    return ap


@roman_cmdlog.logged('roman-ice')
def main(argv=None):
    import matplotlib
    matplotlib.use('Agg')
    import pandas as pd
    args = build_parser().parse_args(argv)
    tr = pd.read_csv(args.trend_csv)
    if args.filter:
        keep = {f.strip().lower() for f in args.filter.split(',')}
        tr = tr[tr['filter'].str.lower().isin(keep)]
    if args.scas:
        keep = {int(s) for s in args.scas.split(',')}
        tr = tr[tr['sca'].isin(keep | {0})]
    base = os.path.basename(args.trend_csv)
    name = args.name or (base[:-len('_trend.csv')] if base.endswith('_trend.csv')
                         else os.path.splitext(base)[0])
    out_dir = args.out_dir or os.path.dirname(os.path.abspath(args.trend_csv))
    os.makedirs(out_dir, exist_ok=True)
    out = lambda s: os.path.join(out_dir, f'{name}_{s}')     # noqa: E731
    cell = args.cell
    if cell is None and (tr['cell_x'] >= 0).any():
        _log('the table has cells; give --cell for the cell map')
    return 0 if run_from_args(tr, out, args, title=name, cell=cell) is not None else 1


if __name__ == '__main__':
    sys.exit(main())
