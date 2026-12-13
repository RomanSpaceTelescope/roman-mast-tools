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
uses a flat-F_nu spectrum for every star unless --ice-sed bb (a blackbody of
the stars' colour; on roman-trend's {prefix}_trend_color.csv one per colour
group, all groups sharing the rates: the colour dependence of the change
measures how it varies inside each band; writes {prefix}_ice_color.{csv,png}).
"""

import argparse
import functools
import json
import os
import sys
from collections import namedtuple

import numpy as np

import roman_catalog_plots as cp
import roman_cmdlog

N_ICE = 1.29            # water ice, 0.6-2.3 um (porous vapour-deposited ice can be lower)
N_SUB = 3.5             # HgCdTe (2.5 um cutoff), near-IR
STEP_UM = 0.01          # sampling of the embedded throughput table
FINE_UM = 0.002         # band-average grid

Coating = namedtuple('Coating', 'layers n_sub')    # layers: ((n, t_nm), ...) from the top
# --ice-substrate free: whatever is under the ice, as one complex reflectance
# from vacuum per filter ({filter: r0}), constant across the band.
FreeSubstrate = namedtuple('FreeSubstrate', 'r0')

# --ice-substrate spline: r0(lambda) a smooth complex curve, Re and Im at knots
# spaced evenly in wavenumber 1/lambda (thin-film phases are linear in it),
# natural cubic between them; band-averaged like the coating.
SPLINE_UM = (0.45, 2.40)
SPLINE_BOUNDS = (-0.8, 0.8)      # Re, Im of r0 at a knot
R0_LAM_MAX = 0.15               # spline: bare reflectance R0 allowed at any wavelength


class SplineSubstrate:
    def __init__(self, values):
        from scipy.interpolate import CubicSpline
        v = np.asarray(values, float)
        self.values = v
        # knots evenly in log lambda (evenly in 1/lambda put half of them at or
        # below F062, the only band there: unconstrained, R0 up to 80 %)
        self.sigma = 1.0 / np.geomspace(SPLINE_UM[1], SPLINE_UM[0], len(v) // 2)
        self._re = CubicSpline(self.sigma, v[0::2], bc_type='natural')
        self._im = CubicSpline(self.sigma, v[1::2], bc_type='natural')

    def r0(self, lam_um):
        s = 1.0 / np.asarray(lam_um, float)
        return self._re(s) + 1j * self._im(s)


def spline_basis(n_knots, lam_um):
    """Matrix B with r0(lam) = B @ knot values (Re or Im alone): the spline is
    linear in its knot values."""
    eye = np.eye(n_knots)
    out = []
    for k in range(n_knots):
        v = np.zeros(2 * n_knots)
        v[0::2] = eye[k]
        out.append(SplineSubstrate(v).r0(lam_um).real)
    return np.array(out).T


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

_FALLBACK_WARNED = []


def stpsf_data_root():
    """STPSF data folder: $STPSF_PATH, else where stpsf itself finds it, else None."""
    root = os.environ.get('STPSF_PATH')
    if root:
        return root
    try:
        import stpsf
        return stpsf.utils.get_stpsf_data_path()
    except BaseException:
        return None


def throughput(filt, sca=None):
    """(lambda in um, system throughput) of a WFI filter: the stpsf per-SCA
    file under $STPSF_PATH when there is one, else the embedded WFI01 table."""
    f = filt.upper()
    root = stpsf_data_root()
    if sca and root:
        path = os.path.join(root, 'WFI', 'filters', f'WFI{int(sca):02d}', f'{f}_throughput.fits')
        if os.path.exists(path):
            from astropy.io import fits
            d = fits.getdata(path)
            return np.asarray(d['WAVELENGTH'], float) / 1e4, np.asarray(d['THROUGHPUT'], float)
    if sca and not _FALLBACK_WARNED:
        _FALLBACK_WARNED.append(1)
        import warnings
        warnings.warn('roman_ice.throughput: no STPSF data files found, so every SCA uses '
                      'the embedded WFI01 table (band edges 0.004-0.01 um off); install '
                      'them and set STPSF_PATH (INSTALL.md)')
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


# --ice-sed bb: each star's spectrum as a blackbody whose synthetic AB colour
# matches the measured one (stars: within ~0.1 mag over F062-F213 down to K;
# M dwarfs' molecular bands are not in it). The photon-counting weight of a
# source with F_nu is throughput / lambda x F_nu, i.e. band_weights x F_nu.
HC_K_UM = 14387.77              # hc / k in um K
BB_T_RANGE = (1200.0, 60000.0)


def bb_fnu(lam_um, temp):
    """Blackbody F_nu (arbitrary scale) at lam_um; temp None = flat F_nu."""
    lam_um = np.asarray(lam_um, float)
    if temp is None:
        return np.ones_like(lam_um)
    x = HC_K_UM / (lam_um * float(temp))
    return 1.0 / (lam_um ** 3 * np.expm1(np.minimum(x, 700.0)))


# --ice-sed stars: the colour group's median SED from roman-trend's
# star_colors.csv (median of mag_f - mag_F158 over stars measured in every
# filter used), log F_nu linear in log lambda between the band pivots, the
# end slopes extended. F146 is left out: in 1043 its catalog magnitudes sit
# ~1.35 mag below F129/F158 for every colour (a zeropoint problem), and it
# overlaps both.
SED_FILTERS = ('F062', 'F087', 'F106', 'F129', 'F158', 'F184', 'F213')


class PivotSED:
    """F_nu(lambda) through (pivot um, AB mag) points: log F_nu linear in log lambda."""

    def __init__(self, lam_um, mags):
        o = np.argsort(lam_um)
        self.x = np.log(np.asarray(lam_um, float)[o])
        self.y = -0.4 * np.log(10.0) * np.asarray(mags, float)[o]

    def __call__(self, lam_um):
        x = np.log(np.asarray(lam_um, float))
        y = np.interp(x, self.x, self.y)
        lo, hi = x < self.x[0], x > self.x[-1]
        y[lo] = self.y[0] + (x[lo] - self.x[0]) * (self.y[1] - self.y[0]) / (self.x[1] - self.x[0])
        y[hi] = self.y[-1] + (x[hi] - self.x[-1]) * ((self.y[-1] - self.y[-2])
                                                    / (self.x[-1] - self.x[-2]))
        return np.exp(y)


def star_seds(path, filters=SED_FILTERS):
    """{colour group: PivotSED} from roman-trend's {prefix}_star_colors.csv, and
    {group: (n stars, {filter: median mag - F158})} for the log."""
    import pandas as pd
    s = pd.read_csv(path)
    fs = [f for f in filters if f'mag_{f.lower()}' in s and f in PIVOT_UM]
    cols = [f'mag_{f.lower()}' for f in fs]
    s = s[s[cols].notna().all(axis=1) & s['color_group'].gt(0)]
    ref = 'mag_f158' if 'mag_f158' in cols else cols[0]
    seds, info = {}, {}
    for g, d in s.groupby('color_group'):
        m = d[cols].sub(d[ref], axis=0).median()
        seds[int(g)] = PivotSED([PIVOT_UM[f] for f in fs], m.to_numpy(float))
        info[int(g)] = (len(d), dict(zip(fs, m.round(3).tolist())))
    return seds, info


class CompositeSED:
    """Mean spectrum of many stars for the band averages (--ice-sed measured):
    each star's F_nu is normalized to its mean over the wavelengths asked for
    (one band's grid), so every star counts once in every band, as in
    roman-trend's median over stars. logf: log10 F_nu, one row per star, on lam_um."""

    def __init__(self, lam_um, logf):
        self.lam = np.asarray(lam_um, float)
        self.logf = np.asarray(logf, float)
        self._cache = {}

    def __len__(self):
        return len(self.logf)

    def __call__(self, lam_um):
        lam = np.asarray(lam_um, float)
        key = (lam.size, float(lam[0]), float(lam[-1]))
        if key not in self._cache:
            j = np.clip(np.searchsorted(self.lam, lam) - 1, 0, self.lam.size - 2)
            t = np.clip((lam - self.lam[j]) / (self.lam[j + 1] - self.lam[j]), 0.0, 1.0)
            acc = np.zeros(lam.size)
            for i in range(0, len(self.logf), 2000):      # bounded memory
                y = self.logf[i:i + 2000]
                F = 10.0 ** (y[:, j] * (1 - t) + y[:, j + 1] * t)
                acc += (F / F.mean(axis=1, keepdims=True)).sum(axis=0)
            self._cache[key] = acc / len(self.logf)
        return self._cache[key]


def measured_seds(seds_path, star_colors=None, filters=SED_FILTERS):
    """({0: all stars, group: that colour group's stars} -> CompositeSED, info)
    from roman-seds' {prefix}_seds.npz. With roman-trend's star_colors.csv only
    the trend's stars are used, by colour group; a trend star without a
    measured SED gets its own Roman-magnitude spectrum (PivotSED)."""
    import pandas as pd
    import roman_seds
    lam, index, logf, optical, nir = roman_seds.load_seds(seds_path)
    if star_colors is None:
        return ({0: CompositeSED(lam, logf)},
                {0: dict(n_stars=len(logf), n_measured=len(logf),
                         n_xp=int(np.sum(optical == 'xp')), n_2mass=int(np.sum(nir == '2mass')))})
    s = pd.read_csv(star_colors)
    s['roman_source_id'] = s['roman_source_id'].astype(str)
    if 'color_group' not in s:
        s['color_group'] = 0
    fs = [f for f in filters if f'mag_{f.lower()}' in s and f in PIVOT_UM]
    rows, piv = [], []
    for sid, mags in zip(s['roman_source_id'], s[[f'mag_{f.lower()}' for f in fs]].to_numpy(float)):
        i = index.get(sid)
        if i is not None:
            rows.append(logf[i])
            piv.append(False)
            continue
        ok = np.isfinite(mags)
        if ok.sum() < 2:
            rows.append(np.full(lam.size, np.nan))
        else:
            sed = PivotSED([PIVOT_UM[f] for f, k in zip(fs, ok) if k], mags[ok])
            rows.append(np.log10(sed(lam)))
        piv.append(True)
    L = np.array(rows)
    piv = np.array(piv)
    good = np.isfinite(L).all(axis=1)
    src_opt = np.array([optical[index[x]] if x in index else 'roman' for x in s['roman_source_id']])
    src_nir = np.array([nir[index[x]] if x in index else 'roman' for x in s['roman_source_id']])
    seds, info = {}, {}
    grp = s['color_group'].to_numpy(int)
    for g in [0] + sorted(set(grp[grp > 0])):
        m = good & ((grp == g) if g else np.ones(len(s), bool))
        if not m.any():
            continue
        seds[int(g)] = CompositeSED(lam, L[m])
        info[int(g)] = dict(n_stars=int(m.sum()), n_measured=int((m & ~piv).sum()),
                            n_xp=int((m & (src_opt == 'xp')).sum()),
                            n_2mass=int((m & (src_nir == '2mass')).sum()))
    return seds, info


def bb_color(f1, f2, temp):
    """Synthetic AB colour f1 - f2 of a blackbody (photon-counting bands)."""
    def mean_fnu(f):
        grid, w = band_weights(f)
        return float(np.sum(w * bb_fnu(grid, temp)))
    return -2.5 * np.log10(mean_fnu(f1) / mean_fnu(f2))


def bb_temp_for_color(color, f1, f2):
    """Blackbody temperature whose AB colour f1 - f2 is `color` (clipped to BB_T_RANGE)."""
    from scipy.optimize import brentq
    lo, hi = np.log(BB_T_RANGE)
    g = lambda lt: bb_color(f1, f2, np.exp(lt)) - color          # noqa: E731
    if g(lo) <= 0:          # redder than the coolest (colour falls with T)
        return BB_T_RANGE[0]
    if g(hi) >= 0:          # bluer than the hottest
        return BB_T_RANGE[1]
    return float(np.exp(brentq(g, lo, hi)))


def coating_from(params, n_sub=N_SUB):
    """Coating from a flat (n1, t1, n2, t2, ...) sequence, top layer first."""
    p = [float(v) for v in params]
    return Coating(tuple(zip(p[0::2], p[1::2])), float(n_sub))


def free_from(params, filters):
    """FreeSubstrate from a flat (|r0|, phase in rad) sequence, one pair per filter."""
    p = [float(v) for v in params]
    return FreeSubstrate({f: p[2 * i] * np.exp(1j * p[2 * i + 1])
                          for i, f in enumerate(filters)})


def coating_label(coat):
    if isinstance(coat, FreeSubstrate):
        return 'free r0 per filter'
    if isinstance(coat, SplineSubstrate):
        return f'smooth r0(λ), {len(coat.sigma)} knots'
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


def free_reflection(lam_um, d_ice_nm, r0, n_ice=N_ICE):
    """Amplitude reflectance of ice (d_ice_nm) on a substrate whose bare
    reflectance from vacuum is r0 (two-interface Airy sum; d = 0 gives r0)."""
    lam_um = np.asarray(lam_um, float)
    if not d_ice_nm:
        return np.broadcast_to(np.asarray(r0, complex), lam_um.shape).copy()
    r1 = (1.0 - n_ice) / (1.0 + n_ice)
    r_sub = (r0 - r1) / (1.0 - r1 * r0)          # the same substrate seen from inside the ice
    e = np.exp(-4j * np.pi * n_ice * d_ice_nm / (1000.0 * lam_um))
    return (r1 + r_sub * e) / (1.0 + r1 * r_sub * e)


def reflection_any(lam_um, d_ice_nm, coat, n_ice=N_ICE, filt=None):
    """reflection() for a Coating, free_reflection() with filt's r0 for a FreeSubstrate."""
    if isinstance(coat, FreeSubstrate):
        return free_reflection(lam_um, d_ice_nm, coat.r0[filt.upper()], n_ice)
    if isinstance(coat, SplineSubstrate):
        return free_reflection(lam_um, d_ice_nm, coat.r0(lam_um), n_ice)
    return reflection(lam_um, d_ice_nm, coat, n_ice)


def sca_throughput_file(filt, sca):
    root = stpsf_data_root()
    if not (sca and root):
        return None
    path = os.path.join(root, 'WFI', 'filters', f'WFI{int(sca):02d}',
                        f'{filt.upper()}_throughput.fits')
    return path if os.path.exists(path) else None


class IceModel:
    """Band-averaged detected fraction <1 - R>_f for a set of filters; with
    scas, each SCA's own stpsf throughput where $STPSF_PATH has it (else, and
    for sca 0 = the field, WFI01's). seds: {key: blackbody temperature, or a
    callable F_nu(lambda um), or None (flat F_nu)}; band_T's sed picks one
    (0 / missing = flat F_nu)."""

    def __init__(self, filters, n_ice=N_ICE, sca=None, scas=(), seds=None):
        self.n_ice = n_ice
        self.seds = dict(seds or {})
        self.bands = {f.upper(): band_weights(f, sca) for f in filters}
        self.bands_sca = {(int(s), f.upper()): band_weights(f, s)
                          for s in scas for f in filters if sca_throughput_file(f, s)}
        self._sed_w = {}

    def weights(self, filt, sca=0, sed=0):
        f = filt.upper()
        base = self.bands_sca.get((int(sca), f)) or self.bands[f]
        temp = self.seds.get(sed)
        if temp is None:
            return base
        k = (int(sca), f, sed)
        if k not in self._sed_w:
            w = base[1] * (temp(base[0]) if callable(temp) else bb_fnu(base[0], temp))
            self._sed_w[k] = (base[0], w / w.sum())
        return self._sed_w[k]

    def band_T(self, filt, d_nm, coating, sca=0, sed=0):
        f = filt.upper()
        lam, w = self.weights(f, sca, sed)
        r = reflection_any(lam, d_nm, coating, self.n_ice, f)
        return float(np.sum(w * (1.0 - np.abs(r) ** 2)))

    def change_pct(self, filt, d_nm, d_ref_nm, coating, sca=0, sed=0):
        """Throughput change (%) at ice thickness d vs d_ref (+ = more light)."""
        return 100.0 * (self.band_T(filt, d_nm, coating, sca, sed)
                        / self.band_T(filt, d_ref_nm, coating, sca, sed) - 1.0)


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
    keys = ['filter', 'sca', 'cell_x', 'cell_y'] + (['color_group'] if 'color_group' in t
                                                     else [])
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
    (whatever filters are fitted: the coating is the same); a FreeSubstrate:
    the mean over its own filters."""
    if isinstance(coat, FreeSubstrate):
        return float(np.mean([abs(r) ** 2 for r in coat.r0.values()]))
    m = _all_bands()
    return 1.0 - float(np.mean([m.band_T(f, 0.0, coat) for f in m.bands]))


class _Problem:
    """Residuals of the trend points for the parameters
    [n_c, t_c per layer] (unless the coating is fixed) + d0 (one with fit_d0
    'global', one per region with 'region') + grey per epoch (fit_grey) + one
    rate per region. Ice thickness d = d0 + rate (t - t_ref)."""

    def __init__(self, rows, model, *, coating=None, n_sub=N_SUB, n_layers=1, d0=0.0,
                 fit_d0=False, grey=None, fit_grey=False, sys_pct=0.0, r0_max=R0_MAX,
                 substrate='coating', growth='linear', tau=None, n_knots=8, smooth=0.0,
                 r0_lam_max=R0_LAM_MAX):
        self.r0_lam_max = r0_lam_max
        self.kw = dict(n_sub=n_sub, d0=d0, fit_d0=fit_d0, grey=grey, fit_grey=fit_grey,
                       sys_pct=sys_pct, r0_max=r0_max, growth=growth, tau=tau,
                       r0_lam_max=r0_lam_max)
        self.rows, self.model, self.n_sub, self.r0_max = rows, model, n_sub, r0_max
        self.fixed = coating
        # substrate 'free': (|r0|, phase) per filter instead of coating layers;
        # 'spline': (Re, Im) of r0 at n_knots knots (evenly in log lambda), R0 <= r0_lam_max
        self.free = coating is None and substrate == 'free'
        self.spline = coating is None and substrate == 'spline'
        self.n_knots, self.smooth = n_knots, smooth
        self.free_filters = sorted(model.bands)
        self.f = rows['filter'].str.upper().to_numpy()
        self.s = rows['sca'].to_numpy(int)
        # spectrum key per point (IceModel.seds; the colour group), 0 = flat F_nu
        self.e = (rows['sed'].to_numpy(int) if 'sed' in rows else np.zeros(len(rows), int))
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
        self.n_layers = (len(coating.layers) if isinstance(coating, Coating) else
                         0 if coating is not None or self.free or self.spline else n_layers)
        self.n_coat = (0 if coating is not None else
                       2 * len(self.free_filters) if self.free else
                       2 * n_knots if self.spline else 2 * n_layers)
        self.n_d0 = {'global': 1, 'region': n_r}.get(fit_d0, 0)
        self.n_grey = len(self.epochs) if fit_grey else 0
        # growth 'sqrt': d = d0 + rate x grow_dt(t - t_ref, tau), tau fitted
        # (one, after the grey offsets) unless given; self.tau = its start value
        self.fit_tau = growth == 'sqrt' and tau is None
        self.tau = (TAU_START if self.fit_tau else tau) if growth == 'sqrt' else None
        self.n_glob = self.n_coat + self.n_d0 + self.n_grey + int(self.fit_tau)

    def tau_of(self, p):
        return float(np.asarray(p, float)[self.n_glob - 1]) if self.fit_tau else self.tau

    def split(self, p):
        """(coating, d0 per region, grey per epoch, rate per region)."""
        p = np.asarray(p, float)
        coat = self.coat(p)
        k = self.n_coat
        d0 = (np.full(len(self.regions), p[k]) if self.fit_d0 == 'global'
              else p[k:k + self.n_d0] if self.fit_d0 == 'region' else self.d0)
        k += self.n_d0
        grey = p[k:k + self.n_grey] if self.fit_grey else self.grey_fixed
        rates = p[self.n_glob:]
        return coat, d0, grey, rates

    def coat(self, p):
        if self.fixed is not None:
            return self.fixed
        head = np.asarray(p, float)[:self.n_coat]
        if self.spline:
            return SplineSubstrate(head)
        return free_from(head, self.free_filters) if self.free else coating_from(head, self.n_sub)

    def predict(self, p):
        coat, d0, grey, rates = self.split(p)
        r, dref = rates[self.ireg], d0[self.ireg]
        d = dref + r * grow_dt(self.t - self.tref, self.tau_of(p))
        cache = {}
        out = np.empty(len(self.y))
        for i in range(len(self.y)):
            f, s, e = self.f[i], self.s[i], self.e[i]
            for dd in (d[i], dref[i]):
                k = (f, s, e, round(float(dd), 9))
                if k not in cache:
                    cache[k] = self.model.band_T(f, dd, coat, s, e)
            out[i] = 100.0 * (cache[(f, s, e, round(float(d[i]), 9))]
                              / cache[(f, s, e, round(float(dref[i]), 9))] - 1.0)
        return out + grey[self.iep]

    def mean_r0(self, coat):
        return mean_r0(coat)

    def sparsity(self, p):
        """Jacobian structure for least_squares: a point depends on every global
        parameter and its own region's rate; the penalty rows on the globals.
        None with few regions (dense is as fast)."""
        if len(self.regions) < 8:
            return None
        from scipy.sparse import lil_matrix
        n_y = len(self.y)
        m = lil_matrix((len(self.resid(p)), len(p)), dtype=int)
        m[:, :self.n_glob] = 1
        m[np.arange(n_y), self.n_glob + self.ireg] = 1
        return m

    def resid(self, p):
        r = (self.predict(p) - self.y) / self.sig
        if self.fixed is None and self.r0_max:
            # An A/R coating: the detector QE (~0.9) leaves no room for a coating
            # that reflects much. Without this the fit can trade a thick, strongly
            # reflecting layer (R0 up to 30 %) against the rates.
            pen = max(0.0, self.mean_r0(self.split(p)[0]) - self.r0_max) / R0_SOFT
            r = np.append(r, pen)
        if self.spline:
            coat = self.coat(p)
            a2 = np.abs(coat.r0(_SPLINE_CHECK_UM)) ** 2
            r = np.append(r, np.sum(np.clip(a2 - self.r0_lam_max, 0, None)) / R0_SOFT)
            if self.smooth:     # second differences of Re and Im over the knots
                r = np.concatenate([r, self.smooth * np.diff(coat.values[0::2], 2),
                                    self.smooth * np.diff(coat.values[1::2], 2)])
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
        for i, (f, sc, e, dd) in enumerate(zip(self.f, self.s, self.e, d0[self.ireg])):
            k = (f, sc, e, float(dd))
            if k not in slope:
                slope[k] = 100.0 * (self.model.band_T(f, dd + h, coat, sc, e)
                                    / self.model.band_T(f, dd, coat, sc, e) - 1.0) / h
            s[i] = slope[k]
        n_r = len(self.regions)
        a = np.zeros((len(self.y), self.n_grey + n_r))
        a[np.arange(len(self.y)), self.n_grey + self.ireg] = s * grow_dt(self.t - self.tref,
                                                                          self.tau)
        if self.fit_grey:
            a[np.arange(len(self.y)), self.iep] = 1.0
        y = self.y - (0.0 if self.fit_grey else self.grey_fixed[self.iep])
        w = 1.0 / self.sig
        sol, *_ = np.linalg.lstsq(a * w[:, None], y * w, rcond=None)
        chi2 = float(np.sum(((a @ sol - y) * w) ** 2))
        if self.fit_tau:        # [grey, tau (start value), rates], as the parameters
            sol = np.insert(sol, self.n_grey, self.tau)
        return sol, chi2


# growth 'sqrt': rate(t) = rate x sqrt(tau / (tau + t - t_ref)) (diffusion-limited
# slow-down), so d - d0 = 2 rate tau (sqrt(1 + dt / tau) - 1); tau -> inf = linear.
TAU_START = 30.0
TAU_GRID = (5.0, 15.0, 50.0, 1000.0)
TAU_BOUNDS = (0.3, 1e5)


def grow_dt(dt, tau):
    """Effective growth time: dt (linear) or 2 tau (sqrt(1 + dt / tau) - 1)."""
    dt = np.asarray(dt, float)
    if tau is None:
        return dt
    return 2.0 * tau * (np.sqrt(1.0 + dt / tau) - 1.0)


# d0 start grid: up to 2 um, fine enough to land in the right interference
# fringe (a 1 um layer shifts its fringes by a full period for ~ lambda / 2.6).
D0_GRID = tuple(np.arange(0.0, 2001.0, 20.0))
D0_BOUNDS = (0.0, 2000.0)


FREE_AMP_BOUNDS = (0.0, 0.7)                     # |r0| per filter (R0 up to 49 %)
FREE_PHASE_GRID = tuple(np.arange(-np.pi, np.pi, np.pi / 12))
FREE_AMP_GRID = (0.15, 0.25, 0.35)


def _free_start(prob):
    """Start values for substrate 'free': one shared (|r0|, phase) on a grid,
    then each filter's own on the grid in turn (two sweeps), rates (and grey)
    from the linear model, judged by the full non-linear chi2 (growing ice
    passes a quarter wave in F062 within the run, so the linear chi2 misleads)."""
    nf = len(prob.free_filters)

    def score(head):
        sol, _ = prob.linear_start(free_from(head, prob.free_filters))
        p = np.concatenate([head, sol])
        return float(np.sum(prob.resid(p) ** 2)), p

    best = None
    for tau in (TAU_GRID if prob.fit_tau else (prob.tau,)):
        prob.tau = tau
        for a in FREE_AMP_GRID:
            for ph in FREE_PHASE_GRID[::2]:
                c, p = score(np.tile([a, ph], nf))
                if best is None or c < best[0]:
                    best = (c, p, tau)
    prob.tau = best[2]
    best = best[:2]
    for _ in range(2):
        for i in range(nf):
            for a in FREE_AMP_GRID:
                for ph in FREE_PHASE_GRID:
                    head = best[1][:2 * nf].copy()
                    head[2 * i:2 * i + 2] = (a, ph)
                    c, p = score(head)
                    if c < best[0]:
                        best = (c, p)
    return best[1]


_SPLINE_CHECK_UM = np.linspace(SPLINE_UM[0], SPLINE_UM[1], 60)


QE_ERR = 0.05                    # relative uncertainty of the measured QE


def qe_r0_cap(path, flat=R0_LAM_MAX, qe_err=QE_ERR):
    """Per-wavelength cap on the bare reflectance from a measured QE table
    (ECSV: wavelength in nm + one column per SCU, e.g. WFI_Quantum_efficiency.ecsv):
    R0 <= 1 - QE (all light that enters is detected at best), with QE lowered
    by its relative uncertainty qe_err, median over the detectors (r0 is
    shared), and never above `flat`; on _SPLINE_CHECK_UM. An upper bound only:
    QE also has internal losses, so R0 can be anywhere below."""
    from astropy.table import Table
    t = Table.read(path)
    w = np.asarray(t['wavelength'], float) / 1000.0
    cols = [c for c in t.colnames if c != 'wavelength']
    qe = np.median(np.array([np.asarray(t[c], float) for c in cols]), axis=0)
    cap = np.interp(_SPLINE_CHECK_UM, w, 1.0 - qe * (1.0 - qe_err))   # flat beyond the table
    return np.minimum(cap, flat)


def _spline_start(prob):
    """Start values for substrate 'spline': the free-per-filter fit of the same
    rows, its r0 put on the knots (least squares at the band pivots, plus a
    weak second-difference term so knots between pivots stay smooth); grey,
    tau and rates taken over as they are."""
    free = _Problem(prob.rows, prob.model, substrate='free', **prob.kw)
    pf = _solve(free, _free_start(free), *_bounds(free))[0]
    coat = free.coat(pf)
    fs = [f for f in free.free_filters if f in PIVOT_UM]
    b = spline_basis(prob.n_knots, [PIVOT_UM[f] for f in fs])
    d2 = 0.1 * np.diff(np.eye(prob.n_knots), 2, axis=0)
    a = np.vstack([b, d2])
    head = np.empty(2 * prob.n_knots)
    for j, part in ((0, np.real), (1, np.imag)):
        y = np.concatenate([[part(coat.r0[f]) for f in fs], np.zeros(len(d2))])
        head[j::2] = np.linalg.lstsq(a, y, rcond=None)[0]
    head = np.clip(head, SPLINE_BOUNDS[0] + 1e-6, SPLINE_BOUNDS[1] - 1e-6)
    _log(f'spline start from the free-per-filter fit (chi2r '
         f'{np.sum(free.resid(pf)[:len(free.y)] ** 2) / max(1, len(free.y) - len(pf)):.1f})')
    return np.concatenate([head, pf[free.n_coat:]])


def _grid_start(prob):
    """Start values [coating?, d0?, grey?, rates] from a grid over the coating
    (when free) and one d0 (when fitted), rates from the linear model; with
    fit_d0 'region', then each region's d0 on the grid in turn."""
    if prob.free:
        return _free_start(prob)
    if prob.spline:
        return _spline_start(prob)
    coats =([prob.fixed] if prob.fixed is not None else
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
    res = least_squares(prob.resid, p0, bounds=(lo, hi), x_scale='jac', diff_step=1e-4,
                        jac_sparsity=prob.sparsity(p0))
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
    if prob.free:
        lo += [FREE_AMP_BOUNDS[0], -2 * np.pi] * len(prob.free_filters)
        hi += [FREE_AMP_BOUNDS[1], 2 * np.pi] * len(prob.free_filters)
    elif prob.spline:
        lo += [SPLINE_BOUNDS[0]] * prob.n_coat
        hi += [SPLINE_BOUNDS[1]] * prob.n_coat
    elif prob.fixed is None:
        lo += [COATING_BOUNDS[0][0], COATING_BOUNDS[1][0]] * prob.n_layers
        hi += [COATING_BOUNDS[0][1], COATING_BOUNDS[1][1]] * prob.n_layers
    lo += [D0_BOUNDS[0]] * prob.n_d0
    hi += [D0_BOUNDS[1]] * prob.n_d0
    lo += [-np.inf] * prob.n_grey + [TAU_BOUNDS[0]] * int(prob.fit_tau)
    hi += [np.inf] * prob.n_grey + [TAU_BOUNDS[1]] * int(prob.fit_tau)
    n = len(prob.regions)
    return lo + [-np.inf] * n, hi + [np.inf] * n


def fit_global(rows, model, *, coating=None, n_sub=N_SUB, n_layers=1, d0=0.0, fit_d0=False,
               fit_grey=False, sys_pct=0.0, r0_max=R0_MAX, substrate='coating',
               growth='linear', n_knots=8, smooth=0.0, p0=None, r0_lam_max=R0_LAM_MAX,
               starts=()):
    """Stage 1: coating (unless given; substrate 'free' = |r0| and phase per
    filter, 'spline' = smooth r0(lambda)) + d0 (fit_d0 'global' or 'region') +
    grey offsets (fit_grey) + tau (growth 'sqrt') + one rate per region of
    `rows`, jointly over every filter and epoch. The coating's mean reflectance
    over the eight bands (free: over the fitted filters) is held below r0_max
    (0 = no limit). p0: start values (a previous fit of the same problem).
    starts: spline knot vectors (re, im interleaved) tried as well; lowest chi2 wins."""
    prob = _Problem(rows, model, coating=coating, n_sub=n_sub, n_layers=n_layers, d0=d0,
                    fit_d0=fit_d0, fit_grey=fit_grey, sys_pct=sys_pct, r0_max=r0_max,
                    substrate=substrate, growth=growth, n_knots=n_knots, smooth=smooth,
                    r0_lam_max=r0_lam_max)
    n_r = len(prob.regions)
    p, err, cov, chi2, dof = _solve(prob, _grid_start(prob) if p0 is None else p0,
                                    *_bounds(prob))
    if prob.spline and p0 is None:
        # Other spline starts (knots of earlier fits, rates from the linear model):
        # 1043 per-SCA r0 + cells found a second branch (higher |r0|, lower rate).
        for i, head in enumerate(starts):
            head = np.clip(np.asarray(head, float), SPLINE_BOUNDS[0] + 1e-6,
                           SPLINE_BOUNDS[1] - 1e-6)
            if len(head) != prob.n_coat:
                _log(f'start {i + 1}: {len(head) // 2} knots, not {prob.n_knots}: skipped')
                continue
            q = np.concatenate([head, prob.linear_start(SplineSubstrate(head))[0]])
            cand = _solve(prob, q, *_bounds(prob))
            _log(f'start {i + 1}: chi2 {cand[3]:.1f} vs {chi2:.1f}, median rate '
                 f'{np.median(cand[0][prob.n_glob:]):.2f} vs {np.median(p[prob.n_glob:]):.2f}')
            if cand[3] < chi2 - 1e-6:
                p, err, cov, chi2, dof = cand
    if (prob.free or prob.spline) and np.median(p[prob.n_glob:]) < 0:
        # With d0 = 0, (rate, phase of r0) -> (-rate, -phase) conjugates r: the
        # same |r|^2, so the sign is a convention. Report growth. (Free: the
        # phases; spline: Im at the knots, both at the odd indices.)
        p = p.copy()
        p[1:prob.n_coat:2] *= -1
        p[prob.n_glob:] *= -1
        if cov is not None:
            s = np.ones(len(p))
            s[1:prob.n_coat:2] = s[prob.n_glob:] = -1
            cov = cov * np.outer(s, s)
    coat, d0s, grey, rates = prob.split(p)
    k = prob.n_coat
    if fit_d0 == 'global':
        d0_err = np.full(n_r, err[k])
    elif fit_d0 == 'region':
        d0_err = err[k:k + n_r]
    else:
        d0_err = np.zeros(n_r)
    if isinstance(coat, FreeSubstrate):
        cdesc = {'free': True, 'bands': {}, 'fitted': coating is None}
        for i, f in enumerate(sorted(coat.r0)):
            r = coat.r0[f]
            a_err = float(err[2 * i]) if k else 0.0
            cdesc['bands'][f] = {
                'R0_pct': 100.0 * abs(r) ** 2, 'R0_pct_err': 200.0 * abs(r) * a_err,
                'phase_deg': float(np.degrees(np.angle(r))),
                'phase_deg_err': float(np.degrees(err[2 * i + 1])) if k else 0.0}
    elif isinstance(coat, SplineSubstrate):
        r = coat.r0(1.0 / coat.sigma)
        cdesc = {'spline': True, 'fitted': True, 'smooth': smooth,
                 'knots': [{'lambda_um': float(1.0 / s), 're': float(v.real),
                            'im': float(v.imag), 're_err': float(err[2 * i]),
                            'im_err': float(err[2 * i + 1]), 'R0_pct': 100.0 * abs(v) ** 2,
                            'phase_deg': float(np.degrees(np.angle(v)))}
                           for i, (s, v) in enumerate(zip(coat.sigma, r))],
                 'bands': {f: {'R0_pct': 100.0 * (1.0 - model.band_T(f, 0.0, coat))}
                           for f in sorted(model.bands)}}
    else:
        cdesc = {'layers': [{'n': float(n), 't_nm': float(t),
                             'n_err': float(err[2 * i]) if k else 0.0,
                             't_nm_err': float(err[2 * i + 1]) if k else 0.0}
                            for i, (n, t) in enumerate(coat.layers)],
                 'n_sub': float(coat.n_sub), 'fitted': coating is None}
    cdesc['mean_R0_pct'] = 100.0 * float(prob.mean_r0(coat))
    out = {
        'coating': cdesc, 'coat': coat,
        'd0': d0s, 'd0_errs': d0_err,
        'grey_pct': ({e: float(g) for e, g in zip(prob.epochs, grey)} if fit_grey else {}),
        'grey_pct_err': ({e: float(v) for e, v in
                          zip(prob.epochs, err[k + prob.n_d0:k + prob.n_d0 + prob.n_grey])}
                         if fit_grey else {}),
        'chi2': chi2, 'dof': dof, 'n_points': int(len(prob.y)),
        'regions': prob.regions, 'rates': rates, 'rate_errs': err[prob.n_glob:],
        'prob': prob, 'p': p,
        'tau_days': prob.tau_of(p),
        'tau_err': float(err[prob.n_glob - 1]) if prob.fit_tau else None,
    }
    if cov is not None and prob.n_glob and n_r:
        sd = np.sqrt(np.diag(cov))
        corr = cov / np.outer(sd, sd)
        out['corr_rate_global'] = float(np.nanmax(np.abs(corr[prob.n_glob:, :prob.n_glob])))
    return out


STAGE2_RATE_STARTS = (-8.0, 0.0, 4.0, 8.0, 12.0)


def fit_rates(rows, model, coating, *, d0=0.0, fit_d0=False, grey=None, sys_pct=0.0,
              min_points=3, tau=None):
    """Stage 2: per region, the rate (and with fit_d0 its own d0, started on
    the grid) with the coating, grey offsets and tau (growth 'sqrt', when
    given) fixed. d0 = a number or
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
                        fit_d0='region' if fit_d0 else False, sys_pct=sys_pct,
                        growth='linear' if tau is None else 'sqrt', tau=tau)
        p0 = _grid_start(prob)
        p, err, _, chi2, dof = _solve(prob, p0, *_bounds(prob))
        if not fit_d0:
            # The linear start can land in the wrong fringe alias (1043 EP3+EP4,
            # spline: 5 WFI18 cells at -3 nm/d, chi2r 20 vs 0.8): retry from a
            # few rates and keep the best.
            for r0 in STAGE2_RATE_STARTS:
                q = np.array(p0, float)
                q[-1] = r0
                cand = _solve(prob, q, *_bounds(prob))
                if cand[3] < chi2 - 1e-6:
                    p, err, _, chi2, dof = cand
        _, d0s, _, rates = prob.split(p)
        out.append({'sca': key[0], 'cell_x': key[1], 'cell_y': key[2],
                    'rate_nm_day': float(rates[0]), 'rate_err': float(err[-1]),
                    'd0_nm': float(d0s[0]), 'd0_err': float(err[0]) if fit_d0 else 0.0,
                    'chi2r': chi2 / dof, 'n_points': int(len(g)),
                    'n_filters': int(g['filter'].nunique()),
                    'n_stars_med': float(g['n_stars'].median())})
    return pd.DataFrame(out)


SYS_AUTO_ITER = 4


def sys_floor(resid, err, dof):
    """Error floor s (%) with sum r^2 / (err^2 + s^2) = dof (0 when chi2r <= 1)."""
    from scipy.optimize import brentq
    r2, e2 = np.asarray(resid, float) ** 2, np.asarray(err, float) ** 2

    def f(s):
        return float(np.sum(r2 / (e2 + s * s))) - dof
    if f(0.0) <= 0:
        return 0.0
    return float(brentq(f, 0.0, 10.0 * float(np.sqrt(r2.max())) + 1.0))


def run(tr, out, *, title='', cell=None, n_ice=N_ICE, d0=0.0, fit_d0=False, coating=None,
        n_sub=N_SUB, n_layers=1, fit_grey=False, sys_pct=0.0, r0_max=R0_MAX,
        substrate='coating', growth='linear', n_knots=8, smooth=0.0,
        r0_lam_max=R0_LAM_MAX, joint='sca', starts=(), sed='flat', sed_colors=None,
        sed_color=None, sed_filters=None, sed_stars=None, sed_file=None):
    """The ice fit on a roman-trend trend table; writes the outputs (out(name) ->
    path) and returns the fit dict. fit_d0: False (d0 fixed), 'global' (one
    for every SCA) or 'region' (one per SCA, and per cell / for the field in
    stage 2). substrate 'free': a free r0 per filter instead of the coating
    layers, 'spline': a smooth r0(lambda) with n_knots knots; for both d0 is
    0 (ice already there is part of r0). growth 'sqrt': the rate slows as
    sqrt(tau / (tau + t - t_ref)), one tau for all. sys_pct 'auto': the error
    floor that makes the joint fit's chi2r 1, found by refitting. joint
    'cells': stage 1 on the cell points (one rate per cell) instead of the SCA
    averages; SCA rates then come from stage 2, and with a single SCA (roman-ice
    --scas N: its own r0) there is no field fit. sed 'bb': band averages for a
    blackbody of the stars' colour (sed_filters = (f1, f2), AB) instead of flat
    F_nu: per colour group (roman-trend's trend_color table, sed_colors =
    {group: median colour}; the groups share every rate) or, without groups,
    sed_color. sed 'stars': the median star SED (per colour group, or of all
    stars) from roman-trend's star_colors.csv (sed_stars). sed 'measured': the
    mean of the trend stars' own spectra from roman-seds (sed_file; per colour
    group, star_colors = sed_stars)."""
    import pandas as pd
    free = substrate in ('free', 'spline')
    if free and coating is not None:
        raise SystemExit(f'[roman_ice] --ice-substrate {substrate} fits r0 itself: '
                         'no --ice-coating with it')
    if free and (fit_d0 or d0):
        _log(f'substrate {substrate}: d0 fixed at 0 (ice at the reference epoch is part of r0)')
        d0, fit_d0 = 0.0, False
    rows = fit_rows(tr)
    if rows.empty:
        _log('no trend points after the reference epoch: no ice fit')
        return None
    filters = sorted(rows['filter'].str.upper().unique())
    scas = sorted(int(s) for s in rows['sca'].unique() if s > 0)
    grouped = 'color_group' in rows
    rows['sed'] = rows['color_group'].astype(int) if grouped else 0
    seds, sed_info = {}, None
    if sed == 'bb':
        f1, f2 = sed_filters
        if grouped:
            missing = sorted(set(rows['sed']) - set(sed_colors or {}))
            if missing:
                raise SystemExit(f'[roman_ice] --ice-sed bb: no colour for group(s) {missing} '
                                 '(roman-trend {prefix}_color_groups.csv)')
            seds = {int(k): bb_temp_for_color(float(sed_colors[k]), f1, f2)
                    for k in sorted(set(rows['sed']))}
            cols = {k: float(sed_colors[k]) for k in seds}
        else:
            if sed_color is None:
                raise SystemExit('[roman_ice] --ice-sed bb needs --ice-sed-color '
                                 '(or roman-trend\'s color_groups.csv next to the table)')
            seds = {0: bb_temp_for_color(float(sed_color), f1, f2)}
            cols = {0: float(sed_color)}
        _log(f'spectra: blackbody per {"colour group" if grouped else "star"}, '
             + ', '.join(f'{k}: {f1}-{f2} {cols[k]:.2f} -> {seds[k]:.0f} K' for k in seds))
    elif sed == 'stars':
        if not sed_stars:
            raise SystemExit("[roman_ice] --ice-sed stars needs roman-trend's "
                             '{prefix}_star_colors.csv (--ice-star-colors)')
        by_group, info = star_seds(sed_stars)
        if grouped:
            missing = sorted(set(rows['sed']) - set(by_group))
            if missing:
                raise SystemExit(f'[roman_ice] --ice-sed stars: no stars for group(s) {missing}')
            seds = {k: by_group[k] for k in sorted(set(rows['sed']))}
        else:       # one SED for every star: the group medians' median
            ks = sorted(info)
            fs = list(info[ks[0]][1])
            seds = {0: PivotSED([PIVOT_UM[f] for f in fs],
                                [np.median([info[k][1][f] for k in ks]) for f in fs])}
            info = {0: (sum(info[k][0] for k in ks),
                        {f: float(np.median([info[k][1][f] for k in ks])) for f in fs})}
        sed_info = {str(k): {'n_stars': info[k][0], 'mag_minus_f158': info[k][1]} for k in seds}
        _log(f'spectra: median star SED per {"colour group" if grouped else "field"} from '
             f'{sed_stars}: ' + '; '.join(
                 f'{k}: {info[k][0]} stars, ' + ' '.join(f'{f} {v:+.2f}'
                                                       for f, v in info[k][1].items())
                 for k in seds))
    elif sed == 'measured':
        if not sed_file:
            raise SystemExit("[roman_ice] --ice-sed measured needs roman-seds' "
                             '{prefix}_seds.npz (--ice-seds)')
        by_group, info = measured_seds(sed_file, sed_stars)
        keys = sorted(set(rows['sed'])) if grouped else [0]
        missing = [k for k in keys if k not in by_group]
        if missing:
            raise SystemExit(f'[roman_ice] --ice-sed measured: no stars for group(s) {missing}')
        seds = {k: by_group[k] for k in keys}
        sed_info = {str(k): info[k] for k in keys}
        _log(f'spectra: mean of the stars\' measured SEDs from {sed_file}'
             + (f' (trend stars from {sed_stars})' if sed_stars else ' (every star in it)') + ': '
             + '; '.join(f'{k}: {info[k]["n_stars"]} stars, {info[k]["n_measured"]} from '
                         f'roman-seds ({info[k]["n_xp"]} Gaia XP, {info[k]["n_2mass"]} 2MASS)'
                         for k in keys))
    elif grouped:
        _log('colour groups with flat F_nu spectra: every group gets the same model '
             '(--ice-sed bb for their own)')
    model = IceModel(filters, n_ice=n_ice, scas=scas, seds=seds)
    n_own = len({s for s, _ in model.bands_sca})
    _log(f'throughput: own stpsf curve for {n_own} of {len(scas)} SCA(s)'
         + ('' if n_own == len(scas) else ', WFI01 for the rest (set $STPSF_PATH)'))
    sca_rows = rows[(rows['sca'] > 0) & (rows['cell_x'] < 0)]
    if sca_rows.empty:          # --region: its box is the only region
        sca_rows = rows[rows['cell_x'] < 0]
    cell_rows = rows[(rows['sca'] > 0) & (rows['cell_x'] >= 0)]
    if joint == 'cells' and cell_rows.empty:
        raise SystemExit('[roman_ice] --ice-joint cells needs a trend table with cells '
                         '(roman-trend --cell)')
    stage_rows = cell_rows if joint == 'cells' else sca_rows
    _log(f'joint fit ({joint}): {len(stage_rows)} points, {stage_rows["filter"].nunique()} filters, '
         f'{stage_rows["epoch"].nunique()} epochs, {stage_rows["sca"].nunique()} SCA(s), '
         f'{stage_rows.groupby(["sca", "cell_x", "cell_y"]).ngroups} regions'
         + (', grey offset per epoch' if fit_grey else '')
         + (f', d0 fitted ({fit_d0})' if fit_d0 else ''))
    gkw = dict(coating=coating, n_sub=n_sub, n_layers=n_layers, d0=d0, fit_d0=fit_d0,
               fit_grey=fit_grey, r0_max=r0_max, substrate=substrate, growth=growth,
               n_knots=n_knots, smooth=smooth, r0_lam_max=r0_lam_max)
    sys_auto = sys_pct == 'auto'
    g = fit_global(stage_rows, model, sys_pct=0.0 if sys_auto else sys_pct, starts=starts,
                   **gkw)
    if sys_auto:
        sys_pct = 0.0
        for _ in range(SYS_AUTO_ITER):
            prob = g['prob']
            new = sys_floor(prob.predict(g['p']) - prob.y,
                            stage_rows['pct_err'].to_numpy(float), g['dof'])
            _log(f'sys-pct auto: chi2r {g["chi2"] / g["dof"]:.2f} at {sys_pct:.3f} % '
                 f'-> floor {new:.3f} %')
            if abs(new - sys_pct) < 0.002:
                break
            sys_pct = new
            g = fit_global(stage_rows, model, sys_pct=sys_pct, p0=g['p'], **gkw)
    coat = g.pop('coat')
    tau = g['tau_days']
    if tau is not None:
        _log(f'growth sqrt: tau = {tau:.1f} ± {g["tau_err"]:.1f} days')
    grey = g['grey_pct'] or None
    if substrate == 'free':
        desc = 'free r0 per filter ' + '; '.join(
            f'{f} R0 {b["R0_pct"]:.1f} ± {b["R0_pct_err"]:.1f} %, '
            f'phase {b["phase_deg"]:.0f} ± {b["phase_deg_err"]:.0f} deg'
            for f, b in g['coating']['bands'].items())
    elif substrate == 'spline':
        desc = (f'smooth r0, {n_knots} knots: ' + '; '.join(
            f'{k["lambda_um"]:.2f} um R0 {k["R0_pct"]:.1f} %, phase {k["phase_deg"]:.0f} deg'
            for k in g['coating']['knots'])
            + '; band R0 ' + ', '.join(f'{f} {b["R0_pct"]:.1f} %'
                                       for f, b in g['coating']['bands'].items()))
    else:
        desc = 'coating (top first) ' + '; '.join(
            f'n = {la["n"]:.3f} ± {la["n_err"]:.3f}, t = {la["t_nm"]:.1f} ± {la["t_nm_err"]:.1f} nm'
            for la in g['coating']['layers'])
    _log(desc + f' (mean R0 {g["coating"]["mean_R0_pct"]:.1f} %); chi2 = {g["chi2"]:.1f} / '
                f'{g["dof"]} dof')
    stage_level = 'cell' if joint == 'cells' else 'sca'
    rates = pd.DataFrame([{'level': stage_level, 'sca': r[0], 'cell_x': r[1], 'cell_y': r[2],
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
    by = stage_rows.groupby(['sca', 'cell_x', 'cell_y'])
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
    if joint == 'cells' and len(scas) == 1:
        field = field.iloc[:0]      # this SCA's own r0 says nothing about the field
    if len(field):
        parts.append(fit_rates(field, model, coat, d0=d0_stage2, fit_d0=per_region, grey=grey,
                               sys_pct=sys_pct, tau=tau).assign(level='field'))
    if joint == 'cells':
        parts.append(fit_rates(sca_rows, model, coat, d0=d0_stage2, fit_d0=per_region,
                               grey=grey, sys_pct=sys_pct, tau=tau).assign(level='sca'))
    cells = rows[rows['cell_x'] >= 0] if joint == 'sca' else rows.iloc[:0]
    if len(cells):
        parts.append(fit_rates(cells, model, coat, d0=d0_stage2, fit_d0=per_region, grey=grey,
                               sys_pct=sys_pct, tau=tau).assign(level='cell'))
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
    rows['model_pct'] = predict_rows(rows, model, coat, grey, tau=tau)
    rows['resid_sigma'] = (rows['pct'] - rows['model_pct']) / np.hypot(rows['pct_err'], sys_pct)
    keep = ['filter', 'sca', 'cell_x', 'cell_y', 'epoch', 'ref_epoch', 'mjd', 'mjd_ref',
            'n_stars', 'pct', 'pct_err', 'rate_nm_day', 'd0_nm', 'model_pct', 'resid_sigma']
    if grouped:
        keep.insert(4, 'color_group')
    rows[keep].to_csv(out('ice_model.csv'), index=False, float_format='%.5f')
    _log(f'wrote {out("ice_model.csv")}')

    fld = allr[allr['level'] == 'field']
    if len(fld):
        rate_f, d_ref = float(fld['rate_nm_day'].iloc[0]), float(fld['d0_nm'].iloc[0])
    else:
        rate_f, d_ref = float(np.median(g['rates'])), float(np.median(g['d0']))
    t_last = float((rows['mjd'] - rows['mjd_ref']).max())
    d_last = d_ref + rate_f * float(grow_dt(t_last, tau))
    per_filter = substrate == 'free'
    if per_filter:  # r0 only known per filter: one row per filter at its pivot
        fs = [f for f in PIVOT_UM if f in coat.r0]
        lam = np.array([PIVOT_UM[f] for f in fs])
        r0, r_last, r_ref = (np.array([complex(free_reflection(PIVOT_UM[f], d, coat.r0[f],
                                                               n_ice)) for f in fs])
                             for d in (0.0, d_last, d_ref))
    else:
        lam = np.arange(0.45, 2.40, 0.005)
        r0 = reflection_any(lam, 0.0, coat, n_ice)
        r_last = reflection_any(lam, d_last, coat, n_ice)
        r_ref = reflection_any(lam, d_ref, coat, n_ice)
    pd.DataFrame({**({'filter': fs} if per_filter else {}),
                  'lambda_um': lam, 'R0_pct': 100 * np.abs(r0) ** 2,
                  'phase0_deg': np.degrees(np.angle(r0)),
                  'R_ref_pct': 100 * np.abs(r_ref) ** 2,
                  'R_last_pct': 100 * np.abs(r_last) ** 2,
                  'change_last_pct': 100 * ((1 - np.abs(r_last) ** 2)
                                            / (1 - np.abs(r_ref) ** 2) - 1)}).to_csv(
        out('ice_coating.csv'), index=False, float_format='%.5f')
    _log(f'wrote {out("ice_coating.csv")}')

    per_day = {f: model.change_pct(f, d_ref + rate_f, d_ref, coat) for f in filters}
    summary = {
        'model': (('vacuum | ice | free r0 per filter (constant in the band)'
                   if substrate == 'free' else
                   f'vacuum | ice | smooth r0(lambda), {n_knots} knots in log lambda, '
                   + (f'R0 <= {100 * r0_lam_max:.0f} %' if np.ndim(r0_lam_max) == 0 else
                      'R0 <= 1 - QE (median detector)')
                   if substrate == 'spline' else
                   f'vacuum | ice | {len(coat.layers)}-layer A/R coating | HgCdTe')
                  + '; normal incidence; band average over the stpsf throughput '
                  f'({n_own} SCAs with their own), '
                  + ({'bb': 'blackbody spectra', 'stars': 'median star SEDs',
                      'measured': 'measured star SEDs (roman-seds)'}.get(sed, '')
                     + (' per colour group' if grouped else '') if seds else 'flat F_nu')),
        'sed': sed, 'sed_filters': list(sed_filters) if sed == 'bb' else None,
        'sed_temp_k': {str(k): v for k, v in seds.items()} if sed == 'bb' else {},
        'sed_stars': sed_info, 'sed_file': sed_file,
        'color_groups': sorted(int(v) for v in set(rows['sed'])) if grouped else None,
        'substrate': substrate, 'n_knots': n_knots if substrate == 'spline' else None,
        'sys_pct_auto': sys_auto,
        'n_ice': n_ice, 'coating': g['coating'], 'r0_max_pct': 100.0 * r0_max,
        'fit_d0': fit_d0 or 'fixed', 'd0_nm_field': d_ref,
        'd0_nm_sca': {f'{r[0]}': float(v) for r, v in zip(g['regions'], g['d0'])},
        'd0_nm_sca_err': {f'{r[0]}': float(v) for r, v in zip(g['regions'], g['d0_errs'])},
        'fit_grey': fit_grey, 'grey_pct': g['grey_pct'], 'grey_pct_err': g['grey_pct_err'],
        'chi2': g['chi2'], 'dof': g['dof'], 'chi2r': g['chi2'] / g['dof'],
        'n_points': g['n_points'], 'filters': filters, 'sys_pct': sys_pct,
        'growth': growth, 'tau_days': tau, 'tau_err': g['tau_err'],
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

    if grouped:
        # Data vs model colour slope: reddest - bluest group, field, per filter x epoch.
        fg = rows[(rows['sca'] == 0) & (rows['cell_x'] < 0)]
        lo, hi = int(fg['sed'].min()), int(fg['sed'].max())
        piv = fg.pivot_table(index=['filter', 'epoch', 'mjd'], columns='sed',
                             values=['pct', 'pct_err', 'model_pct'], aggfunc='first')
        cs = pd.DataFrame({
            'red_minus_blue_pct': piv[('pct', hi)] - piv[('pct', lo)],
            'err_pct': np.hypot(piv[('pct_err', hi)], piv[('pct_err', lo)]),
            'model_pct': piv[('model_pct', hi)] - piv[('model_pct', lo)]}).reset_index()
        cs = cs.sort_values(['filter', 'mjd'])
        cs.to_csv(out('ice_color.csv'), index=False, float_format='%.5f')
        _log(f'wrote {out("ice_color.csv")}')
        print(f'colour group {hi} - {lo} (field), data vs model (%):')
        print(cs.to_string(index=False, float_format=lambda v: f'{v:+.3f}'))
        plot_color(fg, summary, out('ice_color.png'), title=title)
        # ice_fit.png: one group (the middle one), so each SCA has one curve
        mid = sorted(set(rows['sed']))[len(set(rows['sed'])) // 2]
        rows = rows[rows['sed'] == mid]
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


def predict_rows(rows, model, coat, grey=None, tau=None):
    """Model change (%) for trend rows with rate_nm_day and d0_nm columns."""
    r = rows['rate_nm_day'].to_numpy(float)
    dref = rows['d0_nm'].to_numpy(float)
    d = dref + r * grow_dt(rows['mjd'].to_numpy(float) - rows['mjd_ref'].to_numpy(float), tau)
    sed = rows['sed'].astype(int) if 'sed' in rows else np.zeros(len(rows), int)
    out = np.array([model.change_pct(f, a, b, coat, s, e)
                    for f, a, b, s, e in zip(rows['filter'].str.upper(), d, dref,
                                             rows['sca'].astype(int), sed)])
    if grey:
        out = out + rows['epoch'].map(grey).fillna(0.0).to_numpy(float)
    return out


# ---------------------------------------------------------------------------
# Plots
# ---------------------------------------------------------------------------

PIVOT_UM = {'F062': 0.620, 'F087': 0.869, 'F106': 1.060, 'F129': 1.293, 'F146': 1.464,
            'F158': 1.577, 'F184': 1.842, 'F213': 2.115}


@cp.themed('light')
def plot_fit(rows, rates, summary, coat, model, path, *, title=''):
    """Per filter: measured change per SCA (and the field) vs time with the model;
    then the change vs wavelength at the last epoch, and the coating reflectance."""
    import matplotlib.pyplot as plt
    filters = [f for f in PIVOT_UM if f in set(rows['filter'].str.upper())]
    n = len(filters) + 2
    fig, axes = cp._grid(plt, n, panel=(4.0, 3.1), ncols=min(5, n))
    col = cp.sca_colors()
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
            e = int(g['sed'].iloc[0]) if 'sed' in g else 0
            m = [model.change_pct(f, dref + r * float(grow_dt(x - tref, summary['tau_days'])),
                                  dref, coat, s, e) for x in tt]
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
    n_ice = summary['n_ice']
    free = isinstance(coat, FreeSubstrate)
    if free:    # r0 per filter only: monochromatic curve over each band's own r0
        for f in filters:
            lb = model.bands[f][0]
            rr = np.abs(free_reflection(lb, d_ref, coat.r0[f], n_ice)) ** 2
            rl = np.abs(free_reflection(lb, d_last, coat.r0[f], n_ice)) ** 2
            ax.plot(lb, 100 * ((1 - rl) / (1 - rr) - 1), color=cp._TEXT, lw=1)
    else:
        r_ref = np.abs(reflection_any(lam, d_ref, coat, n_ice)) ** 2
        r_last = np.abs(reflection_any(lam, d_last, coat, n_ice)) ** 2
        ax.plot(lam, 100 * ((1 - r_last) / (1 - r_ref) - 1), color=cp._TEXT, lw=1,
                label='monochromatic')
    fld = rows[(rows['sca'] == 0) & (rows['cell_x'] < 0)]
    if fld.empty:
        fld = whole
    last = fld.sort_values('mjd').groupby('filter').tail(1)
    for a in last.itertuples():
        fu = a.filter.upper()
        ax.errorbar(PIVOT_UM[fu], a.pct, a.pct_err, fmt='s', color=cp._INK, ms=4, capsize=2)
        ax.plot(PIVOT_UM[fu], a.model_pct, 'o', mfc='none', color=cp._ACCENT, ms=7)
    ax.axhline(0, color=cp._TEXT, lw=0.6)
    ax.set_xlabel('wavelength (um)', fontsize=9)
    ax.set_ylabel('change at last epoch (%)', fontsize=9)
    ax.set_title(f'ice {d_ref:.1f} -> {d_last:.1f} nm in {summary["days_last"]:.1f} d',
                 fontsize=10)
    cp._note(ax, 'line: monochromatic\nsquare: measured\nring: band model', loc='lower left')

    ax = axes[len(filters) + 1]
    if free:
        x = np.array([PIVOT_UM[f] for f in filters])
        r0 = np.array([coat.r0[f] for f in filters])
        rl = np.array([complex(free_reflection(PIVOT_UM[f], d_last, coat.r0[f], n_ice))
                       for f in filters])
        ax.plot(x, 100 * np.abs(r0) ** 2, 'o-', color=cp._TEXT, lw=1.5, ms=4)
        ax.plot(x, 100 * np.abs(rl) ** 2, 'o--', color=cp._ACCENT, lw=1.2, ms=3)
        phase = np.degrees(np.angle(r0))
    else:
        x = lam
        r0 = reflection_any(lam, 0.0, coat, n_ice)
        ax.plot(lam, 100 * np.abs(r0) ** 2, color=cp._TEXT, lw=1.5)
        ax.plot(lam, 100 * r_last, '--', color=cp._ACCENT, lw=1.2)
        phase = np.degrees(np.angle(r0))
        if isinstance(coat, SplineSubstrate):
            ax.plot(1.0 / coat.sigma, 100 * np.abs(coat.r0(1.0 / coat.sigma)) ** 2, 'o',
                    color=cp._TEXT, ms=4)
    ax.set_xlabel('wavelength (um)', fontsize=9)
    ax.set_ylabel('reflectance R (%)', fontsize=9)
    ax.set_title(f'A/R: {coating_label(coat)}',
                 fontsize=10 if not isinstance(coat, Coating) or len(coat.layers) == 1 else 8)
    ax2 = ax.twinx()
    ax2.plot(x, phase, ':' + ('o' if free else ''), color=cp._STAR, lw=1, ms=3)
    ax2.set_ylabel('phase of r0 (deg)', fontsize=8, color=cp._STAR)
    ax2.tick_params(colors=cp._STAR, labelsize=7)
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
           + (', grey offset per epoch' if grey else '')
           + (f', rate ∝ sqrt(tau/(tau+t)), tau {summary["tau_days"]:.0f} d'
              if summary.get('tau_days') else ''))
    cp._finish(fig, plt, path, f'{title}: ice model fit ({sub})', legend=cp._legend(plt, items),
               ncol=min(8, len(items)))


@cp.themed('light')
def plot_color(fg, summary, path, *, title=''):
    """Per filter: the field's change per colour group vs time (points) with the
    model at the epochs (lines), and the reddest - bluest difference."""
    import matplotlib.pyplot as plt
    filters = [f for f in PIVOT_UM if f in set(fg['filter'].str.upper())]
    groups = sorted(int(v) for v in set(fg['sed']))
    cmap = cp.group_cmap()
    col = {k: cmap(i / max(1, len(groups) - 1)) for i, k in enumerate(groups)}
    temps = summary.get('sed_temp_k') or {}
    n = 2 * len(filters)
    fig, axes = cp._grid(plt, n, panel=(3.4, 2.7), ncols=4)
    t0 = float(fg['mjd_ref'].min())
    for i, f in enumerate(filters):
        ax, ad = axes[2 * i], axes[2 * i + 1]
        t = fg[fg['filter'].str.upper() == f]
        for k in groups:
            g = t[t['sed'] == k].sort_values('mjd')
            lab = f'group {k}' + (f' ({temps[str(k)]:.0f} K)' if str(k) in temps else '')
            ax.errorbar(g['mjd'] - t0, g['pct'], g['pct_err'], fmt='o', ms=3, color=col[k],
                        capsize=0, lw=1, label=lab)
            ax.plot(g['mjd'] - t0, g['model_pct'], '-', color=col[k], lw=1)
        lo, hi = t[t['sed'] == groups[0]].set_index('epoch'), t[t['sed'] == groups[-1]].set_index('epoch')
        ep = lo.index.intersection(hi.index)
        x = lo.loc[ep, 'mjd'] - t0
        o = np.argsort(x.to_numpy())
        ad.errorbar(x.to_numpy()[o], (hi.loc[ep, 'pct'] - lo.loc[ep, 'pct']).to_numpy()[o],
                    np.hypot(hi.loc[ep, 'pct_err'], lo.loc[ep, 'pct_err']).to_numpy()[o],
                    fmt='s', ms=4, color=cp._INK, capsize=0, lw=1, label='data')
        ad.plot(x.to_numpy()[o], (hi.loc[ep, 'model_pct'] - lo.loc[ep, 'model_pct']).to_numpy()[o],
                '-', color=cp._ACCENT, lw=1.4, label='model')
        ax.set_title(f'{f}: change per colour group', fontsize=9)
        ad.set_title(f'{f}: group {groups[-1]} - {groups[0]}', fontsize=9)
        for a in (ax, ad):
            a.axhline(0, color=cp._TEXT, lw=0.6)
            a.set_xlabel('days since reference', fontsize=8)
        ax.set_ylabel('change (%)', fontsize=8)
        if i == 0:
            ax.legend(fontsize=7, labelcolor=cp._TEXT, frameon=False)
            ad.legend(fontsize=7, labelcolor=cp._TEXT, frameon=False)
    cp._finish(fig, plt, path, f'{title}: ice model per stellar colour group (field; '
                               'points data, lines model)')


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
                            else 'error of the ice growth rate (nm/day)', note=note, dpi=130,
                            light=True)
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


def parse_sys(spec):
    """--ice-sys-pct: a percentage or 'auto'."""
    if str(spec).lower() == 'auto':
        return 'auto'
    try:
        return float(spec)
    except ValueError:
        raise argparse.ArgumentTypeError('--ice-sys-pct needs a percentage or auto')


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
    ap.add_argument(f'{prefix}sys-pct', dest='ice_sys_pct', type=parse_sys, default=0.0,
                    metavar='PCT|auto',
                    help='Systematic error (%%) added in quadrature to every trend point; '
                         'auto = the floor that brings the joint fit to chi2r 1 (refits)')
    ap.add_argument(f'{prefix}max-r0', dest='ice_max_r0', type=float, default=100 * R0_MAX,
                    help='Largest mean reflectance (%%) of the bare A/R coating over the eight '
                         'WFI bands (a soft limit; 0 = none)')
    ap.add_argument(f'{prefix}substrate', dest='ice_substrate',
                    choices=('coating', 'free', 'spline'), default='coating',
                    help='What is under the ice: coating = thin-film A/R layers on HgCdTe; '
                         'free = one fitted reflectance + phase per filter; spline = a smooth '
                         'complex reflectance r0(lambda), band-averaged (--ice-knots); free and '
                         'spline are shared by every SCA, d0 is then 0 (ice already there is '
                         'part of r0)')
    ap.add_argument(f'{prefix}knots', dest='ice_knots', type=int, default=8,
                    help='Knots of --ice-substrate spline, evenly spaced in log lambda over '
                         '0.45-2.4 um (8 follow a one-layer coating to 0.07 %% in the band '
                         'change at 100 nm of ice, 6 to 0.3 %%)')
    ap.add_argument(f'{prefix}max-r0-lambda', dest='ice_max_r0_lambda', type=float,
                    default=100 * R0_LAM_MAX,
                    help='--ice-substrate spline: largest bare reflectance (%%) at any '
                         'wavelength (a soft limit)')
    ap.add_argument(f'{prefix}qe', dest='ice_qe', default=None, metavar='ECSV',
                    help='--ice-substrate spline: measured QE table (wavelength in nm + one '
                         'column per detector); caps R0 at 1 - QE (median detector) as well '
                         'as at --ice-max-r0-lambda')
    ap.add_argument(f'{prefix}qe-err', dest='ice_qe_err', type=float, default=100 * QE_ERR,
                    help='Relative uncertainty (%%) of the --ice-qe QE: the cap is '
                         '1 - QE x (1 - err)')
    ap.add_argument(f'{prefix}smooth', dest='ice_smooth', type=float, default=0.0,
                    help='Weight of a second-difference penalty on the spline knots (0 = none)')
    ap.add_argument(f'{prefix}joint', dest='ice_joint', choices=('sca', 'cells'), default='sca',
                    help='Points of the stage-1 joint fit: sca = the per-SCA averages; cells = '
                         'every cell (one rate per cell; needs a trend with --cell). With '
                         'roman-ice --scas N: that SCA alone, with its own r0')
    ap.add_argument(f'{prefix}growth', dest='ice_growth', choices=('linear', 'sqrt'),
                    default='linear',
                    help='linear = constant rate; sqrt = rate slowing as '
                         'sqrt(tau / (tau + t - t_ref)) (diffusion-limited), one fitted tau')
    ap.add_argument(f'{prefix}start', dest='ice_start', action='append', default=[],
                    metavar='FIT_JSON',
                    help='--ice-substrate spline: also start stage 1 from the knots of this '
                         'earlier ice_fit.json (repeatable); the lowest chi2 is kept')
    ap.add_argument(f'{prefix}sed', dest='ice_sed', choices=('flat', 'bb', 'stars', 'measured'),
                    default='flat',
                    help='Star spectrum in the band averages: flat = flat F_nu; bb = a '
                         "blackbody of the stars' colour; stars = the stars' median SED from "
                         "roman-trend's star_colors.csv (F146 left out); measured = the mean "
                         "of the trend stars' own SEDs from roman-seds (--ice-seds; Gaia XP, "
                         "2MASS, ...). Per colour group when the table is roman-trend's "
                         "{prefix}_trend_color.csv")
    ap.add_argument(f'{prefix}seds', dest='ice_seds', default=None, metavar='NPZ',
                    help="--ice-sed measured: roman-seds' {prefix}_seds.npz (the trend's "
                         'stars are picked with star_colors.csv when found, see '
                         '--ice-star-colors; without it every star in the file)')
    ap.add_argument(f'{prefix}star-colors', dest='ice_star_colors', default=None,
                    metavar='CSV',
                    help="--ice-sed stars: roman-trend's {prefix}_star_colors.csv (default: "
                         'next to the trend table / in the output folder)')
    ap.add_argument(f'{prefix}sed-color', dest='ice_sed_color', type=float, default=None,
                    help='--ice-sed bb without colour groups: AB colour of the stars '
                         '(default: the median of the colour groups\' medians)')
    ap.add_argument(f'{prefix}sed-filters', dest='ice_sed_filters', default=None,
                    metavar='F1-F2',
                    help='Filters of that colour (default: from the colour groups\' labels)')
    ap.add_argument(f'{prefix}color-groups', dest='ice_color_groups', default=None,
                    metavar='CSV',
                    help="roman-trend's {prefix}_color_groups.csv (default: next to the "
                         'trend table / in the output folder)')
    ap.add_argument(f'{prefix}prior', dest='ice_prior', default=None, metavar='H5',
                    help='Fit with the car-190 RCS ice response model (release h5) as a prior '
                         'instead of the thin-film stack: per SCA (or cell) a growth scale on '
                         'its thickness curve + a spline correction to its r0 (roman_ice_prior; '
                         'uses --ice-knots, --ice-sed, --ice-sys-pct)')
    ap.add_argument(f'{prefix}prior-sigma', dest='ice_prior_sigma', default='0.01,0.1',
                    metavar='IN[,OUT]',
                    help='--ice-prior: prior sigma on Re/Im of the r0 correction at a knot, '
                         'inside / outside the RCS LED range 0.6-1.7 um (0 = public r0 fixed)')
    ap.add_argument(f'{prefix}prior-gray', dest='ice_prior_gray', action='store_true',
                    help='--ice-prior: also one achromatic offset per epoch and region')
    ap.add_argument(f'{prefix}prior-holdout', dest='ice_prior_holdout', default=None,
                    metavar='EPOCH|FILTER,...',
                    help="--ice-prior: leave these trend points out of the fit and predict them "
                         "('EP4 P1', 'F213'; held_out column in the model table)")
    ap.add_argument(f'{prefix}prior-band-scale', dest='ice_prior_band_scale', default=None,
                    metavar='F[=S],...',
                    help="--ice-prior: multiply these bands' predicted change by one scale "
                         "shared by every region: F213 = fitted, F213=0.6 = fixed (1043: the "
                         "public model overpredicts F184/F213, outside the LED range)")
    ap.add_argument(f'{prefix}prior-sample', dest='ice_prior_sample', type=int, default=16,
                    help='--ice-prior: superpixels sampled per SCA side (of 64)')
    ap.add_argument(f'{prefix}prior-code', dest='ice_prior_code', default=None, metavar='DIR',
                    help='--ice-prior: folder with ice_response_model.py + ice_response_core.py '
                         '(default $ICE_RESPONSE_DIR, else the car-190 activity folder)')


def read_spline_start(path):
    """Knot vector (re, im interleaved) of a spline ice_fit.json."""
    import json
    with open(path) as fh:
        knots = json.load(fh)['coating']['knots']
    return np.array([v for k in knots for v in (k['re'], k['im'])], float)


def read_color_groups(path):
    """({group: median colour}, (f1, f2)) from roman-trend's color_groups.csv;
    the filters from its labels ('F062 - F213 < 1.85'), None when not WFI filters."""
    import re
    import pandas as pd
    g = pd.read_csv(path)
    m = re.match(r'\s*(F\d{3})\s*-\s*(F\d{3})', str(g['label'].iloc[0]), re.I)
    filters = (m.group(1).upper(), m.group(2).upper()) if m else None
    return {int(k): float(v) for k, v in zip(g['color_group'], g['color_median'])}, filters


def sed_from_args(args, candidates):
    """run() keywords for --ice-sed; candidates = roman-trend {prefix}_ paths
    (prefix + 'color_groups.csv' / 'star_colors.csv') to try."""
    sed = getattr(args, 'ice_sed', 'flat')

    def find(given, name):
        return given or next((c + name for c in candidates if os.path.exists(c + name)), None)
    if sed == 'stars':
        path = find(args.ice_star_colors, 'star_colors.csv')
        if path is None:
            raise SystemExit("[roman_ice] --ice-sed stars: no roman-trend star_colors.csv "
                             'found (--ice-star-colors)')
        return dict(sed='stars', sed_stars=path)
    if sed == 'measured':
        if not getattr(args, 'ice_seds', None):
            raise SystemExit("[roman_ice] --ice-sed measured: give roman-seds' {prefix}_seds.npz "
                             '(--ice-seds)')
        path = find(args.ice_star_colors, 'star_colors.csv')
        if path is None:
            _log('--ice-sed measured: no roman-trend star_colors.csv found: every star in '
                 f'{args.ice_seds} is used')
        return dict(sed='measured', sed_stars=path, sed_file=args.ice_seds)
    if sed != 'bb':
        return {}
    path = find(args.ice_color_groups, 'color_groups.csv')
    colors, filters = read_color_groups(path) if path else ({}, None)
    if args.ice_sed_filters:
        filters = tuple(f.strip().upper() for f in args.ice_sed_filters.split('-'))
    if not filters:
        raise SystemExit('[roman_ice] --ice-sed bb: give --ice-sed-filters F1-F2 (the colour '
                         'groups are not in WFI filters, or no color_groups.csv found)')
    color = args.ice_sed_color
    if color is None and colors:
        color = float(np.median(list(colors.values())))
    if path:
        _log(f'colour groups from {path}')
    return dict(sed='bb', sed_colors=colors, sed_color=color, sed_filters=filters)


def run_from_args(tr, out, args, *, title='', cell=None, color_groups=()):
    """color_groups: path prefixes ('DIR/{prefix}_') of roman-trend's colour files."""
    if getattr(args, 'ice_prior', None):
        import roman_ice_prior
        return roman_ice_prior.run(
            tr, out, h5=args.ice_prior, code_dir=args.ice_prior_code, cell=cell,
            n_knots=args.ice_knots, sigma=roman_ice_prior.parse_sigma(args.ice_prior_sigma),
            fit_gray=args.ice_prior_gray, sys_pct=args.ice_sys_pct,
            sample=args.ice_prior_sample, title=title,
            holdout=getattr(args, 'ice_prior_holdout', None),
            band_scale=getattr(args, 'ice_prior_band_scale', None),
            **sed_from_args(args, list(color_groups) + [out('')]))
    coat = args.ice_coating
    cap = getattr(args, 'ice_max_r0_lambda', 100 * R0_LAM_MAX) / 100.0
    if getattr(args, 'ice_qe', None):
        cap = qe_r0_cap(args.ice_qe, cap, getattr(args, 'ice_qe_err', 100 * QE_ERR) / 100.0)
        _log(f'R0 cap from {args.ice_qe}: ' + ', '.join(
            f'{lam:.2f} um {100 * c:.0f} %' for lam, c in
            zip(_SPLINE_CHECK_UM[::8], cap[::8])))
    return run(tr, out, title=title, cell=cell, n_ice=args.ice_n,
               d0=args.ice_d0 if isinstance(args.ice_d0, float) else 0.0,
               fit_d0={'fit': 'global', 'fit-region': 'region'}.get(args.ice_d0, False),
               coating=coating_from(coat, args.ice_substrate_n) if coat else None,
               n_sub=args.ice_substrate_n, n_layers=args.ice_layers, fit_grey=args.ice_grey,
               sys_pct=args.ice_sys_pct,
               r0_max=args.ice_max_r0 / 100.0,
               substrate=getattr(args, 'ice_substrate', 'coating'),
               growth=getattr(args, 'ice_growth', 'linear'),
               n_knots=getattr(args, 'ice_knots', 8), smooth=getattr(args, 'ice_smooth', 0.0),
               r0_lam_max=cap, joint=getattr(args, 'ice_joint', 'sca'),
               starts=[read_spline_start(p) for p in getattr(args, 'ice_start', [])],
               **sed_from_args(args, list(color_groups) + [out('')]))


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
    # roman-trend's colour groups next to the table: {prefix}_trend[_color].csv
    # -> {prefix}_color_groups.csv
    import re
    prefix = re.sub(r'_trend(_color)?\.csv$', '', base)
    near = os.path.join(os.path.dirname(os.path.abspath(args.trend_csv)), f'{prefix}_')
    return 0 if run_from_args(tr, out, args, title=name, cell=cell,
                              color_groups=[near]) is not None else 1


if __name__ == '__main__':
    sys.exit(main())
