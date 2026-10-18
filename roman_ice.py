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

    vacuum | ice (n_ice, d) | A/R coating (2 layers: n1, t1 / n2, t2) | HgCdTe (n_sub)

The detected fraction is 1 - R (the films do not absorb; HgCdTe absorbs what
enters). The A/R coating's layers (index and thickness each; --ice-layers 1
for one) are fitted, which fixes its complex reflectance r0(lambda) =
|r0| e^{i phi} (written out as R0 = |r0|^2 and phi per wavelength). The
coating differs between detectors, so by default each SCA (and, in stage 2,
each cell and the field) gets its own (--ice-coating-per global: one for
all). Each SCA's coating is also fitted to its DCL QE curve (median QE vs
wavelength, roman_technical_information, embedded): with no ice, QE = eta
(1 - R0), eta <= 1 the internal QE, so the QE curve's wiggles pin |r0|. One
layer can't follow them (4-5 % rms); two layers do (0.6-1.0 %). Each
filter's change is the band average over the system throughput (stpsf WFI
curves, photon-weighted for a flat F_nu source):

    change_f(t) = <1 - R(lambda, d(t))>_f / <1 - R(lambda, d(t_ref))>_f - 1

with the ice thickness growing linearly from a time origin t0 (--ice-t0;
default the reference epoch), d(t) = d0 + rate x (t - t0), and d0 held in
[0, --ice-d0-max] (50 nm: the detectors had just come out of
decontamination at 1043 EP1). --ice-d0: a value, one fitted value for every
SCA, or by default fit-region, one per SCA and cell. A layer of ~100 nm on
the coating shifts its interference fringes; as it grows they move, so
neighbouring filters can change in opposite directions. The ice is
amorphous (deposited at ~95 K): n_ice = 1.25 by default.

Fit (roman-trend --ice, or roman-ice TREND.csv):

1. Joint fit over every filter and epoch of the per-SCA trend points: the
   coating per SCA, d0 and one growth rate per SCA, plus, with --ice-grey,
   one grey offset per epoch shared by every filter and SCA (a throughput
   or calibration change that is the same at all wavelengths). Starts from
   a grid over the coating (one for all SCAs) and d0, with the rates solved
   in the linear (thin-ice) limit; the best few starts are solved
   non-linearly (the fit has local minima), then each SCA's coating is
   refined from that solution and from its own grid, and everything is
   solved jointly. Errors from the Jacobian, scaled up by sqrt(chi2r) when
   chi2r > 1.
2. With the grey offsets fixed, the coating, d0 and rate for the whole
   field and, with --cell, per superpixel cell, each started from its
   SCA's solution.

Outputs (in roman-trend's output folder, prefix = its prefix):

    {prefix}_ice_fit.json       coating per SCA, grey offsets, chi2, options
    {prefix}_ice_rates.csv      rate (nm/day), d0, ice at the reference epoch,
                                coating, mean R0 and QE match per SCA, for the
                                field and per cell
    {prefix}_ice_model.csv      every trend point used, with the model and residual
    {prefix}_ice_coating.csv    per SCA and the field: R0, phase of r0, R with the
                                ice at the reference and last epochs, the QE
                                model and the measured QE, per wavelength
    {prefix}_ice_fit.png        data vs model per filter, the change vs
                                wavelength, the coating reflectance per SCA,
                                the QE curves vs the coating model
    {prefix}_ice_rate_scas.png  rate per SCA on the focal plane
    {prefix}_ice_rate_cells.png rate per cell on the focal plane (--cell), and
    {prefix}_ice_rate_cells_err.png its error
    {prefix}_ice_d0_cells.png   ice at the time origin per cell (fit-region)
    {prefix}_ice_r0_cells.png   mean bare-coating R0 per cell (coating per region)

Usage
-----
    roman-trend PHOT/01043 --flux aper_dumo --ref-epoch "EP1 P1" --ice --cell 1024
    roman-trend PHOT/01043 --flux aper_dumo --ice --ice-t0 2026-09-20   # EP3 only: t0 = EP1
    roman-ice PHOT/01043/analysis/trend/01043_aper_dumo_trend.csv --cell 1024 --ice-grey
    roman-ice TREND.csv --ice-qe off --ice-coating-per global   # one coating, no QE curves
    roman-ice TREND.csv --ice-coating 1.6,190,2.4,180           # fixed coating, rates only

Limits: a two-layer coating (a real coating may have more layers); the QE
curves are pre-launch medians per SCA, and their wiggles are taken to be
the coating's (eta is one number per SCA over --ice-qe-range); no absorption
in the ice (amorphous ice's 1.5 and 2.0 um bands add < 0.1 % for 100 nm);
ice index constant with wavelength; the band average uses a flat-F_nu
spectrum for every star.
"""

import argparse
import functools
import json
import os
import sys
from collections import namedtuple

import numpy as np

import roman_cmdlog

N_ICE = 1.25            # amorphous water ice deposited at ~90-100 K (porous; compact
                        # crystalline ice is 1.29-1.31, ASW at 10-30 K ~1.2)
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

# Median QE of each flight SCA vs wavelength, DCL at 95 K (roman_technical_information
# data/WideFieldInstrument/FPSPerformance/WFI_Quantum_efficiency.ecsv, commit 1e751cf;
# "SCU N" = WFI SCA N), every 0.05 um from 0.50 um, x 1000. The detected fraction
# with no ice is QE = eta (1 - R0): the coating's reflectance shapes the QE curve.
QE_START_UM, QE_STEP_UM = 0.50, 0.05
_QE = {
    1: '''
        392 486 637 718 705 695 722 758 797 836 863 871 870 865 854 844 834 830 824 820
        820 825 826 834 841 851 854 861 862 864 857 858 858 878 881 881 873 858 822
        ''',
    2: '''
        416 582 702 702 685 713 776 820 873 895 923 917 903 886 875 864 858 856 854 855
        857 864 868 878 887 897 900 906 904 899 891 890 887 904 906 905 899 880 835
        ''',
    3: '''
        426 578 689 700 689 711 773 816 852 879 895 890 880 871 860 851 848 850 846 846
        849 856 860 870 878 888 890 895 893 890 883 881 878 896 894 894 885 869 831
        ''',
    4: '''
        414 570 679 683 667 689 765 822 855 886 916 913 906 895 888 876 870 867 866 864
        866 872 876 888 898 909 908 913 912 913 908 909 908 922 923 922 916 895 853
        ''',
    5: '''
        418 563 687 726 715 743 779 829 875 909 909 907 900 892 881 871 866 869 866 866
        867 873 875 886 894 903 907 913 911 911 904 903 901 919 916 918 910 900 878
        ''',
    6: '''
        459 651 748 743 729 753 816 863 900 923 927 919 907 897 889 879 875 877 878 881
        885 893 894 905 916 925 925 932 932 939 939 948 953 950 951 948 947 939 893
        ''',
    7: '''
        420 549 691 740 731 741 788 816 857 891 915 915 909 900 892 880 870 873 870 870
        865 870 873 883 892 901 905 910 907 906 899 899 896 907 916 915 907 893 863
        ''',
    8: '''
        419 560 699 733 720 733 787 824 858 884 901 896 886 877 865 854 850 852 847 847
        849 856 859 869 878 888 891 897 895 895 889 890 889 897 902 906 898 880 831
        ''',
    9: '''
        427 577 702 738 728 759 798 849 896 929 928 925 916 908 897 887 883 886 884 884
        886 893 895 905 914 923 926 933 930 931 925 925 924 931 937 939 929 911 860
        ''',
    10: '''
        422 569 704 728 712 721 791 829 870 905 919 912 904 892 883 870 863 869 860 860
        857 862 869 879 887 897 899 903 898 896 887 886 883 904 902 900 881 844 758
        ''',
    11: '''
        423 575 686 717 710 743 781 829 869 896 891 886 877 869 860 851 849 852 850 851
        854 861 863 873 882 891 894 900 897 896 888 886 884 892 898 900 891 880 852
        ''',
    12: '''
        419 567 707 728 703 712 768 820 867 901 921 919 914 907 897 886 878 876 876 878
        878 883 881 891 901 908 909 916 919 930 933 947 954 950 949 950 963 957 923
        ''',
    13: '''
        438 611 711 709 703 730 794 855 887 910 898 888 877 868 860 851 846 854 850 853
        854 862 867 878 888 898 900 905 902 902 894 892 889 908 907 903 884 850 786
        ''',
    14: '''
        414 581 697 699 684 714 768 825 878 899 925 919 905 888 878 869 863 862 862 865
        867 874 878 889 900 910 913 919 918 915 908 908 906 914 923 921 915 894 847
        ''',
    15: '''
        439 608 730 754 745 764 799 829 860 885 886 880 869 861 849 841 837 838 837 839
        842 848 852 862 872 882 884 890 888 884 877 875 872 889 891 888 879 856 807
        ''',
    16: '''
        439 623 747 756 740 760 800 835 869 895 897 890 877 868 855 846 841 842 842 845
        848 855 859 871 882 893 897 904 902 899 894 893 892 901 911 908 901 877 820
        ''',
    17: '''
        444 587 730 778 772 787 851 877 920 944 960 955 945 936 928 910 902 901 898 897
        900 906 913 925 934 945 945 952 949 949 945 946 945 953 961 958 946 925 865
        ''',
    18: '''
        389 421 629 714 710 691 725 758 802 841 864 875 882 874 870 856 851 847 837 842
        837 839 836 844 852 859 859 866 868 881 883 895 902 900 900 902 910 901 854
        ''',
}

COATING_BOUNDS = ((1.2, 3.0), (10.0, 600.0))     # per layer: index, thickness (nm)
# Start grids over the coating: one layer fine, two layers coarse.
GRID_1 = [(n, t) for n in np.arange(1.3, 2.81, 0.1) for t in np.arange(20.0, 501.0, 20.0)]
_G2 = [(n, t) for n in (1.4, 1.7, 2.0, 2.3, 2.6) for t in (40.0, 100.0, 160.0, 240.0, 340.0)]
GRID_2 = [a + b for a in _G2 for b in _G2]
R0_MAX = 0.10           # mean bare-coating reflectance allowed over the 8 WFI bands (no QE curve)
R0_SOFT = 0.0005        # penalty scale above R0_MAX (one sigma per 0.05 %: nearly a hard limit)
D0_MAX = 50.0           # most ice (nm) at the time origin (just out of decontamination)
QE_RANGE_UM = (0.80, 2.35)   # QE points fitted (blueward the QE drop is absorption, not R0)
QE_SIGMA = 0.01         # error of each QE point (absolute) in the coating fit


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


def qe_curve(sca, lo=QE_RANGE_UM[0], hi=QE_RANGE_UM[1], path=None):
    """(lambda in um, median QE) of WFI SCA `sca` from lo to hi um: the embedded
    DCL table, or the full WFI_Quantum_efficiency.ecsv at `path`."""
    if path:
        from astropy.table import Table
        t = Table.read(path, format='ascii.ecsv')
        lam = np.asarray(t['wavelength'], float) / 1000.0
        q = np.asarray(t[f'SCU {int(sca)}'], float)
    else:
        q = np.array(_QE[int(sca)].split(), float) / 1000.0
        lam = QE_START_UM + QE_STEP_UM * np.arange(len(q))
    k = (lam >= lo - 1e-9) & (lam <= hi + 1e-9)
    return lam[k], q[k]


def qe_fit(lam, q, coat):
    """(eta, eta (1 - R0)): the bare coating's detected fraction scaled to a QE
    curve, eta = the internal QE (least squares, at most 1)."""
    t = 1.0 - np.abs(reflection(lam, 0.0, coat)) ** 2
    eta = min(1.0, float(np.sum(q * t) / np.sum(t * t)))
    return eta, eta * t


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


def d0_grid(d0_max):
    """d0 start values: 11 steps up to d0_max, or every 20 nm for a wide range
    (fine enough to land in the right interference fringe)."""
    if d0_max <= 200:
        return tuple(np.linspace(0.0, d0_max, 11))
    return tuple(np.arange(0.0, d0_max + 1.0, 20.0))


class _Problem:
    """Residuals of the trend points for the parameters, in this order: the
    coating [n, t per layer] (coat_per 'global': one for every region,
    'region': one per region; none when `coating` is given), d0 (fit_d0
    'global': one, 'region': one per region), one grey offset per epoch
    (fit_grey), one rate per region.

    Ice thickness d(t) = d0 + rate (t - t0), with t0 the time origin (None:
    each point's reference time) and d0 held in [0, d0_max]. With qe
    ({region: (lambda, QE)}), each region's bare coating is also fitted to its
    QE curve as eta (1 - R0) (eta <= 1, solved per region); regions without a
    curve keep the mean-R0 limit r0_max."""

    def __init__(self, rows, model, *, coating=None, n_sub=N_SUB, n_layers=1, coat_per='global',
                 d0=0.0, fit_d0=False, d0_max=D0_MAX, t0=None, grey=None, fit_grey=False,
                 sys_pct=0.0, r0_max=R0_MAX, qe=None, qe_sigma=QE_SIGMA):
        self.rows, self.model, self.n_sub, self.r0_max = rows, model, n_sub, r0_max
        self.f = rows['filter'].str.upper().to_numpy()
        self.t = rows['mjd'].to_numpy(float)
        self.tref = rows['mjd_ref'].to_numpy(float)
        self.t0 = self.tref if t0 is None else np.full(len(self.t), float(t0))
        self.t0_before = t0 is not None and bool(np.any(self.tref != self.t0))
        self.y = rows['pct'].to_numpy(float)
        self.sig = np.hypot(rows['pct_err'].to_numpy(float), sys_pct)
        self.regions = sorted(set(_region_key(rows)))
        rmap = {r: i for i, r in enumerate(self.regions)}
        self.ireg = np.array([rmap[r] for r in _region_key(rows)])
        n_r = len(self.regions)
        # coating: None (fitted), one Coating for every region, or {region: Coating}
        if coating is None:
            self.coat_mode, self.fixed, self.n_layers = coat_per, None, n_layers
        else:
            self.coat_mode = 'fixed'
            self.fixed = [coating[r] if isinstance(coating, dict) else coating
                          for r in self.regions]
            self.n_layers = len(self.fixed[0].layers)
        nl2 = 2 * self.n_layers
        self.n_coat = {'global': nl2, 'region': nl2 * n_r}.get(self.coat_mode, 0)
        # d0: a number, or {region: nm} (missing regions get the mean)
        if isinstance(d0, dict):
            mean = float(np.mean(list(d0.values()))) if d0 else 0.0
            self.d0 = np.array([float(d0.get(r, mean)) for r in self.regions])
        else:
            self.d0 = np.full(n_r, float(d0))
        self.fit_d0, self.d0_max = fit_d0, d0_max
        self.d0_grid = d0_grid(d0_max)
        self.fit_grey = fit_grey
        t_ep = rows.groupby('epoch')['mjd'].median()
        self.epochs = sorted(rows['epoch'].unique(), key=lambda e: t_ep[e])
        emap = {e: i for i, e in enumerate(self.epochs)}
        self.iep = rows['epoch'].map(emap).to_numpy()
        self.grey_fixed = np.array([(grey or {}).get(e, 0.0) for e in self.epochs])
        self.n_d0 = {'global': 1, 'region': n_r}.get(fit_d0, 0)
        self.n_grey = len(self.epochs) if fit_grey else 0
        self.n_glob = self.n_coat + self.n_d0 + self.n_grey
        self.qe = [(qe or {}).get(r) for r in self.regions]
        self.qe_sigma = qe_sigma
        self.has_qe = any(q is not None for q in self.qe)

    def split(self, p):
        """(coating per region, d0 per region, grey per epoch, rate per region)."""
        p = np.asarray(p, float)
        n_r, nl2 = len(self.regions), 2 * self.n_layers
        if self.coat_mode == 'global':
            coats = [coating_from(p[:nl2], self.n_sub)] * n_r
        elif self.coat_mode == 'region':
            coats = [coating_from(p[i * nl2:(i + 1) * nl2], self.n_sub) for i in range(n_r)]
        else:
            coats = self.fixed
        k = self.n_coat
        d0 = (np.full(n_r, p[k]) if self.fit_d0 == 'global'
              else p[k:k + self.n_d0] if self.fit_d0 == 'region' else self.d0)
        k += self.n_d0
        grey = p[k:k + self.n_grey] if self.fit_grey else self.grey_fixed
        return coats, d0, grey, p[self.n_glob:]

    def pack(self, coats, d0, grey, rates):
        """The parameter vector for (coating per region, d0, grey, rates)."""
        if self.coat_mode == 'global':
            head = [v for la in coats[0].layers for v in la]
        elif self.coat_mode == 'region':
            head = [v for c in coats for la in c.layers for v in la]
        else:
            head = []
        d0 = np.broadcast_to(np.asarray(d0, float), (len(self.regions),))
        d0p = {'global': [float(np.median(d0))], 'region': list(d0)}.get(self.fit_d0, [])
        g = list(grey) if self.fit_grey else []
        return np.array(head + d0p + g + list(rates), float)

    def thickness(self, d0, rates):
        """Ice at each point's time and at its reference time (nm, >= 0)."""
        r, a = rates[self.ireg], d0[self.ireg]
        return (np.maximum(a + r * (self.t - self.t0), 0.0),
                np.maximum(a + r * (self.tref - self.t0), 0.0))

    def predict(self, p):
        coats, d0, grey, rates = self.split(p)
        d, dref = self.thickness(d0, rates)
        cache = {}
        out = np.empty(len(self.y))
        for i in range(len(self.y)):
            c = coats[self.ireg[i]]
            v = []
            for dd in (d[i], dref[i]):
                k = (self.f[i], c, round(float(dd), 9))
                if k not in cache:
                    cache[k] = self.model.band_T(self.f[i], dd, c)
                v.append(cache[k])
            out[i] = 100.0 * (v[0] / v[1] - 1.0)
        return out + grey[self.iep]

    def prior(self, coats):
        """Coating residuals: each region's QE curve vs eta (1 - R0), or, without
        a curve, the mean-R0 limit (an A/R coating: a detector with QE ~0.9
        can't reflect much; without a limit the fit trades a thick, strongly
        reflecting layer against the rates)."""
        if self.coat_mode == 'fixed':
            return np.zeros(0)
        out, seen = [], set()
        for c, q in zip(coats, self.qe):
            if q is not None:
                out.append((qe_fit(q[0], q[1], c)[1] - q[1]) / self.qe_sigma)
            elif self.r0_max and c not in seen:
                seen.add(c)
                out.append([max(0.0, mean_r0(c) - self.r0_max) / R0_SOFT])
        return np.concatenate(out) if out else np.zeros(0)

    def resid(self, p):
        return np.append((self.predict(p) - self.y) / self.sig, self.prior(self.split(p)[0]))

    def linear_start(self, coats, d0=None, rate_guess=None):
        """Grey offsets (fit_grey) and rates solving the thin-ice linear model
        for given coatings (one per region) and d0 (a number or one per
        region): weighted least squares, closed form. The slope is taken at
        each point's reference thickness (from rate_guess when t0 is before
        the reference). chi2 includes the coating prior."""
        n_r = len(self.regions)
        d0 = self.d0 if d0 is None else np.broadcast_to(np.asarray(d0, float), (n_r,))
        rg = np.zeros(n_r) if rate_guess is None else np.asarray(rate_guess, float)
        dref = np.maximum(d0[self.ireg] + rg[self.ireg] * (self.tref - self.t0), 0.0)
        h = 0.5
        slope = {}
        s = np.empty(len(self.y))
        for i, (f, dd) in enumerate(zip(self.f, dref)):
            c = coats[self.ireg[i]]
            k = (f, c, round(float(dd), 6))
            if k not in slope:
                slope[k] = 100.0 * (self.model.band_T(f, dd + h, c)
                                    / self.model.band_T(f, dd, c) - 1.0) / h
            s[i] = slope[k]
        a = np.zeros((len(self.y), self.n_grey + n_r))
        a[np.arange(len(self.y)), self.n_grey + self.ireg] = s * (self.t - self.tref)
        if self.fit_grey:
            a[np.arange(len(self.y)), self.iep] = 1.0
        y = self.y - (0.0 if self.fit_grey else self.grey_fixed[self.iep])
        w = 1.0 / self.sig
        sol, *_ = np.linalg.lstsq(a * w[:, None], y * w, rcond=None)
        chi2 = float(np.sum(((a @ sol - y) * w) ** 2) + np.sum(self.prior(coats) ** 2))
        return sol, chi2

    def scan(self, coat_sets, d0_vals, keep=1):
        """The `keep` best (chi2, coatings, d0, solution) of the linear model over
        candidate coatings (each a list per region; best d0 of each) and one d0
        for every region (keep 1: just the best)."""
        best = []
        for coats in coat_sets:
            b = None
            for d0 in d0_vals:
                sol, chi2 = self.linear_start(coats, d0)
                if self.t0_before:
                    sol, chi2 = self.linear_start(coats, d0, sol[self.n_grey:])
                if b is None or chi2 < b[0]:
                    b = (chi2, coats, d0, sol)
            best.append(b)
        best.sort(key=lambda v: v[0])
        return best[:keep] if keep > 1 else best[0]


N_STARTS = 4            # coatings from the grid solved non-linearly (the fit has local minima)


def _grid_starts(prob, keep=N_STARTS):
    """Start vectors from a grid over the coating (when fitted; one coating for
    every region) and one d0 (when fitted), rates (and grey offsets) from the
    linear model; with fit_d0 'region', then each region's d0 on the grid in
    turn. The `keep` best coatings, best first."""
    n_r = len(prob.regions)
    if prob.coat_mode == 'fixed':
        sets = [prob.fixed]
    else:
        sets = []
        for c in (GRID_1 if prob.n_layers == 1 else GRID_2):
            coat = coating_from(c, prob.n_sub)
            if not prob.has_qe and prob.r0_max and mean_r0(coat) > prob.r0_max:
                continue
            sets.append([coat] * n_r)
    out = []
    for chi2, coats, d0, sol in prob.scan(sets, prob.d0_grid if prob.fit_d0 else (None,),
                                          keep=max(2, keep))[:keep]:
        d0s = prob.d0.copy() if d0 is None else np.full(n_r, float(d0))
        if prob.fit_d0 == 'region' and n_r > 1:
            for i in range(n_r):
                for v in prob.d0_grid:
                    trial = d0s.copy()
                    trial[i] = v
                    s, c = prob.linear_start(coats, trial)
                    if prob.t0_before:
                        s, c = prob.linear_start(coats, trial, s[prob.n_grey:])
                    if c < chi2:
                        chi2, d0s, sol = c, trial, s
        out.append(prob.pack(coats, d0s, sol[:prob.n_grey], sol[prob.n_grey:]))
    return out


def _best_solve(prob, starts):
    """_solve from each start; the lowest chi2."""
    best = None
    for p0 in starts:
        r = _solve(prob, p0, *_bounds(prob))
        if best is None or r[3]['chi2'] < best[3]['chi2']:
            best = r
    return best


def _solve(prob, p0, lo, hi):
    from scipy.optimize import least_squares
    p0 = np.clip(p0, np.asarray(lo) + 1e-9, np.asarray(hi) - 1e-9)
    res = least_squares(prob.resid, p0, bounds=(lo, hi), x_scale='jac', diff_step=1e-4)
    n_y = len(prob.y)
    dof = max(1, len(res.fun) - len(res.x))
    chi2 = float(np.sum(res.fun ** 2))
    try:       # pinv: a parameter at its bound or a degenerate coating leaves J^T J singular
        cov = np.linalg.pinv(res.jac.T @ res.jac) * max(1.0, chi2 / dof)
        err = np.sqrt(np.clip(np.diag(cov), 0, None))
    except np.linalg.LinAlgError:
        cov, err = None, np.full(len(res.x), np.nan)
    return res.x, err, cov, {'chi2': chi2, 'dof': dof,
                             'chi2_phot': float(np.sum(res.fun[:n_y] ** 2)),
                             'chi2_coat': float(np.sum(res.fun[n_y:] ** 2))}


def _bounds(prob):
    lo, hi = [], []
    n_c = prob.n_coat // 2
    lo += [COATING_BOUNDS[0][0], COATING_BOUNDS[1][0]] * n_c
    hi += [COATING_BOUNDS[0][1], COATING_BOUNDS[1][1]] * n_c
    lo += [0.0] * prob.n_d0
    hi += [prob.d0_max] * prob.n_d0
    n = prob.n_grey + len(prob.regions)
    return lo + [-np.inf] * n, hi + [np.inf] * n


def _coat_cols(coat, q=None):
    """Coating columns of a rates row: layers, mean R0, and the QE match."""
    out = {}
    for i, (n, t) in enumerate(coat.layers, 1):
        out[f'n{i}'], out[f't{i}_nm'] = float(n), float(t)
    out['mean_R0_pct'] = 100.0 * mean_r0(coat)
    if q is not None:
        eta, m = qe_fit(q[0], q[1], coat)
        out['qe_eta'], out['qe_rms_pct'] = eta, 100.0 * float(np.sqrt(np.mean((m - q[1]) ** 2)))
    return out


def fit_global(rows, model, *, coating=None, n_sub=N_SUB, n_layers=1, coat_per='region', d0=0.0,
               fit_d0=False, d0_max=D0_MAX, t0=None, fit_grey=False, sys_pct=0.0, r0_max=R0_MAX,
               qe=None, qe_sigma=QE_SIGMA):
    """Stage 1: coating (unless given; one for every region, or one per region
    with coat_per 'region') + d0 (fit_d0 'global' or 'region') + grey offsets
    (fit_grey) + one rate per region of `rows`, jointly over every filter and
    epoch. A per-region coating starts from the shared fit and from each
    region's own grid, whichever fits that region better."""
    kw = dict(n_sub=n_sub, n_layers=n_layers, d0=d0, fit_d0=fit_d0, d0_max=d0_max, t0=t0,
              sys_pct=sys_pct, r0_max=r0_max, qe=qe, qe_sigma=qe_sigma)
    shared = _Problem(rows, model, coating=coating, coat_per='global', fit_grey=fit_grey, **kw)
    p, err, cov, st = _best_solve(shared, _grid_starts(shared))
    prob = shared
    if coating is None and coat_per == 'region' and len(shared.regions) > 1:
        coats, d0s, grey, rates = shared.split(p)
        gmap = dict(zip(shared.epochs, grey))
        rc, rd, rr = [], [], []
        for i, reg in enumerate(shared.regions):
            sub = _Problem(rows[[k == reg for k in _region_key(rows)]].reset_index(drop=True),
                           model, coat_per='global', grey=gmap, fit_grey=False,
                           **{**kw, 'fit_d0': 'region' if fit_d0 else False,
                              'd0': float(d0s[i])})
            q = _best_solve(sub, [sub.pack(coats[i:i + 1], d0s[i:i + 1], [], rates[i:i + 1])]
                            + _grid_starts(sub))[0]
            c, d, _, r = sub.split(q)
            rc.append(c[0])
            rd.append(d[0])
            rr.append(r[0])
        prob = _Problem(rows, model, coat_per='region', fit_grey=fit_grey, **kw)
        p, err, cov, st = _solve(prob, prob.pack(rc, rd, grey, rr), *_bounds(prob))
    coats, d0s, grey, rates = prob.split(p)
    n_r = len(prob.regions)
    k = prob.n_coat
    if fit_d0 == 'global':
        d0_err = np.full(n_r, err[k])
    elif fit_d0 == 'region':
        d0_err = err[k:k + n_r]
    else:
        d0_err = np.zeros(n_r)
    out = {
        'coats': coats, 'coat_mode': prob.coat_mode,
        'd0': d0s, 'd0_errs': d0_err,
        'grey_pct': ({e: float(g) for e, g in zip(prob.epochs, grey)} if fit_grey else {}),
        'grey_pct_err': ({e: float(v) for e, v in
                          zip(prob.epochs, err[k + prob.n_d0:k + prob.n_d0 + prob.n_grey])}
                         if fit_grey else {}),
        **st, 'n_points': int(len(prob.y)),
        'regions': prob.regions, 'rates': rates, 'rate_errs': err[prob.n_glob:],
        'prob': prob, 'p': p,
    }
    if cov is not None and prob.n_glob and n_r:
        sd = np.sqrt(np.diag(cov))
        corr = cov / np.outer(sd, sd)
        out['corr_rate_global'] = float(np.nanmax(np.abs(corr[prob.n_glob:, :prob.n_glob])))
    return out


def fit_rates(rows, model, coats, *, fit_coat=False, d0=0.0, fit_d0=False, d0_max=D0_MAX,
              t0=None, grey=None, sys_pct=0.0, r0_max=R0_MAX, qe=None, qe_sigma=QE_SIGMA,
              rates=None, min_points=3):
    """Stage 2: per region, the rate (and with fit_d0 its own d0, with fit_coat
    its own coating) with the grey offsets fixed. coats = {region: Coating}
    (a cell without its own entry takes its SCA's, else the first one) or one
    Coating; d0 = a number or {region: nm}, filled the same way; rates = None
    or {region: nm/day}, filled the same way. Starts: that coating with that
    d0 and rate, and with d0 from its grid (rate from the linear model); the
    better fit is kept. Returns a table: sca, cell_x, cell_y,
    rate_nm_day, rate_err, d0_nm, d0_err, coating columns, chi2r, n_points,
    n_filters, n_stars_med."""
    import pandas as pd

    def lookup(m, key):
        if not isinstance(m, dict):
            return m
        return m.get(key, m.get((key[0], -1, -1), next(iter(m.values()))))

    out = []
    for key, g in rows.groupby(['sca', 'cell_x', 'cell_y'], sort=True):
        key = tuple(int(v) for v in key)
        n_par = 1 + (1 if fit_d0 else 0) + (2 * len(lookup(coats, key).layers) if fit_coat else 0)
        if len(g) < min_points + n_par - 1:
            continue
        coat = lookup(coats, key)
        prob = _Problem(g.reset_index(drop=True), model, coating=None if fit_coat else coat,
                        n_layers=len(coat.layers), coat_per='region', d0=lookup(d0, key),
                        fit_d0='region' if fit_d0 else False, d0_max=d0_max, t0=t0, grey=grey,
                        sys_pct=sys_pct, r0_max=r0_max,
                        qe={key: qe.get(key)} if qe else None, qe_sigma=qe_sigma)
        _, cs, dd, sol = prob.scan([[coat]], prob.d0_grid if fit_d0 else (None,))
        starts = [prob.pack(cs, prob.d0 if dd is None else [dd], [], sol)]
        if rates is not None:
            starts.insert(0, prob.pack([coat], prob.d0, [], [lookup(rates, key)]))
        p, err, _, st = _best_solve(prob, starts)
        c, d0s, _, rr = prob.split(p)
        k = prob.n_coat
        out.append({'sca': key[0], 'cell_x': key[1], 'cell_y': key[2],
                    'rate_nm_day': float(rr[0]), 'rate_err': float(err[-1]),
                    'd0_nm': float(d0s[0]), 'd0_err': float(err[k]) if fit_d0 else 0.0,
                    **_coat_cols(c[0], prob.qe[0]),
                    'chi2r': st['chi2_phot'] / max(1, len(g) - len(p)), 'n_points': int(len(g)),
                    'n_filters': int(g['filter'].nunique()),
                    'n_stars_med': float(g['n_stars'].median()), 'coat_obj': c[0]})
    return pd.DataFrame(out)


def resolve_t0(spec, tr):
    """--ice-t0: None (each point's reference epoch), an epoch label of the
    trend table, an MJD, or a date (YYYY-MM-DD[THH:MM])."""
    if spec is None:
        return None
    s = str(spec).strip()
    ep = tr.loc[tr['epoch'] == s, 'mjd']
    if len(ep):
        return float(ep.median())
    try:
        return float(s)
    except ValueError:
        pass
    from astropy.time import Time
    try:
        return float(Time(s).mjd)
    except ValueError:
        raise SystemExit(f'[roman_ice] --ice-t0 {spec!r}: not an epoch of the trend, an MJD '
                         'or a date')


def qe_curves(regions, qe=True, qe_range=QE_RANGE_UM):
    """{region: (lambda, QE)}: each SCA's curve (the embedded table, or the
    WFI_Quantum_efficiency.ecsv given as qe), for the field (sca 0) the mean
    of the SCAs fitted; None when qe is off."""
    if not qe:
        return None
    path = qe if isinstance(qe, str) else None
    scas = sorted({r[0] for r in regions if r[0] > 0})
    per = {}
    for s in scas:
        try:
            per[s] = qe_curve(s, *qe_range, path=path)
        except KeyError:
            _log(f'no QE curve for SCA {s}: its coating keeps the mean-R0 limit')
    out = {r: per[r[0]] for r in regions if r[0] in per}
    if per and any(r[0] == 0 for r in regions):
        lam = next(iter(per.values()))[0]
        field = (lam, np.mean([v[1] for v in per.values()], axis=0))
        out.update({r: field for r in regions if r[0] == 0})
    return out


def run(tr, out, *, title='', cell=None, n_ice=N_ICE, d0=0.0, fit_d0=False, d0_max=D0_MAX,
        t0=None, coating=None, coat_per='region', n_sub=N_SUB, n_layers=1, fit_grey=False,
        sys_pct=0.0, r0_max=R0_MAX, qe=True, qe_range=QE_RANGE_UM, qe_sigma=QE_SIGMA):
    """The ice fit on a roman-trend trend table; writes the outputs (out(name) ->
    path) and returns the fit summary. fit_d0: False (d0 fixed), 'global' (one
    for every SCA) or 'region' (one per SCA, and per cell / for the field in
    stage 2). coat_per: 'region' (a coating per SCA, and per cell / for the
    field in stage 2) or 'global' (one for all). t0: the time origin of the
    ice (None, an epoch label, an MJD or a date), where it was d0."""
    import pandas as pd
    rows = fit_rows(tr)
    if rows.empty:
        _log('no trend points after the reference epoch: no ice fit')
        return None
    t0_mjd = resolve_t0(t0, tr)
    filters = sorted(rows['filter'].str.upper().unique())
    model = IceModel(filters, n_ice=n_ice)
    sca_rows = rows[(rows['sca'] > 0) & (rows['cell_x'] < 0)]
    if sca_rows.empty:          # --region: its box is the only region
        sca_rows = rows[rows['cell_x'] < 0]
    qe_map = qe_curves(sorted(set(_region_key(rows))), qe, qe_range)
    per_coat = coating is None and coat_per == 'region'
    _log(f'joint fit: {len(sca_rows)} points, {sca_rows["filter"].nunique()} filters, '
         f'{sca_rows["epoch"].nunique()} epochs, {sca_rows["sca"].nunique()} SCA(s)'
         + (', grey offset per epoch' if fit_grey else '')
         + (f', d0 fitted ({fit_d0}, 0-{d0_max:g} nm)' if fit_d0 else f', d0 = {d0:g} nm')
         + (f', t0 = MJD {t0_mjd:.3f}' if t0_mjd is not None else ', t0 = reference epoch')
         + (', coating per region' if per_coat else '')
         + (', coating fitted to the QE curves' if qe_map and coating is None else ''))
    g = fit_global(sca_rows, model, coating=coating, n_sub=n_sub, n_layers=n_layers,
                   coat_per=coat_per, d0=d0, fit_d0=fit_d0, d0_max=d0_max, t0=t0_mjd,
                   fit_grey=fit_grey, sys_pct=sys_pct, r0_max=r0_max, qe=qe_map,
                   qe_sigma=qe_sigma)
    grey = g['grey_pct'] or None
    prob = g['prob']
    for r, c in zip(g['regions'], g['coats']):
        _log(f'SCA {r[0]} coating (top first) {coating_label(c)} '
             f'(mean R0 {100 * mean_r0(c):.1f} %)')
    _log(f'chi2 = {g["chi2"]:.1f} / {g["dof"]} dof (trend points {g["chi2_phot"]:.1f}, '
         f'coating prior {g["chi2_coat"]:.1f})')
    rates = pd.DataFrame([{'level': 'sca', 'sca': r[0], 'cell_x': r[1], 'cell_y': r[2],
                           'rate_nm_day': float(v), 'rate_err': float(e),
                           'd0_nm': float(a), 'd0_err': float(b),
                           **_coat_cols(c, q), 'coat_obj': c}
                          for r, v, e, a, b, c, q in zip(g['regions'], g['rates'], g['rate_errs'],
                                                         g['d0'], g['d0_errs'], g['coats'],
                                                         prob.qe)])
    # Per-SCA chi2 / point counts from the joint fit's residuals.
    res = prob.resid(g['p'])[:len(prob.y)]
    rr = pd.DataFrame({'i': prob.ireg, 'r2': res ** 2})
    agg = rr.groupby('i').agg(chi2=('r2', 'sum'), n_points=('r2', 'size'))
    rates['chi2r'] = (agg['chi2'] / agg['n_points'].clip(lower=1)).to_numpy()
    rates['n_points'] = agg['n_points'].to_numpy()
    by = sca_rows.groupby(['sca', 'cell_x', 'cell_y'])
    rates['n_filters'] = [by.get_group(r)['filter'].nunique() for r in prob.regions]
    rates['n_stars_med'] = [float(by.get_group(r)['n_stars'].median()) for r in prob.regions]
    parts = [rates]
    # Stage 2: cells and the field start from their SCA's coating and d0 (the
    # field from the first SCA's), and fit their own when those are per region.
    coat_reg = dict(zip(g['regions'], g['coats']))
    d0_reg = {r: float(v) for r, v in zip(g['regions'], g['d0'])}
    per_d0 = fit_d0 == 'region'
    s2 = dict(fit_coat=per_coat, d0=d0_reg if per_d0 else float(g['d0'][0]), fit_d0=per_d0,
              d0_max=d0_max, t0=t0_mjd, grey=grey, sys_pct=sys_pct, r0_max=r0_max, qe=qe_map,
              qe_sigma=qe_sigma, rates={r: float(v) for r, v in zip(g['regions'], g['rates'])})
    field = rows[(rows['sca'] == 0) & (rows['cell_x'] < 0)]
    if len(field):
        parts.append(fit_rates(field, model, coat_reg, **s2).assign(level='field'))
    cells = rows[rows['cell_x'] >= 0]
    if len(cells):
        parts.append(fit_rates(cells, model, coat_reg, **s2).assign(level='cell'))
    allr = pd.concat(parts, ignore_index=True)
    coat_of = {(int(a.sca), int(a.cell_x), int(a.cell_y)): a.coat_obj
               for a in allr.itertuples()}
    # ice at each region's reference epoch (= d0 unless t0 is before it)
    tref_reg = rows.groupby(['sca', 'cell_x', 'cell_y'])['mjd_ref'].median()
    allr['d_ref_nm'] = [max(0.0, a.d0_nm + (0.0 if t0_mjd is None else a.rate_nm_day * (
        tref_reg.get((a.sca, a.cell_x, a.cell_y), t0_mjd) - t0_mjd))) for a in allr.itertuples()]
    cols = ['level', 'sca', 'cell_x', 'cell_y', 'rate_nm_day', 'rate_err', 'd0_nm', 'd0_err',
            'd_ref_nm', 'n1', 't1_nm', 'n2', 't2_nm', 'mean_R0_pct', 'qe_eta', 'qe_rms_pct',
            'chi2r', 'n_points', 'n_filters', 'n_stars_med']
    allr = allr[[c for c in cols if c in allr]]
    if cell:
        allr.insert(4, 'cell', np.where(allr['level'] == 'cell', cell, -1))
    allr.to_csv(out('ice_rates.csv'), index=False, float_format='%.5f')
    _log(f'wrote {out("ice_rates.csv")}')

    # Every point with its model (per-SCA rows from the joint fit, field and
    # cell rows with their own stage-2 fit).
    ra = {(int(a.sca), int(a.cell_x), int(a.cell_y)): (a.rate_nm_day, a.d0_nm)
          for a in allr.itertuples()}
    keys = _region_key(rows)
    rows = rows.assign(rate_nm_day=[ra.get(k, (np.nan, np.nan))[0] for k in keys],
                       d0_nm=[ra.get(k, (np.nan, np.nan))[1] for k in keys])
    rows = rows[rows['rate_nm_day'].notna()].reset_index(drop=True)
    rows['model_pct'] = predict_rows(rows, model, coat_of, grey, t0_mjd)
    rows['resid_sigma'] = (rows['pct'] - rows['model_pct']) / np.hypot(rows['pct_err'], sys_pct)
    keep = ['filter', 'sca', 'cell_x', 'cell_y', 'epoch', 'ref_epoch', 'mjd', 'mjd_ref',
            'n_stars', 'pct', 'pct_err', 'rate_nm_day', 'd0_nm', 'model_pct', 'resid_sigma']
    rows[keep].to_csv(out('ice_model.csv'), index=False, float_format='%.5f')
    _log(f'wrote {out("ice_model.csv")}')

    whole = allr[allr['level'] != 'cell']
    fld = allr[allr['level'] == 'field']
    ref = fld.iloc[0] if len(fld) else whole.iloc[0]
    fkey = (int(ref['sca']), int(ref['cell_x']), int(ref['cell_y']))
    rate_f, d_ref = float(ref['rate_nm_day']), float(ref['d_ref_nm'])
    t_last = float((rows['mjd'] - rows['mjd_ref']).max())
    d_last = d_ref + rate_f * t_last
    lam = np.arange(0.45, 2.40, 0.005)
    tabs = []
    for a in whole.itertuples():
        key = (int(a.sca), int(a.cell_x), int(a.cell_y))
        c = coat_of[key]
        r0 = reflection(lam, 0.0, c, n_ice)
        dr = a.d_ref_nm
        rl = reflection(lam, dr + a.rate_nm_day * t_last, c, n_ice)
        rf = reflection(lam, dr, c, n_ice)
        t = pd.DataFrame({'sca': a.sca, 'lambda_um': lam, 'R0_pct': 100 * np.abs(r0) ** 2,
                          'phase0_deg': np.degrees(np.angle(r0)),
                          'R_ref_pct': 100 * np.abs(rf) ** 2, 'R_last_pct': 100 * np.abs(rl) ** 2,
                          'change_last_pct': 100 * ((1 - np.abs(rl) ** 2) / (1 - np.abs(rf) ** 2)
                                                    - 1)})
        q = (qe_map or {}).get(key)
        if q is not None:
            eta = qe_fit(q[0], q[1], c)[0]
            t['qe_model'] = eta * (1 - np.abs(r0) ** 2)
            t['qe_meas'] = np.interp(lam, q[0], q[1], left=np.nan, right=np.nan)
        tabs.append(t)
    pd.concat(tabs, ignore_index=True).to_csv(out('ice_coating.csv'), index=False,
                                              float_format='%.5f')
    _log(f'wrote {out("ice_coating.csv")}')

    coat_f = coat_of[fkey]
    per_day = {f: model.change_pct(f, d_ref + rate_f, d_ref, coat_f) for f in filters}

    def coat_json(c):
        return {'layers': [{'n': float(n), 't_nm': float(t)} for n, t in c.layers],
                'mean_R0_pct': 100.0 * mean_r0(c)}

    summary = {
        'model': f'vacuum | ice | {n_layers if coating is None else len(coating.layers)}-layer '
                 'A/R coating | HgCdTe, normal incidence; band average over the stpsf '
                 'throughput, flat F_nu',
        'n_ice': n_ice, 'n_sub': n_sub,
        'coating_per': 'fixed' if coating is not None else coat_per,
        'coating_sca': {f'{r[0]}': coat_json(c) for r, c in zip(g['regions'], g['coats'])},
        'coating_field': coat_json(coat_f),
        'qe': (qe if isinstance(qe, str) else 'embedded') if qe_map else None,
        'qe_range_um': list(qe_range) if qe_map else None, 'qe_sigma': qe_sigma,
        'r0_max_pct': 100.0 * r0_max,
        'fit_d0': fit_d0 or 'fixed', 'd0_max_nm': d0_max,
        't0_mjd': t0_mjd, 'd0_nm_field': float(ref['d0_nm']), 'd_ref_nm_field': d_ref,
        'd0_nm_sca': {f'{r[0]}': float(v) for r, v in zip(g['regions'], g['d0'])},
        'd0_nm_sca_err': {f'{r[0]}': float(v) for r, v in zip(g['regions'], g['d0_errs'])},
        'fit_grey': fit_grey, 'grey_pct': g['grey_pct'], 'grey_pct_err': g['grey_pct_err'],
        'chi2': g['chi2'], 'dof': g['dof'], 'chi2r': g['chi2'] / g['dof'],
        'chi2_phot': g['chi2_phot'], 'chi2_coat': g['chi2_coat'],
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
    print(whole.to_string(index=False, float_format=lambda v: f'{v:.4f}'))
    print('change per day of ice growth at the field rate (%): '
          + ', '.join(f'{f} {v:+.3f}' for f, v in per_day.items()))

    plot_fit(rows, allr, summary, coat_of, model, out('ice_fit.png'), title=title,
             qe=qe_map, t0=t0_mjd)
    plot_rate_map(allr[allr['level'] == 'sca'], 4096, out('ice_rate_scas.png'),
                  title=f'{title}: ice growth rate per SCA')
    if cell and (allr['level'] == 'cell').any():
        cl = allr[allr['level'] == 'cell']
        plot_rate_map(cl, cell, out('ice_rate_cells.png'),
                      title=f'{title}: ice growth rate, {cell}-px cells')
        plot_rate_map(cl, cell, out('ice_rate_cells_err.png'),
                      title=f'{title}: error of the ice growth rate, {cell}-px cells',
                      value='rate_err')
        if per_d0:
            plot_rate_map(cl, cell, out('ice_d0_cells.png'),
                          title=f'{title}: ice at the time origin, {cell}-px cells',
                          value='d0_nm')
        if per_coat:
            plot_rate_map(cl, cell, out('ice_r0_cells.png'),
                          title=f'{title}: bare-coating reflectance, {cell}-px cells',
                          value='mean_R0_pct')
    return summary


def predict_rows(rows, model, coats, grey=None, t0=None):
    """Model change (%) for trend rows with rate_nm_day and d0_nm columns;
    coats = {(sca, cell_x, cell_y): Coating} or one Coating; t0 = the time
    origin (MJD; None = each row's reference time)."""
    r = rows['rate_nm_day'].to_numpy(float)
    a = rows['d0_nm'].to_numpy(float)
    tref = rows['mjd_ref'].to_numpy(float)
    t0v = tref if t0 is None else float(t0)
    d = np.maximum(a + r * (rows['mjd'].to_numpy(float) - t0v), 0.0)
    dref = np.maximum(a + r * (tref - t0v), 0.0)
    cs = ([coats.get(k) for k in _region_key(rows)] if isinstance(coats, dict)
          else [coats] * len(rows))
    out = np.array([model.change_pct(f, x, y, c)
                    for f, x, y, c in zip(rows['filter'].str.upper(), d, dref, cs)])
    if grey:
        out = out + rows['epoch'].map(grey).fillna(0.0).to_numpy(float)
    return out


# ---------------------------------------------------------------------------
# Plots
# ---------------------------------------------------------------------------

PIVOT_UM = {'F062': 0.620, 'F087': 0.869, 'F106': 1.060, 'F129': 1.293, 'F146': 1.464,
            'F158': 1.577, 'F184': 1.842, 'F213': 2.115}


def plot_fit(rows, rates, summary, coats, model, path, *, title='', qe=None, t0=None):
    """Per filter: measured change per SCA (and the field) vs time with the model;
    then the change vs wavelength at the last epoch, the coating reflectance per
    SCA, and (with QE curves) each SCA's QE vs its coating model."""
    import matplotlib
    import matplotlib.pyplot as plt
    import roman_catalog_plots as cp
    filters = [f for f in PIVOT_UM if f in set(rows['filter'].str.upper())]
    whole = rows[rows['cell_x'] < 0]
    scas = sorted(s for s in whole['sca'].unique() if s > 0)
    qe_scas = [s for s in scas if qe and qe.get((s, -1, -1)) is not None]
    n = len(filters) + 2 + (1 if qe_scas else 0)
    fig, axes = cp._grid(plt, n, panel=(4.0, 3.1), ncols=min(5, n))
    tab = matplotlib.colormaps['tab20']
    col = {s: tab((s - 1) % 20) for s in range(1, 19)}
    grey = summary['grey_pct'] or {}
    t_start = float(rows['mjd_ref'].min())
    t_end = float(rows['mjd'].max())
    for ax, f in zip(axes, filters):
        t = whole[whole['filter'].str.upper() == f]
        ax.set_title(f, fontsize=10)
        for s in scas + [0]:
            g = t[t['sca'] == s].sort_values('mjd')
            if g.empty:
                continue
            c = cp._INK if s == 0 else col[s]
            ax.errorbar(g['mjd'] - t_start, g['pct'], g['pct_err'], fmt='s' if s == 0 else 'o',
                        color=c, ms=4 if s == 0 else 3, capsize=0, lw=1, zorder=5 if s == 0 else 3)
            # model line: dense in time, grey offsets drawn at the epochs only
            tt = np.linspace(float(g['mjd_ref'].iloc[0]), t_end, 40)
            r = float(g['rate_nm_day'].iloc[0])
            tref, a = float(g['mjd_ref'].iloc[0]), float(g['d0_nm'].iloc[0])
            orig = tref if t0 is None else t0
            dref = max(0.0, a + r * (tref - orig))
            coat = coats[(int(s), -1, -1)]
            m = [model.change_pct(f, max(0.0, a + r * (x - orig)), dref, coat) for x in tt]
            ax.plot(tt - t_start, m, '-' if s == 0 else '--', color=c, lw=1.4 if s == 0 else 0.9,
                    zorder=4)
            if grey:
                ax.plot(g['mjd'] - t_start, g['model_pct'], 'x', color=c, ms=5)
        ax.axhline(0, color=cp._TEXT, lw=0.6)
        ax.set_xlabel('days since reference', fontsize=9)
        ax.set_ylabel('flux change (%)', fontsize=9)

    # Change vs wavelength at the last epoch, field rate and coating.
    ax = axes[len(filters)]
    lam = np.arange(0.45, 2.40, 0.005)
    rate = summary['field_rate_nm_day']
    d_last = summary['ice_last_nm']
    d_ref = summary['d_ref_nm_field']
    fld_c = [k for k in coats if k[1] < 0 and k[0] == 0]
    coat_f = coats[fld_c[0]] if fld_c else coats[(scas[0], -1, -1)]
    r_ref = np.abs(reflection(lam, d_ref, coat_f, summary['n_ice'])) ** 2
    r_last = np.abs(reflection(lam, d_last, coat_f, summary['n_ice'])) ** 2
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
    ax.set_title(f'field: ice {d_ref:.1f} -> {d_last:.1f} nm in {summary["days_last"]:.1f} d',
                 fontsize=10)
    cp._note(ax, 'line: monochromatic\nsquare: measured\nring: band model', loc='lower left')

    # Bare-coating reflectance per SCA (solid) and with the ice at the last epoch (dashed).
    ax = axes[len(filters) + 1]
    for s in scas:
        c = coats[(s, -1, -1)]
        ax.plot(lam, 100 * np.abs(reflection(lam, 0.0, c, summary['n_ice'])) ** 2,
                color=col[s], lw=1.5)
    ax.plot(lam, 100 * r_last, '--', color='#e5a039', lw=1.2)
    ax.set_xlabel('wavelength (um)', fontsize=9)
    ax.set_ylabel('reflectance R (%)', fontsize=9)
    if summary['coating_per'] == 'region' and len(scas) > 1:
        ax.set_title('bare A/R coating per SCA', fontsize=10)
    else:
        ax.set_title(f'A/R: {coating_label(coat_f)}', fontsize=10 if len(coat_f.layers) == 1
                     else 8)
    cp._note(ax, 'solid: bare coating R0 per SCA\ndashed: field + ice at last epoch',
             loc='upper right')
    if qe_scas:
        ax = axes[len(filters) + 2]
        for s in qe_scas:
            ql, qq = qe[(s, -1, -1)]
            c = coats[(s, -1, -1)]
            eta = qe_fit(ql, qq, c)[0]
            ax.plot(ql, qq, 'o', color=col[s], ms=3)
            ax.plot(lam, eta * (1 - np.abs(reflection(lam, 0.0, c)) ** 2), '-', color=col[s],
                    lw=1.2)
        ax.set_xlim(ql.min() - 0.05, ql.max() + 0.05)
        ax.set_xlabel('wavelength (um)', fontsize=9)
        ax.set_ylabel('QE', fontsize=9)
        ax.set_title('QE (DCL) vs eta (1 - R0)', fontsize=10)
        cp._note(ax, 'points: measured median QE\nline: coating model', loc='lower right')
    items = [(cp._INK, f'field ({rate:.2f} nm/d)', 's', '-')]
    for s in scas:
        r = rates.loc[(rates['level'] == 'sca') & (rates['sca'] == s), 'rate_nm_day']
        items.append((col[s], f'SCA {s} ({float(r.iloc[0]):.2f} nm/d)' if len(r) else f'SCA {s}',
                      'o', '--'))
    if grey:
        items.append((cp._TEXT, 'model incl. grey offset (lines: ice only)', 'x', ''))
    sub = (f'chi2r {summary["chi2r"]:.2f}'
           + (', grey offset per epoch' if grey else '')
           + (f', ice <= {summary["d0_max_nm"]:g} nm at t0' if summary['fit_d0'] != 'fixed'
              else ''))
    cp._finish(fig, plt, path, f'{title}: ice model fit ({sub})', legend=cp._legend(plt, items),
               ncol=min(8, len(items)))


_MAP_LABELS = {'rate_nm_day': 'ice growth rate (nm/day)',
               'rate_err': 'error of the ice growth rate (nm/day)',
               'd0_nm': 'ice at the time origin (nm)',
               'mean_R0_pct': 'mean bare-coating R0 over the 8 bands (%)'}


def plot_rate_map(rates, cell, path, *, title, value='rate_nm_day'):
    """Rate (or another rates column: rate_err, d0_nm, mean_R0_pct) per SCA
    (cell 4096) or per cell on the WFI focal plane, in roman-phot's mosaic
    layout."""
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
    label = _MAP_LABELS.get(value, value)
    unit = label[label.rfind('(') + 1:-1] if label.endswith(')') else ''
    note = (f'{len(vals)} {"SCAs" if cell >= 4096 else "cells"}: median {np.median(vals):.3f}, '
            f'range {vals.min():.3f} to {vals.max():.3f} {unit}')
    with matplotlib.rc_context():
        make_bkg_mosaic_png(maps, path, superpixel=cell, stretch_mode='percentile',
                            pct_lo=2, pct_hi=98, quiet=True, title=title,
                            cbar_label=label, note=note, dpi=130)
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


def parse_qe(spec):
    """--ice-qe: on (the embedded DCL table), off, or a WFI_Quantum_efficiency.ecsv."""
    v = str(spec)
    if v.lower() in ('on', 'off'):
        return v.lower() == 'on'
    if not os.path.exists(v):
        raise argparse.ArgumentTypeError(f'--ice-qe: on, off or a QE table; {v!r} not found')
    return v


def parse_range(spec):
    try:
        lo, hi = (float(x) for x in str(spec).split(','))
    except ValueError:
        raise argparse.ArgumentTypeError('--ice-qe-range needs LO,HI in um, e.g. 0.8,2.35')
    return lo, hi


def add_ice_args(ap, prefix='--ice-'):
    """The ice-model options (shared by roman-trend --ice and roman-ice)."""
    ap.add_argument(f'{prefix}n', dest='ice_n', type=float, default=N_ICE,
                    help='Refractive index of the ice (default: amorphous ice at ~90-100 K)')
    ap.add_argument(f'{prefix}d0', dest='ice_d0', type=parse_d0, default='fit-region',
                    metavar='NM|fit|fit-region',
                    help='Ice on the coating at the time origin (--ice-t0) (nm); fit = one '
                         'value for every SCA; fit-region = one per SCA, per cell and for the '
                         'field, each in 0 to --ice-d0-max')
    ap.add_argument(f'{prefix}d0-max', dest='ice_d0_max', type=float, default=D0_MAX,
                    help='Most ice (nm) a fitted d0 may have at the time origin')
    ap.add_argument(f'{prefix}t0', dest='ice_t0', default=None, metavar='EPOCH|MJD|DATE',
                    help='Time origin of the ice: an epoch of the trend (e.g. "EP1 P1"), an MJD '
                         'or a date (2026-09-20); default: the reference epoch. d(t) = d0 + '
                         'rate (t - t0)')
    ap.add_argument(f'{prefix}grey', dest='ice_grey', action='store_true',
                    help='Also fit one grey offset per epoch, shared by every filter and SCA')
    ap.add_argument(f'{prefix}coating', dest='ice_coating', type=parse_coating, default=None,
                    metavar='N,T_NM[,N2,T2]|fit',
                    help='Fix the A/R coating (index, thickness in nm per layer, top first) '
                         'instead of fitting it')
    ap.add_argument(f'{prefix}coating-per', dest='ice_coating_per', choices=('region', 'global'),
                    default='region',
                    help='Fitted coating: one per SCA (and per cell / for the field), or one '
                         'for every SCA')
    ap.add_argument(f'{prefix}layers', dest='ice_layers', type=int, choices=(1, 2), default=2,
                    help='Layers in the fitted A/R coating')
    ap.add_argument(f'{prefix}qe', dest='ice_qe', type=parse_qe, default=True,
                    metavar='on|off|ECSV',
                    help="Fit each SCA's bare coating to its DCL QE curve too, QE = eta (1 - R0) "
                         '(embedded table, or roman_technical_information\'s '
                         'WFI_Quantum_efficiency.ecsv); off = mean-R0 limit only')
    ap.add_argument(f'{prefix}qe-range', dest='ice_qe_range', type=parse_range,
                    default=QE_RANGE_UM, metavar='LO,HI',
                    help='Wavelengths (um) of the QE curve fitted')
    ap.add_argument(f'{prefix}qe-sigma', dest='ice_qe_sigma', type=float, default=QE_SIGMA,
                    help='Error of each QE point (absolute QE): the weight of the QE curve')
    ap.add_argument(f'{prefix}substrate-n', dest='ice_substrate_n', type=float, default=N_SUB,
                    help='Refractive index of the detector material under the coating')
    ap.add_argument(f'{prefix}sys-pct', dest='ice_sys_pct', type=float, default=0.0,
                    help='Systematic error (%%) added in quadrature to every trend point')
    ap.add_argument(f'{prefix}max-r0', dest='ice_max_r0', type=float, default=100 * R0_MAX,
                    help='Largest mean reflectance (%%) of the bare A/R coating over the eight '
                         'WFI bands, for SCAs without a QE curve (a soft limit; 0 = none)')


def run_from_args(tr, out, args, *, title='', cell=None):
    coat = args.ice_coating
    return run(tr, out, title=title, cell=cell, n_ice=args.ice_n,
               d0=args.ice_d0 if isinstance(args.ice_d0, float) else 0.0,
               fit_d0={'fit': 'global', 'fit-region': 'region'}.get(args.ice_d0, False),
               d0_max=args.ice_d0_max, t0=args.ice_t0,
               coating=coating_from(coat, args.ice_substrate_n) if coat else None,
               coat_per=args.ice_coating_per,
               n_sub=args.ice_substrate_n, n_layers=args.ice_layers, fit_grey=args.ice_grey,
               sys_pct=args.ice_sys_pct, r0_max=args.ice_max_r0 / 100.0,
               qe=args.ice_qe, qe_range=args.ice_qe_range, qe_sigma=args.ice_qe_sigma)


def build_parser():
    ap = argparse.ArgumentParser(
        prog='roman-ice',
        description='Fit a thin-film ice model (ice on an A/R coating on HgCdTe, thickness '
                    'growing linearly in time from ~0 at the time origin) to a roman-trend '
                    'trend table: the coating per SCA (with its QE curve) and the ice growth '
                    'rate per SCA and per cell.',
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
