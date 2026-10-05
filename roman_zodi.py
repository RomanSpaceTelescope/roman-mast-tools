#!/usr/bin/env python
"""Predicted zodiacal light (MJy/sr) for Roman WFI pointings, via zodipy.

zodipy (Cosmoglobe) integrates the COBE/DIRBE interplanetary-dust model
(Kelsall et al. 1998) along each line of sight, for an observer at the
Sun-Earth L2 point where Roman lives. It returns surface brightness in MJy/sr,
the same unit as the L2 `cal` images.

Two things are Roman-specific here:

  * Band averaging. Each WFI filter is a top-hat between its half-maximum
    edges (stpsf WFI01 throughputs) and the model is averaged with 1/lambda
    weights -- what a photon-counting detector calibrated to flat F_nu sees.
  * Below 1.25 um. The DIRBE model stops at its 1.25 um band, but F062, F087,
    F106 and the blue edges of F129/F146 lie below it. There the zodiacal light
    is scattered sunlight, so the 1.25 um value is scaled by the solar colour
    (5772 K blackbody, within ~7 % of the real solar spectrum 0.5-1.25 um).
    `extrap_frac` reports how much of a band relied on this.

Usage
-----
    # Expected zodi for one pointing in every imaging filter:
    roman-zodi --ra 268.0 --dec 65.5 --time 2026-09-20T12:00:00

    # One filter, several pointings from a CSV (columns ra, dec, time):
    roman-zodi --filter F158 --csv pointings.csv
"""

import argparse
import functools
import sys

import numpy as np

import roman_cmdlog

# Half-maximum band edges in um, from the stpsf WFI01 filter throughputs.
# Per-SCA shifts are ~0.01 um, negligible against the smooth zodi spectrum.
ROMAN_BANDS = {
    'F062': (0.485, 0.761),
    'F087': (0.764, 0.983),
    'F106': (0.935, 1.200),
    'F129': (1.129, 1.453),
    'F146': (0.929, 2.002),
    'F158': (1.387, 1.784),
    'F184': (1.684, 2.005),
    'F213': (1.964, 2.312),
    'PRISM': (0.75, 1.8),  # not a real filter, but for completeness
    'GRISM': (1.0, 1.93),  # not a real filter, but for completeness
}

MODEL_NAME = 'dirbe'
DIRBE_MIN_UM = 1.25       # shortest wavelength the DIRBE model is defined at
SUN_TEFF_K = 5772.0
OBSERVER = 'semb-l2'      # Sun-Earth(-Moon barycentre) L2
N_LAMBDA = 12             # samples across a band; the spectrum is smooth


def available():
    try:
        import zodipy  # noqa: F401
        return True
    except ImportError:
        return False


@functools.lru_cache(maxsize=None)
def _model(lam_um):
    import astropy.units as u
    import zodipy
    return zodipy.Model(lam_um * u.micron, name=MODEL_NAME)


def _solar_fnu(lam_um):
    # Planck B_nu up to constants: nu^3 / (exp(h nu / kT) - 1)
    x = 14387.77 / (np.asarray(lam_um, float) * SUN_TEFF_K)   # hc/(lambda k T), um*K
    return lam_um ** -3 / np.expm1(x)


def band_grid(filter_name, n=N_LAMBDA):
    """Wavelength samples (um) across a filter and the fraction of the band
    (in d ln lambda) below DIRBE_MIN_UM."""
    lo, hi = ROMAN_BANDS[filter_name.upper()]
    lam = np.linspace(lo, hi, n)
    below = np.clip(DIRBE_MIN_UM, lo, hi)
    extrap_frac = np.log(below / lo) / np.log(hi / lo)
    return lam, float(extrap_frac)


def zodi_mjysr(ra_deg, dec_deg, obstime, filter_name, *, obspos=OBSERVER):
    """Band-averaged zodiacal light in MJy/sr at each (ra, dec).

    ra_deg/dec_deg: scalars or same-shape arrays (ICRS degrees). obstime: any
    astropy Time input (one time for all points). Returns (values, info) with
    values shaped like ra_deg; NaN for filters with no band (PRISM, GRISM,
    DARK). info records model, observer and extrap_frac for provenance.
    """
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    from astropy.time import Time
    from scipy.integrate import trapezoid

    ra = np.asarray(ra_deg, float)
    dec = np.asarray(dec_deg, float)
    info = {'model': f'zodipy/{MODEL_NAME}', 'observer': obspos,
            'filter': str(filter_name).upper(), 'extrap_frac': float('nan')}
    if info['filter'] not in ROMAN_BANDS:
        return np.full(ra.shape, np.nan), info

    good = np.isfinite(ra) & np.isfinite(dec)
    out = np.full(ra.shape, np.nan)
    lam, info['extrap_frac'] = band_grid(info['filter'])
    if not good.any():
        return out, info
    coords = SkyCoord(ra[good] * u.deg, dec[good] * u.deg, frame='icrs',
                      obstime=Time(obstime))

    # I_nu(lam) = model(lam) above 1.25 um, else model(1.25 um) x solar colour
    lam_eval = np.maximum(lam, DIRBE_MIN_UM)
    cache = {}
    spec = np.empty((lam.size, int(good.sum())))
    for i, (l, le) in enumerate(zip(lam, lam_eval)):
        key = round(float(le), 6)
        if key not in cache:
            cache[key] = _model(key).evaluate(coords, obspos=obspos).to_value(u.MJy / u.sr)
        spec[i] = cache[key] * (_solar_fnu(l) / _solar_fnu(le))

    w = 1.0 / lam
    out[good] = trapezoid(spec * w[:, None], lam, axis=0) / trapezoid(w, lam)
    return out, info


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def _rows_from_csv(path):
    from astropy.table import Table
    t = Table.read(path, format='ascii.csv')
    for col in ('ra', 'dec', 'time'):
        if col not in t.colnames:
            sys.exit(f'[roman_zodi] {path}: missing column {col!r} (need ra, dec, time)')
    return [(float(r['ra']), float(r['dec']), str(r['time'])) for r in t]


def build_parser():
    ap = argparse.ArgumentParser(
        prog='roman-zodi',
        description='Predicted zodiacal light (MJy/sr) for Roman WFI pointings (zodipy, DIRBE model).',
        formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__.split('Usage')[1])
    ap.add_argument('--ra', type=float, help='ICRS right ascension, deg')
    ap.add_argument('--dec', type=float, help='ICRS declination, deg')
    ap.add_argument('--time', help='UTC observation time, e.g. 2026-09-20T12:00:00')
    ap.add_argument('--csv', metavar='PATH', help='CSV with columns ra, dec, time (one pointing per row)')
    ap.add_argument('--filter', default='all',
                    help=f'WFI filter or "all" (default). One of: {", ".join(ROMAN_BANDS)}')
    ap.add_argument('--observer', default=OBSERVER,
                    help='zodipy observer (default semb-l2 = Roman at L2; "earth" for comparison)')
    return ap


@roman_cmdlog.logged('roman-zodi')
def main(argv=None):
    args = build_parser().parse_args(argv)
    if not available():
        sys.exit('[roman_zodi] zodipy is not installed: pip install zodipy')
    if args.csv:
        rows = _rows_from_csv(args.csv)
    elif None not in (args.ra, args.dec, args.time):
        rows = [(args.ra, args.dec, args.time)]
    else:
        sys.exit('[roman_zodi] give --ra, --dec and --time, or --csv')
    filters = list(ROMAN_BANDS) if args.filter.lower() == 'all' else [args.filter.upper()]
    for f in filters:
        if f not in ROMAN_BANDS:
            sys.exit(f'[roman_zodi] unknown filter {f!r}; choose from {", ".join(ROMAN_BANDS)}')

    from astropy.coordinates import SkyCoord
    import astropy.units as u
    print('ra_deg,dec_deg,time,ecl_lon_deg,ecl_lat_deg,filter,zodi_mjysr,extrap_frac')
    for ra, dec, t in rows:
        ecl = SkyCoord(ra * u.deg, dec * u.deg).barycentrictrueecliptic
        for f in filters:
            val, info = zodi_mjysr(ra, dec, t, f, obspos=args.observer)
            print(f'{ra:.5f},{dec:.5f},{t},{ecl.lon.deg:.3f},{ecl.lat.deg:.3f},'
                  f'{f},{float(val):.5g},{info["extrap_frac"]:.2f}')


if __name__ == '__main__':
    main()
