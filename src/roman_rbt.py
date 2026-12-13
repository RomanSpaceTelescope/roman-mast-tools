#!/usr/bin/env python
"""Predicted total sky background (MJy/sr) for Roman WFI pointings, from the
STScI Roman Background Tool (rbt).

rbt (spacetelescope/roman_notebooks, notebooks/background_visualization_tool/
rbt.py) reads a precomputed background cache that STScI hosts online: one
binary file per HEALPix pixel (nside 128, ~0.46 deg) holding, for every day
of the year, the zodiacal light spectrum, plus the in-field galactic light
(ISM) spectrum. A fixed telescope thermal self-emission spectrum (R. Ryan
2020) is added, and E. Han's NIRCam-informed correction scales the model
down below 1.67 um (to 0.66 at 0.7 um). The sum is the sky Roman should see.

This module re-implements rbt's data path rather than importing it: rbt
needs healpy, prints on every call and gates days through a full-year
visibility calculation, none of which is needed for an exposure that was
already taken. What is kept exactly: the cache files, the wavelength grids,
the NIRCam correction and the "calendar day (Jan 1 = 0)" indexing.

What is added for Roman images:

  * Band averaging with the CRDS photom effective area A(lambda)
    (~/.roman-mast-tools/wfi_effective_area_0090.npz or $ROMAN_RBT_EFFAREA,
    made by build_effective_area_table; mean of the 18 SCAs, or one SCA via sca=):
    weights A/lambda (photon counting). Falls back to a top-hat between the
    half-maximum edges (as roman_zodi) if the table is missing.
  * Spatial interpolation. rbt takes the nearest HEALPix pixel. Here the
    pixel-centre values are interpolated linearly (on a tangent plane) so the
    focal-plane maps have no steps at pixel edges; it equals rbt at the
    pixel centres. Downloaded cache files are kept on disk (ROMAN_RBT_CACHE,
    default ~/.cache/roman-mast-tools/rbt).

Usage
-----
    # Predicted background for one pointing in every imaging filter:
    roman-rbt --ra 268.0 --dec 65.5 --time 2026-09-20T12:00:00

    # One filter, several pointings from a CSV (columns ra, dec, time):
    roman-rbt --filter F158 --csv pointings.csv
"""

import argparse
import functools
import os
import sys
import time
import urllib.request

import numpy as np

from roman_zodi import ROMAN_BANDS
import roman_cmdlog

CACHE_URL = 'https://archive.stsci.edu/missions/roman/simulations/straylight/sl_cache/'
CACHE_VERSION = '2025.5'
NSIDE = 128
# rbt's static reference data (wavelength grid of the cache files, thermal
# spectrum), pinned to the roman_notebooks commit this port was checked against.
REFDATA_URL = ('https://raw.githubusercontent.com/spacetelescope/roman_notebooks/'
               'd2dbc3d3de8f5e92ace2395b8e8a9d6f601fad0b/notebooks/'
               'background_visualization_tool/refdata/')
WAVE_FILE = 'std_spectrum_wavelengths.txt'
THERMAL_FILE = 'thermal_curve_roman_rryan_v1.0.csv'
MODEL_NAME = f'rbt/sl_cache-{CACHE_VERSION}'
N_LAMBDA = 64             # samples across a band; thermal rises steeply in F213

# E. Han's NIRCam correction (rbt.modify_background): measured/model ratios
# at the NIRCam pivot wavelengths.
_NIRCAM_PIVOT_UM = [0.705, 0.902, 1.154, 1.501]
_NIRCAM_RATIO = [0.656, 0.680, 0.819, 0.982]


def available():
    """rbt needs no extra packages; it needs network access the first time a
    sky pixel is used (or a pre-filled cache directory)."""
    return True


def cache_dir():
    d = os.environ.get('ROMAN_RBT_CACHE') or os.path.join(
        os.path.expanduser('~'), '.cache', 'roman-mast-tools', 'rbt')
    return os.path.join(d, CACHE_VERSION)


def _fetch(url, path, *, tries=3, timeout=60):
    """Download url to path once (atomic rename); later calls read the file."""
    if os.path.exists(path):
        return path
    os.makedirs(os.path.dirname(path), exist_ok=True)
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=timeout) as resp:
                data = resp.read()
            tmp = f'{path}.{os.getpid()}.part'
            with open(tmp, 'wb') as f:
                f.write(data)
            os.replace(tmp, path)
            return path
        except Exception:
            if i == tries - 1:
                raise
            time.sleep(5 * (i + 1))


# ---------------------------------------------------------------------------
# Static data and the NIRCam correction (as in rbt.py)
# ---------------------------------------------------------------------------

@functools.lru_cache(maxsize=None)
def _static():
    """(cache wavelength grid, thermal wavelength grid, thermal MJy/sr)."""
    d = os.path.join(cache_dir(), 'refdata')
    abs_wave = np.loadtxt(_fetch(REFDATA_URL + WAVE_FILE, os.path.join(d, WAVE_FILE)))
    th = np.genfromtxt(_fetch(REFDATA_URL + THERMAL_FILE, os.path.join(d, THERMAL_FILE)),
                       delimiter=',').T
    return abs_wave, th[0], th[1]


def _interp(wave, spec, new_wave):
    # rbt: interp1d(..., bounds_error=False, fill_value=0.0)
    return np.interp(new_wave, wave, spec, left=0.0, right=0.0)


def modify_background(bg_flux, wave):
    """rbt.background.modify_background: smooth the 0.5 um cutoff, replace
    0.41-1.668 um by the model times the NIRCam measured/model ratios.
    Linear in bg_flux, so it can be applied to each component separately."""
    flux = np.array(bg_flux, float)
    first = np.where((wave >= 0.4) & (wave <= 0.5))[0]
    if first.size > 1:
        flux[first] = np.interp(wave[first], [wave[first[0]], wave[first[-1]]],
                                [flux[first[0]], flux[first[-1]]])
    nircam = np.array(_NIRCAM_RATIO) * np.interp(_NIRCAM_PIVOT_UM, wave, flux)
    fit = np.polyfit(_NIRCAM_PIVOT_UM, _NIRCAM_RATIO, 2)
    fix = np.where((wave >= 0.41) & (wave <= 0.624))[0]
    blue = np.where(wave <= 0.41)[0]
    red = np.where(wave >= 1.668)[0]
    w_mod = np.concatenate((wave[blue], wave[fix], _NIRCAM_PIVOT_UM, wave[red]))
    f_mod = np.concatenate((flux[blue], np.polyval(fit, wave[fix]) * flux[fix],
                            nircam, flux[red]))
    return _interp(w_mod, f_mod, wave)


# ---------------------------------------------------------------------------
# HEALPix (RING, nside 128) without healpy
# ---------------------------------------------------------------------------

def ang2pix_ring(nside, ra_deg, dec_deg):
    """HEALPix RING pixel index of each (ra, dec); healpy's
    ang2pix(nside, ra, dec, nest=False, lonlat=True)."""
    ra = np.asarray(ra_deg, float)
    z = np.sin(np.radians(np.asarray(dec_deg, float)))
    za = np.abs(z)
    tt = np.mod(np.radians(ra), 2 * np.pi) / (np.pi / 2)    # in [0, 4)
    ncap = 2 * nside * (nside - 1)
    npix = 12 * nside * nside
    pix = np.empty(np.broadcast(ra, z).shape, np.int64)

    eq = za <= 2.0 / 3.0
    # Equatorial belt
    t1 = nside * (0.5 + tt[eq])
    t2 = nside * z[eq] * 0.75
    jp = (t1 - t2).astype(np.int64)
    jm = (t1 + t2).astype(np.int64)
    ir = nside + 1 + jp - jm
    kshift = 1 - (ir & 1)
    ip = ((jp + jm - nside + kshift + 1) // 2) % (4 * nside)
    pix[eq] = ncap + (ir - 1) * 4 * nside + ip
    # Polar caps
    pc = ~eq
    tp = tt[pc] - np.floor(tt[pc])
    tmp = nside * np.sqrt(3 * (1 - za[pc]))
    jp = (tp * tmp).astype(np.int64)
    jm = ((1 - tp) * tmp).astype(np.int64)
    ir = jp + jm + 1
    ip = (tt[pc] * ir).astype(np.int64) % (4 * ir)
    pix[pc] = np.where(z[pc] > 0, 2 * ir * (ir - 1) + ip, npix - 2 * ir * (ir + 1) + ip)
    return pix


# ---------------------------------------------------------------------------
# Cache files
# ---------------------------------------------------------------------------

def _cache_path(pix):
    s = str(int(pix)).zfill(6)
    return f'{s[:4]}/sl_pix_{s}.bin'


@functools.lru_cache(maxsize=64)     # ~0.3 MB each; an exposure uses 15-30
def _pixel(pix):
    """Parse one cache file: (ra, dec, nonzodi spectrum, day->packed index,
    zodi spectra per packed day), all on the cache wavelength grid."""
    abs_wave, _, _ = _static()
    nw = abs_wave.size
    head = np.dtype([('pix_ra', 'f8'), ('pix_dec', 'f8'),
                     ('upos', [('x', 'f8'), ('y', 'f8'), ('z', 'f8')]),
                     ('nonzodi_bg', ('f8', nw)), ('iday_index', ('i4', 366))])
    days = np.dtype([('zodi_bg', ('f8', nw)), ('stray_light_bg', ('f8', nw))])
    rel = _cache_path(pix)
    path = _fetch(CACHE_URL + rel, os.path.join(cache_dir(), rel))
    with open(path, 'rb') as f:
        buf = f.read()
    h = np.frombuffer(buf, dtype=head, count=1)
    z = np.frombuffer(buf, dtype=days, offset=head.itemsize)
    return (float(h['pix_ra'][0]), float(h['pix_dec'][0]), h['nonzodi_bg'][0].copy(),
            h['iday_index'][0].copy(), z['zodi_bg'].copy())


def calendar_day(obstime):
    """rbt's calendar day: whole days since Jan 1 (UTC) of the observation year."""
    from astropy.time import Time
    t = Time(obstime)
    jan1 = Time(f'{t.utc.datetime.year}-01-01T00:00:00', scale='utc')
    return int(np.floor((t.utc - jan1).jd))


# Optional: build it once with build_effective_area_table from the CRDS photom
# files; without it the band average is a top hat. Kept outside the package.
EFFAREA_FILE = os.environ.get('ROMAN_RBT_EFFAREA') or os.path.join(
    os.path.expanduser('~'), '.roman-mast-tools', 'wfi_effective_area_0090.npz')


@functools.lru_cache(maxsize=None)
def _effarea_table():
    """CRDS photom effective areas (m^2) per filter and SCA, or None if the
    table is missing. npz keys: wave (um), sca (detector numbers, order of the
    rows) and one (n_sca, n_wave) array per filter."""
    if not os.path.exists(EFFAREA_FILE):
        return None
    z = np.load(EFFAREA_FILE)
    return {k: z[k] for k in z.files}


def build_effective_area_table(crds_dir, out=EFFAREA_FILE, first=73, last=90):
    """Collect the effective_area curves of roman_wfi_photom_00{first..last}.asdf
    (one file per SCA, WFI01..18) into one small npz (EFFAREA_FILE)."""
    import asdf
    tab, scas = {}, []
    for n in range(first, last + 1):
        with asdf.open(os.path.join(crds_dir, f'roman_wfi_photom_{n:04d}.asdf')) as a:
            t = a['roman']
            scas.append(int(str(t['meta']['instrument']['detector'])[3:]))
            for f, e in t['phot_table'].items():
                if e['effective_area'] is None:
                    continue
                w = np.asarray(e['wavelength'], float)
                if 'wave' not in tab:
                    tab['wave'] = w
                assert np.allclose(w, tab['wave']), 'wavelength grids differ'
                tab.setdefault(f, []).append(np.asarray(e['effective_area'], np.float32))
    order = np.argsort(scas)
    out_d = {'wave': tab.pop('wave'), 'sca': np.array(scas)[order]}
    for f, rows in tab.items():
        out_d[f] = np.stack(rows)[order]
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    np.savez_compressed(out, **out_d)
    return out


def _band_weights(filter_name, n=N_LAMBDA, sca=None):
    """(wavelengths, weights) of the band average. Photon counting through a
    filter: weight = effective area(lambda) / lambda, from the CRDS photom
    files (mean over the 18 SCAs, or one SCA if `sca` is given). Falls back
    to a top-hat between the half-maximum edges (ROMAN_BANDS) with 1/lambda
    weights if the table or the filter is missing."""
    tab = _effarea_table()
    if tab is not None and filter_name in tab:
        rows = tab[filter_name]
        if sca is None:
            A = rows.mean(axis=0)
        else:
            A = rows[list(tab['sca']).index(int(sca))]
        lam = tab['wave']
        keep = A > 1e-4 * A.max()
        i = np.where(keep)[0]
        sl = slice(i[0], i[-1] + 1)
        return lam[sl], np.maximum(A[sl], 0.0) / lam[sl]
    lo, hi = ROMAN_BANDS[filter_name]
    lam = np.linspace(lo, hi, n)
    return lam, 1.0 / lam


def pixel_band_values(pix, day, filter_name, sca=None):
    """Band-averaged rbt components (MJy/sr) at one cache pixel on one day:
    dict with zodi, ism, thermal, total, plus the pixel centre ra/dec."""
    from scipy.integrate import trapezoid
    abs_wave, th_wave, th_flux = _static()
    ra, dec, nonzodi, day_index, zodi = _pixel(pix)
    k = day_index[day] if 0 <= day < day_index.size else -1
    lam, w = _band_weights(filter_name, sca=sca)
    norm = trapezoid(w, lam)

    def band(spec_on_thermal_grid):
        s = np.interp(lam, th_wave, modify_background(spec_on_thermal_grid, th_wave))
        return float(trapezoid(s * w, lam) / norm)

    out = {'ra': ra, 'dec': dec,
           'ism': band(_interp(abs_wave, nonzodi, th_wave)),
           'thermal': band(th_flux),
           'zodi': band(_interp(abs_wave, zodi[k], th_wave)) if 0 <= k < len(zodi) else np.nan}
    out['total'] = out['zodi'] + out['ism'] + out['thermal']
    return out


def rbt_mjysr(ra_deg, dec_deg, obstime, filter_name, sca=None):
    """Band-averaged rbt background in MJy/sr at each (ra, dec).

    ra_deg/dec_deg: scalars or same-shape arrays (ICRS degrees). obstime: any
    astropy Time input (one time for all points). Returns (comps, info):
    comps maps 'total', 'zodi', 'ism' (in-field galactic light) and 'thermal'
    to arrays shaped like ra_deg; NaN for filters with no band (DARK) or a
    day missing from the cache. sca (1-18) picks that detector's effective
    area for the band average (default: mean over SCAs). info records model, filter, calendar day and
    the cache pixels used.
    """
    ra = np.asarray(ra_deg, float)
    dec = np.asarray(dec_deg, float)
    filt = str(filter_name).upper()
    info = {'model': MODEL_NAME, 'filter': filt, 'day': None, 'n_pix': 0,
            'band': 'effective_area' if _effarea_table() is not None else 'tophat'}
    comps = {k: np.full(ra.shape, np.nan) for k in ('total', 'zodi', 'ism', 'thermal')}
    good = np.isfinite(ra) & np.isfinite(dec)
    if filt not in ROMAN_BANDS or not good.any():
        return comps, info
    day = calendar_day(obstime)
    info['day'] = day

    # Every cache pixel under the points, plus a ring one pixel width out so
    # the pixel centres surround every point and the interpolation is linear
    # everywhere (not extrapolated).
    rg, dg = ra[good], dec[good]
    step = np.degrees(np.sqrt(4 * np.pi / (12 * NSIDE ** 2)))
    cosd = np.maximum(np.cos(np.radians(dg)), 1e-3)
    pixels = set()
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            pixels.update(np.unique(ang2pix_ring(
                NSIDE, rg + dx * step / cosd, np.clip(dg + dy * step, -90, 90))).tolist())
    pixels = sorted(pixels)
    vals = [pixel_band_values(p, day, filt, sca) for p in pixels]
    info['n_pix'] = len(pixels)

    # Gnomonic projection about the mean pointing, then linear interpolation
    # over the pixel centres; nearest pixel (what rbt does) as a fallback.
    from scipy.interpolate import LinearNDInterpolator, NearestNDInterpolator
    pra = np.array([v['ra'] for v in vals])
    pdec = np.array([v['dec'] for v in vals])
    v0 = _unit(rg, dg).mean(axis=0)
    ra0, dec0 = np.degrees(np.arctan2(v0[1], v0[0])), np.degrees(np.arcsin(v0[2] / np.linalg.norm(v0)))
    pxy = _gnomonic(pra, pdec, ra0, dec0)
    qxy = _gnomonic(rg, dg, ra0, dec0)
    for key in ('zodi', 'ism', 'thermal'):
        v = np.array([p[key] for p in vals])
        ok = np.isfinite(v)
        if not ok.any():
            continue
        if ok.sum() >= 3:
            out = LinearNDInterpolator(pxy[ok], v[ok])(qxy)
        else:
            out = np.full(len(qxy), np.nan)
        miss = ~np.isfinite(out)
        if miss.any():
            out[miss] = NearestNDInterpolator(pxy[ok], v[ok])(qxy[miss])
        comps[key][good] = out
    comps['total'] = comps['zodi'] + comps['ism'] + comps['thermal']
    return comps, info


def _unit(ra, dec):
    r, d = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)], axis=-1)


def _gnomonic(ra, dec, ra0, dec0):
    r, d = np.radians(ra), np.radians(dec)
    r0, d0 = np.radians(ra0), np.radians(dec0)
    c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(r - r0)
    x = np.cos(d) * np.sin(r - r0) / c
    y = (np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(r - r0)) / c
    return np.column_stack([x, y])


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def build_parser():
    ap = argparse.ArgumentParser(
        prog='roman-rbt',
        description='Predicted sky background (MJy/sr) for Roman WFI pointings '
                    '(STScI Roman Background Tool cache: zodi + galactic light + thermal).',
        formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__.split('Usage')[1])
    ap.add_argument('--ra', type=float, help='ICRS right ascension, deg')
    ap.add_argument('--dec', type=float, help='ICRS declination, deg')
    ap.add_argument('--time', help='UTC observation time, e.g. 2026-09-20T12:00:00')
    ap.add_argument('--csv', metavar='PATH', help='CSV with columns ra, dec, time (one pointing per row)')
    ap.add_argument("--sca", type=int, help="use this SCA (1-18) effective area; default mean of all")
    ap.add_argument('--filter', default='all',
                    help=f'WFI filter or "all" (default). One of: {", ".join(ROMAN_BANDS)}')
    return ap


@roman_cmdlog.logged('roman-rbt')
def main(argv=None):
    from roman_zodi import _rows_from_csv
    args = build_parser().parse_args(argv)
    if args.csv:
        rows = _rows_from_csv(args.csv)
    elif None not in (args.ra, args.dec, args.time):
        rows = [(args.ra, args.dec, args.time)]
    else:
        sys.exit('[roman_rbt] give --ra, --dec and --time, or --csv')
    filters = list(ROMAN_BANDS) if args.filter.lower() == 'all' else [args.filter.upper()]
    for f in filters:
        if f not in ROMAN_BANDS:
            sys.exit(f'[roman_rbt] unknown filter {f!r}; choose from {", ".join(ROMAN_BANDS)}')

    print('ra_deg,dec_deg,time,day,filter,rbt_mjysr,rbt_zodi_mjysr,rbt_ism_mjysr,rbt_thermal_mjysr')
    for ra, dec, t in rows:
        for f in filters:
            c, info = rbt_mjysr(ra, dec, t, f, sca=args.sca)
            print(f'{ra:.5f},{dec:.5f},{t},{info["day"]},{f},'
                  + ','.join(f'{float(c[k]):.5g}' for k in ('total', 'zodi', 'ism', 'thermal')))


if __name__ == '__main__':
    main()
