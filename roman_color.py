"""Build an RGB composite of one SCA (or the full focal plane) in DS9 and/or
as a PNG.

Each RGB channel is specified as a comma-separated key=value list of
`roman_mast.list_data` filters, plus `exposure=N` to pick which exposure
inside that query. Any filter accepted by roman_mast (program, pass,
execution_plan, segment, observation, visit, detector, optical_element,
data_level) can be used.  `filter=Fxxx` is a shortcut for
`optical_element=Fxxx`.

IMPORTANT: each channel spec must be a single shell word that starts with
`key=value` — do NOT attach the spec to the flag with `=`:

    WRONG:  --blue=filter=F062,exposure=4   (argparse sees "filter=F062,exposure=4"
                                             as the value but the shell may also
                                             mis-parse the leading `=`)
    RIGHT:  --blue filter=F062,exposure=4

Example (program 1047 pass 1, three filters):

    roman-color --sca 7 \\
        --blue  program=1047,pass=1,observation=12,exposure=2 \\
        --green program=1047,pass=1,observation=5,exposure=2  \\
        --red   program=1047,pass=1,observation=9,exposure=2

Select by filter name with the --filters shorthand (blue,green,red order):

    roman-color --mosaic --program 1043 --workers 24 \\
        --exposure 4 --filters F062,F129,F213

Equivalent long form using explicit per-channel specs:

    roman-color --mosaic --program 1043 --workers 24 \\
        --blue  filter=F062,exposure=4 \\
        --green filter=F129,exposure=4 \\
        --red   filter=F213,exposure=4

Same SCA, also saved as a PNG. DS9 is optional: if it isn't running you
still get the PNG. With no PATH the name says what is in it: each visit
field (program, execution plan, pass, segment, observation, visit), the
exposure and the filters, a field written once when all three channels
share it and as its blue-green-red values otherwise, e.g.
p01047_ep01_pass001_seg001_obs012-005-009_v001_exp0002_f087-f129-f184_rgb_sca07.png
(…_rgb_mosaic.png with --mosaic).

    roman-color --sca 7 --save-png --program 1047 --pass 1 \\
        --blue observation=12,exposure=2 --green observation=5,exposure=2 \\
        --red observation=9,exposure=2

Full focal plane as a PNG with no DS9 at all. By default the SCAs are tiled
in the fixed WFI focal-plane layout (compact, no reprojection); add
--png-wcs for a north-up reprojected frame, --save-fits for stitched FITS:

    roman-color --mosaic --no-ds9 --save-png mosaic.png --program 1047 \\
        --pass 1 --blue observation=12,exposure=2 \\
        --green observation=5,exposure=2 --red observation=9,exposure=2

PNGs are written pixel-exact (one image pixel per PNG pixel, no DPI
resampling). --png-bin N sets the resolution: N x N detector pixels are
averaged into one PNG pixel. Default 1 for --sca (full 4088x4088) and 4
for --mosaic; --mosaic --png-bin 1 is the full-resolution focal plane.

RGB PNGs carry a title where --gray puts it (top-centre gap of the focal
plane, or a band above a single SCA / the --png-wcs grid): one line per
channel with the visit, exposure(s), filter, exposure time and the
channel's weight, then RA/DEC/start, ecliptic + galactic l/b and
pitch/roll of the blue exposure (the alignment reference). The weight is
the channel's stretch scale 1/(hi - lo), normalised so R + G + B = 1: the
higher it is, the brighter a given MJy/sr shows up in that colour.

Each channel's stretch runs from bkg - 1 rms to bkg + 30/25/20 rms
(blue/green/red), from sigma-clipped stats of its pixels; the log prints
bkg, rms and the limits. --blue-limits / --green-limits / --red-limits LO
HI set them by hand in MJy/sr ("auto" keeps that side), in every RGB mode
(one set for the whole focal plane with --mosaic). Rerun with --from-cache
to try new limits without streaming again:

    roman-color --sca 7 --from-cache --save-png --program 1043 \
        --execution-plan 3 --pass 1 --exposure 4 --filters F062,F129,F213 \
        --blue-limits -0.05 0.6 --green-limits auto 0.7 --red-limits 1.25 2.5

Grayscale, one filter: --gray FILTER (or a full spec) writes one exposure
as a grayscale PNG at full resolution (--png-bin 1 by default in both
modes), titled like roman-phot's image mosaics: visit/exposure/filter/
exposure time, RA/DEC/start, ecliptic + galactic l/b and pitch/roll, with
the SCA outlines + labels and an asinh colorbar. PNG only (no FITS, DS9):

    roman-color --gray F062 --exposure 4 --program 1043 --mosaic
    roman-color --gray filter=F062,exposure=4 --program 1043 --sca 7

Each SCA has its own sky level (a fixed per-detector pattern of up to
~15 %), so a focal-plane mosaic reads as 18 panels and an RGB one gets a
colour tint per SCA. --sky match adds one offset per SCA and channel so
every SCA's sky sits at the median of the 18 (as roman-mosaic --sky
match; the default for --gray), --sky keep shows them as calibrated (the
default for RGB):

    roman-color --mosaic --program 1043 --exposure 4 --filters F062,F129,F213 \\
        --sky match --no-ds9 --save-png

From roman-mosaic folders (no MAST): --mosaic-dir for grayscale, or one
mosaic per channel for RGB. The blue mosaic's grid is the frame, binned to
stay under 8192 px (--png-bin to choose); --sca N shows the first
exposure's SCA N footprint at full resolution, gap-filled by the other
exposures; --clip-to-scas keeps only the first exposure's SCA outlines:

    roman-color --mosaic-dir mosaics/prog01084_filter_F158_dither01_n12 \\
        --gray-stretch sqrt --gray-lo-sigma -1
    roman-color --blue-mosaic mosaics/prog01043_filter_F062_dither01_n12 \\
        --green-mosaic mosaics/prog01043_filter_F129_dither01_n12 \\
        --red-mosaic mosaics/prog01043_filter_F213_dither01_n12 --sca 7
"""
from __future__ import annotations

import argparse
import atexit
import datetime
import io
import os
import re
import sys
import warnings
from types import SimpleNamespace

import numpy as np
from astropy.io import fits
from astropy.stats import sigma_clipped_stats
from scipy.ndimage import shift as ndi_shift
from scipy.signal import fftconvolve

from roman_mast import list_data, close_streams, parse_int_spec
from roman_fits import (
    stream_materialized, stack_exposures_same_sca,
    mosaic_grid, stitch_mosaic, write_mosaic_fits, SequentialFitsWriter,
    _write_hdulist,
)
import roman_cmdlog
from roman_clean import add_clean_args, cleaner_from_args

# pyds9 is optional (not a declared dependency) — --no-ds9 / --save-png /
# --save-fits must work on machines without DS9. Same guard as roman_fits.
try:
    import pyds9
except ImportError:  # pragma: no cover
    pyds9 = None

DS9_TARGET = None  # None → pyds9 default; else the XPA target name


def _connect_ds9():
    if pyds9 is None:
        raise ImportError(
            "pyds9 is required to push into DS9. Install with `pip install "
            "pyds9` (and run `ds9 &`), or pass --no-ds9 with --save-png / "
            "--save-fits for file output only."
        )
    print('[rgb] connecting to DS9 via pyds9', file=sys.stderr)
    return pyds9.DS9(target=DS9_TARGET) if DS9_TARGET else pyds9.DS9()

def _default_out_dir(subdir: str, config_path=None) -> str:
    """Return output_root/subdir from config.ini (same logic as roman_phot),
    falling back to CWD/subdir when no config is found or the path is not
    writable on this machine."""
    import configparser
    from pathlib import Path
    from roman_phot import _is_writable_root

    config = configparser.ConfigParser()
    search = ([Path(config_path)] if config_path
              else [Path.home() / 'config.ini', Path('./config.ini')])
    for p in search:
        if Path(p).exists():
            config.read(p)
            break

    root = None
    if 'paths' in config and 'output_root' in config['paths']:
        candidate = os.path.expandvars(os.path.expanduser(config['paths']['output_root']))
        if _is_writable_root(candidate):
            root = candidate
    if root is None:
        root = os.getcwd()

    base = os.path.join(root, subdir)
    os.makedirs(base, exist_ok=True)
    return base


def _spec_dir_name(specs: dict, *, sca: int | None = None) -> str:
    """Build a descriptive folder name from the three channel specs.

    Format: p{program}_pass{pass}_exp{exp}_B{filter}-G{filter}-R{filter}[_sca{NN}]

    Fields the specs don't share are collapsed to a placeholder rather
    than duplicating. Filter names are pulled from `filter=` /
    `optical_element=` in each spec.
    """
    def _flt(spec):
        return str(spec.get('optical_element',
                            spec.get('filter', 'UNK'))).upper()

    def _shared(key):
        vals = []
        for spec in specs.values():
            if key not in spec:
                continue
            v = spec[key]
            # tuple-ify lists so set-equality works for exposure=1,3,5
            vals.append(tuple(v) if isinstance(v, list) else v)
        unique = set(vals)
        if len(unique) == 1:
            v = next(iter(unique))
            if isinstance(v, tuple):
                return list(v)
            return v
        return None  # differ across channels — omit

    parts = []
    pass_ = _shared('pass_')
    if pass_ is not None:
        parts.append(f'pass{int(pass_):03d}')
    expn = _shared('exposure')
    if expn is not None:
        if isinstance(expn, (list, tuple)):
            parts.append('exp' + '-'.join(f'{int(e):02d}' for e in expn))
        else:
            parts.append(f'exp{int(expn):02d}')

    filters = (f"B{_flt(specs['blue'])}-"
               f"G{_flt(specs['green'])}-"
               f"R{_flt(specs['red'])}")
    parts.append(filters)

    if sca is not None:
        parts.append(f'sca{sca:02d}')

    leaf = '_'.join(parts) if parts else 'rgb'

    # Nest under a program-level parent folder when program is shared.
    prog = _shared('program')
    if prog is not None:
        return os.path.join(f'{int(prog):05d}', leaf)
    return leaf

# roman_mast.list_data filter keys we accept in --red/--green/--blue specs.
# `pass` is a Python keyword → mapped to `pass_` when passed to list_data.
FILTER_KEYS = {
    'program', 'pass', 'pass_', 'execution_plan', 'segment', 'observation',
    'visit', 'detector', 'optical_element', 'data_level',
}
# --l2-dir: local L2 _cal.asdf files to pick exposures from instead of MAST
# (roman_mast.list_local); None = MAST.
L2_DIR = None

INT_KEYS = {'program', 'pass', 'pass_', 'execution_plan', 'segment',
            'observation', 'visit', 'exposure'}


def parse_spec(spec: str) -> dict:
    """Parse `key=val,key=val,...` into a dict, coercing ints where sensible.

    Accepts `filter=Fxxx` as a shortcut for `optical_element=Fxxx`. When
    filter is set and observation is not, roman-color picks the first
    exposure returned by list_data that matches the filter + exposure.
    """
    out = {}
    for part in spec.split(','):
        part = part.strip()
        if not part:
            continue
        if '=' not in part:
            raise ValueError(f'Bad spec fragment {part!r}: expected key=value')
        k, v = part.split('=', 1)
        k = k.strip()
        v = v.strip()
        if k == 'pass':
            k = 'pass_'
        if k == 'filter':
            k = 'optical_element'
        if k == 'exposure':
            # Accept 'N', 'a,b,c', or 'a-b' → list of ints. Single values
            # stay as a plain int for backward compatibility; lists trigger
            # the stack path downstream.
            nums = parse_int_spec(v)
            v = nums[0] if len(nums) == 1 else nums
        elif k in INT_KEYS or (k == 'pass_'):
            v = int(v)
        out[k] = v
    if 'exposure' not in out:
        raise ValueError(f'Spec {spec!r} needs exposure=N')
    return out


def _resolve_exposure(spec: dict):
    """Query MAST and return (exposures, missions, filters_used).

    `exposures` is a list of one or more Exposure objects — length > 1 only
    when the spec's ``exposure=`` value was a list (e.g. 'exposure=1-4'),
    in which case callers co-add them same-SCA via
    `roman_fits.stack_exposures_same_sca`.
    """
    exp_val = spec['exposure']
    exposure_numbers = [int(exp_val)] if isinstance(exp_val, int) \
        else [int(n) for n in exp_val]
    filters = {k: v for k, v in spec.items()
               if k != 'exposure' and (k in FILTER_KEYS or k == 'pass_')}

    res = list_data(**filters, l2_dir=L2_DIR)
    if res.n_exposures == 0:
        raise RuntimeError(f'No exposures returned for {filters}')

    exps = []
    for num in exposure_numbers:
        matches = [c for c in res.exposures if int(c.exposure) == num]
        if not matches:
            avail = sorted({int(e.exposure) for e in res.exposures})
            raise RuntimeError(
                f'{filters}: no exposure {num}; available: {avail}'
            )
        if len(matches) > 1:
            print(f'[rgb] WARNING: {filters} exposure={num} matches '
                  f'{len(matches)} exposures; picking the first '
                  f'(observation={getattr(matches[0], "observation", "?")})',
                  file=sys.stderr)
        exps.append(matches[0])

    first = exps[0]
    tag = ','.join(str(n) for n in exposure_numbers)
    print(f'[rgb] {filters}  exposure={tag}  '
          f'filter={first.optical_element}  visit_id={first.visit_id}'
          + (f'  (stacking {len(exps)} exposures)' if len(exps) > 1 else ''),
          file=sys.stderr)
    return exps, res.missions, filters


def _log_filenames(exp, scas, tag: str):
    """Print the exact _cal.asdf filenames roman-color is about to stream."""
    wanted = set(scas) if scas is not None else set(exp.scas)
    print(f'[rgb] {tag}: {len(wanted)} file(s) to stream:', file=sys.stderr)
    for sca, fname in zip(exp.scas, exp.filenames):
        if sca in wanted:
            print(f'[rgb]   SCA{sca:02d}: {fname}', file=sys.stderr)


def _cleaned(arr):
    """With --clean, `arr` with its holes filled: one image has no other
    exposure to fill what the clean-up masked."""
    if CLEANER is None:
        return arr
    from roman_clean import fill_holes
    return fill_holes(arr)


def fetch_sca(spec: dict, sca: int):
    """Return (data, wcs_header, filter_name, obs, expn, visit_id, exps).

    When the spec requests multiple exposures (``exposure=1-4`` etc.), the
    data is the inverse-variance-weighted same-SCA stack of those exposures;
    header/filter/obs/visit_id come from the first contributing exposure.
    `exps` lists every contributing Exposure (for the PNG title).
    """
    exps, missions, _ = _resolve_exposure(spec)
    first = exps[0]
    _log_filenames(first, [sca],
                   tag=f'exp={int(first.exposure)} '
                       f'filter={first.optical_element}')
    if len(exps) == 1:
        dm_dict = stream_materialized(first, missions, scas=[sca],
                                      max_workers=1, clean=CLEANER)
    else:
        dm_dict = stack_exposures_same_sca(exps, missions, scas=[sca],
                                           max_workers=1, clean=CLEANER)
    dm = dm_dict.get(sca)
    if dm is None:
        raise RuntimeError(f'SCA {sca} missing for exp={int(first.exposure)}')
    try:
        data = _cleaned(np.asarray(dm.data[...], dtype=np.float32))
        try:
            photcal = float(dm.meta.photometry.conversion_megajanskys)
            data = data * photcal
        except (AttributeError, KeyError, TypeError):
            pass
        gwcs = dm.meta.wcs
        wcs_hdr = gwcs.to_fits_sip(bounding_box=gwcs.bounding_box, degree=4)
        filt = str(first.optical_element)
    finally:
        close_streams(dm_dict)
    obs = int(getattr(first, 'observation', 0) or 0)
    return data, wcs_hdr, filt, obs, int(first.exposure), first.visit_id, exps


def fetch_exposure(spec: dict, scas, max_workers: int = 8):
    """Stream all requested SCAs of one exposure in parallel.

    Returns a dict keyed by SCA number:
        {sca: {'data': ndarray, 'hdr': fits.Header}}
    plus a metadata dict with filter/obs/exp/visit_id (identical across SCAs)
    and `exps`, the contributing Exposure objects.

    When the spec requests multiple exposures, each SCA's `data` is the
    inverse-variance-weighted same-SCA stack over the requested exposures.
    """
    exps, missions, _ = _resolve_exposure(spec)
    exp = exps[0]
    _log_filenames(exp, scas,
                   tag=f'exp={int(exp.exposure)} '
                       f'filter={exp.optical_element}')
    if len(exps) == 1:
        dm_dict = stream_materialized(exp, missions, scas=scas,
                                      max_workers=max_workers, clean=CLEANER)
    else:
        dm_dict = stack_exposures_same_sca(
            exps, missions, scas=scas, max_workers=max_workers, clean=CLEANER,
        )
    per_sca = {}
    try:
        for sca, dm in dm_dict.items():
            if dm is None:
                print(f'[rgb] WARNING: SCA {sca} stream returned None',
                      file=sys.stderr)
                continue
            data = _cleaned(np.asarray(dm.data[...], dtype=np.float32))
            try:
                photcal = float(dm.meta.photometry.conversion_megajanskys)
                data = data * photcal
            except (AttributeError, KeyError, TypeError):
                pass
            gwcs = dm.meta.wcs
            hdr = gwcs.to_fits_sip(bounding_box=gwcs.bounding_box, degree=4)
            per_sca[sca] = {'data': data, 'hdr': hdr}
    finally:
        close_streams(dm_dict)
    meta = {
        'filter': str(exp.optical_element),
        'obs': int(getattr(exp, 'observation', 0) or 0),
        'exp': int(exp.exposure),
        'visit_id': exp.visit_id,
        'exps': exps,
    }
    return per_sca, meta


def cache_name(channel: str, meta: dict, sca: int) -> str:
    return (f'{channel}_obs{meta["obs"]:02d}_exp{meta["exp"]:02d}_'
            f'{meta["filter"]}_sca{sca:02d}.fits')


def write_fits(path: str, data: np.ndarray, wcs_hdr: fits.Header):
    hdu = fits.PrimaryHDU(data=data.astype(np.float32), header=wcs_hdr)
    _write_hdulist(fits.HDUList([hdu]), path, overwrite=True)
    print(f'[rgb] wrote {path}', file=sys.stderr)


def _hdulist_bytes(hdulist: fits.HDUList) -> bytes:
    """Serialize an HDUList to bytes.

    writeto(BytesIO) never touches a file descriptor, so it cannot raise the
    'Bad file descriptor' error that on-disk writeto() hits on Mountpoint-S3
    mounts (see roman_fits._write_hdulist). The tempfile fallback is kept as
    a belt-and-braces path only.
    """
    import tempfile
    try:
        buf = io.BytesIO()
        hdulist.writeto(buf)
        return buf.getvalue()
    except OSError:
        with tempfile.NamedTemporaryFile(suffix='.fits', delete=False) as tmp:
            tmp_path = tmp.name
        try:
            hdulist.writeto(tmp_path, overwrite=True)
            with open(tmp_path, 'rb') as f:
                return f.read()
        finally:
            try:
                os.unlink(tmp_path)
            except OSError:
                pass


def _fits_bytes(data: np.ndarray, hdr: fits.Header) -> bytes:
    hdulist = fits.HDUList([fits.PrimaryHDU(data=data.astype(np.float32),
                                            header=hdr)])
    return _hdulist_bytes(hdulist)


def _clean_for_xcorr(img, saturate_sigma: float = 10.0):
    """Prep an image for FFT cross-correlation.

    Subtracts the sigma-clipped median, divides by the sigma-clipped std
    (so each channel contributes similar weight regardless of intensity
    scale), then clips at ±`saturate_sigma`. The clip is critical: on
    fields with a few very bright saturated stars, the raw correlation
    peak parks at (0, 0) because saturated pixels dominate the sum via
    self-match, drowning out the geometric-shift signal from the fainter
    star field. Clipping to a few sigma flattens the bright peaks so the
    correlation is driven by the many fainter sources whose positions
    actually shift between exposures.
    """
    arr = np.array(img, dtype=np.float32)
    finite = np.isfinite(arr)
    if finite.any():
        _, med, std = sigma_clipped_stats(arr[finite])
    else:
        med, std = 0.0, 1.0
    std = max(std, 1e-6)
    out = np.where(finite, (arr - med) / std, 0.0)
    if saturate_sigma:
        out = np.clip(out, -saturate_sigma, saturate_sigma)
    return out.astype(np.float32)


SEARCH_RADIUS_PX = 10


def _bounded_shift(ref_full, mov_full, search_radius=SEARCH_RADIUS_PX):
    """Bounded FFT cross-correlation. Returns (dy, dx, peak)."""
    ref = _clean_for_xcorr(ref_full)
    mov = _clean_for_xcorr(mov_full)
    corr = fftconvolve(ref, mov[::-1, ::-1], mode='same')
    cy, cx = corr.shape[0] // 2, corr.shape[1] // 2
    y0, y1 = cy - search_radius, cy + search_radius + 1
    x0, x1 = cx - search_radius, cx + search_radius + 1
    window = corr[y0:y1, x0:x1]
    py, px = np.unravel_index(np.argmax(window), window.shape)
    dy = (py + y0) - cy
    dx = (px + x0) - cx
    return float(dy), float(dx), float(window.max())


def align_to_ref(raw: np.ndarray, ref_aligned: np.ndarray, *,
                 label: str = ''):
    """Shift `raw` to match `ref_aligned` using bounded FFT correlation."""
    finite_in = np.isfinite(raw)
    dy, dx, peak = _bounded_shift(ref_aligned, raw)
    if label:
        print(f'[rgb] {label} shift (dy, dx) = ({dy:+.1f}, {dx:+.1f}) px  '
              f'peak={peak:.3g}', file=sys.stderr)
    clean = np.where(finite_in, raw, 0.0)
    shifted = ndi_shift(clean, shift=(dy, dx), order=3,
                        mode='constant', cval=np.nan)
    finite_shifted = ndi_shift(
        finite_in.astype(np.float32), shift=(dy, dx), order=0,
        mode='constant', cval=0.0,
    ) > 0.5
    shifted[~finite_shifted] = np.nan
    return shifted.astype(np.float32)


# Per-channel asinh stretch: limits = [median - LOW_SIGMA*rms,
# median + GAIN_SIGMA[channel]*rms]. Red (F184) is pushed harder to make up
# for its lower throughput so the composite doesn't go blue-dominated.
# Shared by the DS9 pushes and the PNG renders in both modes. --gray uses
# the green gain.
GAIN_SIGMA = {'blue': 30.0, 'green': 25.0, 'red': 20.0, 'gray': 25.0}
LOW_SIGMA = 1.0
# Hand-set limits from --blue/--green/--red-limits: {channel: (lo, hi)} in
# the image units (MJy/sr), None on a side keeps the automatic value. Set
# by main(); RGB channels only (--gray has its own flags).
CHANNEL_LIMITS: dict = {}
# roman_clean.Cleaner for --clean, set in main().
CLEANER = None


def _channel_limits(channel: str, med, std, *,
                    tag: str = '') -> tuple[float, float]:
    """(lo, hi) for one channel from its sky stats: [med - LOW_SIGMA*std,
    med + GAIN_SIGMA[channel]*std], with either side replaced by
    CHANNEL_LIMITS[channel] when set. Logs the numbers so DS9 and PNG runs
    are comparable and the automatic limits can be read off for a rerun."""
    lo = float(med - LOW_SIGMA * std)
    hi = float(med + GAIN_SIGMA[channel] * std)
    msg = (f'[rgb] {tag}{channel}: bkg={med:.4g}  rms={std:.4g}  '
           f'limits=[{lo:.4g}, {hi:.4g}]')
    user_lo, user_hi = CHANNEL_LIMITS.get(channel, (None, None))
    if user_lo is not None or user_hi is not None:
        lo = lo if user_lo is None else float(user_lo)
        hi = hi if user_hi is None else float(user_hi)
        msg += f' -> [{lo:.4g}, {hi:.4g}] (--{channel}-limits)'
    print(msg + '  asinh', file=sys.stderr)
    if not hi > lo:  # one side set by hand, past the automatic other side
        raise SystemExit(f'[roman_color] --{channel}-limits: low limit '
                         f'{lo:.4g} is not below the high limit {hi:.4g}; '
                         'give both (after a MAST run, --from-cache '
                         'reuses the aligned FITS)')
    return lo, hi


def _sca_limits(arr, channel: str, *, tag: str = '') -> tuple[float, float]:
    """(lo, hi) asinh limits for one channel of one SCA from sigma-clipped
    stats of its finite pixels (`_channel_limits`)."""
    finite = np.isfinite(arr)
    if finite.any():
        _, med, std = sigma_clipped_stats(arr[finite])
    else:
        med, std = 0.0, 1.0
    return _channel_limits(channel, med, std, tag=tag)


def _run_ds9(layers, blue):
    """Push the three aligned layers into DS9 as an RGB frame."""
    d = _connect_ds9()
    d.set('frame delete all')
    d.set('frame new rgb')
    for channel in ('red', 'green', 'blue'):
        lyr = layers[channel]
        d.set(f'rgb channel {channel}')
        d.set('fits', _fits_bytes(lyr['aligned'], blue['hdr']))
        lo, hi = _sca_limits(lyr['aligned'], channel, tag='ds9 ')
        d.set(f'scale limits {lo} {hi}')
        d.set('scale asinh')
    d.set('rgb channel red')
    d.set('wcs align no')  # image-aligned display; WCS not yet trustworthy
    d.set('zoom to fit')


def _block_mean(arr, d):
    """Block-average a 2-D array by an integer factor `d` (1 = unchanged).

    Trailing rows/columns that don't fill a whole block are dropped.
    All-NaN blocks (DQ holes, off-footprint WCS padding) stay NaN.
    """
    if d <= 1:
        return arr
    h, w = (arr.shape[0] // d) * d, (arr.shape[1] // d) * d
    blocks = arr[:h, :w].reshape(h // d, d, w // d, d)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        return np.nanmean(blocks, axis=(1, 3))


def _write_rgb_png(rgb, png_path: str):
    """Write an (H, W, 3) RGB array to PNG, one array pixel per PNG pixel.

    `rgb` is uint8, or float in [0, 1]. No matplotlib figure is involved,
    so there is no DPI/figsize resampling: the PNG is exactly H x W. The
    PNG is encoded in memory and written with one open/write/close, which
    keeps it safe on the Mountpoint-S3 mounts (see roman_fits._write_hdulist).
    """
    from PIL import Image
    if rgb.dtype != np.uint8:
        rgb = (255 * np.clip(rgb, 0.0, 1.0) + 0.5).astype(np.uint8)
    _write_pil_png(Image.fromarray(np.ascontiguousarray(rgb), mode='RGB'),
                   png_path)


def _write_pil_png(im, png_path: str):
    """Encode a PIL image to PNG in memory, then one open/write/close."""
    buf = io.BytesIO()
    im.save(buf, 'PNG')
    with open(png_path, 'wb') as f:
        f.write(buf.getvalue())
    print(f'[rgb] wrote PNG {png_path} ({im.width}x{im.height} px, '
          f'{buf.tell() / 1e6:.0f} MB)', file=sys.stderr)


def _png_limits(layers) -> dict:
    """{channel: (lo, hi)} for the single-SCA PNG, from `_sca_limits`."""
    return {channel: _sca_limits(layers[channel]['aligned'], channel,
                                 tag='png ')
            for channel in ('red', 'green', 'blue')}


def _sca_png(layers, limits, png_path: str, *, png_bin: int = 1,
             title=None):
    """Render the three aligned single-SCA layers to an RGB PNG.

    Same per-channel asinh limits as the DS9 push (`_sca_limits`, passed
    in as `limits`), array row 0 at the bottom like DS9's default display
    and the mosaic PNGs. Written pixel-exact: `png_bin`=1 gives the full
    4088 x 4088 SCA, larger values block-average by that factor before the
    stretch. With `title`, a band above the SCA holds it (as --gray).
    Needs only `layers[channel]['aligned']`, so it works for both the
    streamed and the --from-cache layer dicts.
    """
    rgb = None
    for idx, channel in enumerate(('red', 'green', 'blue')):
        lo, hi = limits[channel]
        tile = _block_mean(layers[channel]['aligned'], png_bin)
        if rgb is None:
            rgb = np.zeros(tile.shape + (3,), dtype=np.uint8)
        rgb[:, :, idx] = 255 * _asinh_scale(tile, lo, hi) + 0.5
    if not title:
        _write_rgb_png(np.flipud(rgb), png_path)
        return
    im, _, _ = _with_title_band(np.flipud(rgb), title, 0.022 * rgb.shape[1],
                                bg=(0, 0, 0), fill=(255, 255, 255))
    _write_pil_png(im, png_path)


def _push_ds9(push, *args, file_outputs: bool, **kwargs) -> bool:
    """Run a DS9 push (`_run_ds9` / `_run_ds9_mosaic`).

    A missing pyds9, no running DS9, or no display all surface here as an
    exception. When the user asked for file products (--save-png /
    --save-fits) those are already on disk by the time we get here, so
    the run is a success from the file point of view: log a WARNING and
    return False. With no file outputs requested the exception propagates,
    because the user asked for DS9 and got nothing.
    """
    try:
        push(*args, **kwargs)
    except Exception as e:  # pyds9 raises assorted types on XPA failure
        if not file_outputs:
            raise
        print(f'[rgb] WARNING: DS9 push failed ({type(e).__name__}: {e}); '
              'file outputs were written, continuing.', file=sys.stderr)
        return False
    return True


ALL_SCAS = list(range(1, 19))


def _stretch_per_channel(all_arrays_by_channel):
    """Compute one (lo, hi) per channel from pooled sigma-clipped stats.

    all_arrays_by_channel : {channel: [aligned_ndarray, ...]}
        Concatenated across SCAs, so the mosaic gets a uniform stretch.
        Uses the module-level GAIN_SIGMA / LOW_SIGMA and CHANNEL_LIMITS
        (`_channel_limits`).
    """
    limits = {}
    for channel, arrays in all_arrays_by_channel.items():
        # Sample from every SCA — full stack would be huge. Use every 8th px.
        samples = []
        for arr in arrays:
            f = np.isfinite(arr)
            if f.any():
                samples.append(arr[f][::8])
        if samples:
            pool = np.concatenate(samples)
            _, med, std = sigma_clipped_stats(pool)
        else:
            med, std = 0.0, 1.0
        limits[channel] = _channel_limits(channel, med, std, tag='mosaic ')
    return limits


def _sca_sky(arr) -> float | None:
    """Sigma-clipped median of every 13th finite pixel of one SCA (as
    roman-mosaic's per-SCA sky); None when too few pixels are left."""
    vals = arr.ravel()[::13]
    vals = vals[np.isfinite(vals)]
    if vals.size < 100:
        return None
    _, med, _ = sigma_clipped_stats(vals, sigma=3.0, maxiters=5)
    return float(med) if np.isfinite(med) else None


def _match_sca_skies(arrays, *, tag='sky'):
    """`--sky match`, in place: add one offset per SCA so its sky
    (`_sca_sky`) lands on the median of the SCA skies, as roman-mosaic
    --sky match. An offset, not a scale, so sources keep their MJy/sr above
    the sky.

    arrays : {sca: float32 ndarray}, changed in place.

    Returns (common level, {sca: offset added}), or (None, {}) with fewer
    than two SCAs: one SCA has nothing to be matched to."""
    if len(arrays) < 2:
        return None, {}
    skies = {s: b for s, b in ((s, _sca_sky(a)) for s, a in arrays.items())
             if b is not None}
    if len(skies) < 2:
        return None, {}
    target = float(np.median(list(skies.values())))
    offsets = {s: target - b for s, b in skies.items()}
    for s, off in offsets.items():
        if arrays[s].flags.writeable:
            arrays[s] += np.float32(off)
        else:  # e.g. a read-only view of a closed datamodel
            arrays[s] = arrays[s] + np.float32(off)
    lo, hi = min(offsets.values()), max(offsets.values())
    print(f'[rgb] {tag}: moved {len(offsets)}/{len(arrays)} SCA skies to '
          f'{target:.4g} (offsets {lo:+.3g} .. {hi:+.3g})', file=sys.stderr)
    return target, offsets


def _match_channel_skies(sca_layers, sky):
    """`_match_sca_skies` for each RGB channel of `sca_layers` ({sca:
    {channel: array}}) when `sky` is 'match'. Returns {channel: common
    level} for the channels that were matched (empty for 'keep')."""
    if sky != 'match':
        return {}
    levels = {}
    for ch in ('blue', 'green', 'red'):
        arrays = {s: lyr[ch] for s, lyr in sca_layers.items() if ch in lyr}
        level, _ = _match_sca_skies(arrays, tag=f'sky match {ch}')
        if level is not None:
            levels[ch] = level
    return levels


def _build_channel_mef(sca_layers, ref_hdrs, channel: str,
                       out_path: str | None = None) -> bytes:
    """Build a multi-extension FITS (one ImageHDU per SCA) for one RGB channel.

    Every SCA extension carries its own SIP WCS in the header, so DS9's
    `fits mosaicimage wcs` command stitches them into a single WCS-aligned
    view. Returns the serialized MEF as bytes; also writes to disk if
    `out_path` is provided.
    """
    hdul = fits.HDUList([fits.PrimaryHDU()])
    for sca in sorted(sca_layers):
        arr = sca_layers[sca].get(channel)
        if arr is None:
            continue
        hdr = ref_hdrs[sca].copy()
        hdr['EXTNAME'] = f'SCA{sca:02d}'
        hdr['SCANUM'] = (sca, 'SCA number (1-18)')
        hdr['CHANNEL'] = (channel, 'RGB channel')
        hdul.append(fits.ImageHDU(data=arr.astype(np.float32),
                                  header=hdr, name=f'SCA{sca:02d}'))
    # Serialize once in memory; when we have a target path push the bytes out
    # as a single sequential write (the "Bad file descriptor" seen on the RES
    # S3 mounts comes from astropy's on-disk writeto dup()/close()-ing the fd
    # mid-file, which completes the Mountpoint-S3 upload early — see
    # roman_fits._write_hdulist). The same bytes feed the DS9 pipe.
    if out_path is not None:
        _write_hdulist(hdul, out_path, overwrite=True)
        with open(out_path, 'rb') as f:
            data = f.read()
        print(f'[rgb] wrote {out_path} ({len(data)/1e6:.0f} MB, '
              f'{len(hdul)-1} SCAs)', file=sys.stderr)
    else:
        data = _hdulist_bytes(hdul)
    return data


GRAY_STRETCH = 'asinh'  # module-level knob: 'asinh' | 'sqrt' | 'log' | ...
MIDTONE = 0.1  # 'midtone' stretch: the input level that maps to 0.5


def _mtf(m, x):
    """Midtones transfer function (PixInsight's MTF): 0 -> 0, m -> 0.5,
    1 -> 1. Its inverse is _mtf(1 - m, y)."""
    return (m - 1.0) * x / ((2.0 * m - 1.0) * x - m)


def _asinh_scale(arr, lo, hi, stretch=None):
    """Normalize `arr` to [0, 1], then apply `stretch`. Defaults to the
    module-level GRAY_STRETCH (set by --gray-stretch): 'asinh' (DS9-like,
    Q=10), 'sqrt' (gamma=0.5), 'log' (log10(1+9x); most aggressive at
    the low end), 'midtone' (MTF with MIDTONE -> 0.5) or 'linear'."""
    x = (arr - lo) / max(hi - lo, 1e-12)
    x = np.clip(np.nan_to_num(x, nan=0.0), 0.0, 1.0)
    s = stretch or GRAY_STRETCH
    if s == 'sqrt':
        return np.sqrt(x)
    if s == 'log':
        return np.log10(1.0 + 9.0 * x)  # maps [0,1] -> [0,1]
    if s == 'midtone':
        return _mtf(MIDTONE, x)
    if s == 'linear':
        return x
    return np.arcsinh(10.0 * x) / np.arcsinh(10.0)


def _focal_plane_canvas(decimate: int, pad_mm: float = 0.0):
    """Pixel geometry of the fixed WFI focal-plane canvas.

    Returns a namespace with `width`, `height`, `half` (SCA half-width,
    mm), `mm_per_px`, the padded mm bounds and `px(x_mm, y_mm)` → (col,
    row). Column grows toward -X (East-left, as in roman_phot's mosaics),
    row grows toward -Y.
    """
    from roman_phot import (_WFI_SCA_LAYOUT, _ROMAN_SCA_FULL_SIZE,
                            _ROMAN_PIXEL_SCALE_MM)

    mm_per_px = _ROMAN_PIXEL_SCALE_MM * decimate        # canvas pixel pitch
    half = _ROMAN_SCA_FULL_SIZE * _ROMAN_PIXEL_SCALE_MM / 2  # 20.48 mm
    xs = [cx for cx, _, _ in _WFI_SCA_LAYOUT.values()]
    ys = [cy for _, cy, _ in _WFI_SCA_LAYOUT.values()]
    x_hi, y_hi = max(xs) + half + pad_mm, max(ys) + half + pad_mm
    x_lo, y_lo = min(xs) - half - pad_mm, min(ys) - half - pad_mm

    def px(x_mm, y_mm):
        return (int(round((x_hi - x_mm) / mm_per_px)),
                int(round((y_hi - y_mm) / mm_per_px)))

    return SimpleNamespace(
        width=int(np.ceil((x_hi - x_lo) / mm_per_px)),
        height=int(np.ceil((y_hi - y_lo) / mm_per_px)),
        half=half, mm_per_px=mm_per_px,
        x_lo=x_lo, x_hi=x_hi, y_lo=y_lo, y_hi=y_hi, px=px,
    )


def _focal_plane_png(sca_layers, limits, png_path, *, decimate=4,
                     title=None):
    """Render the RGB mosaic in the fixed WFI focal-plane layout (no WCS).

    Each SCA is block-averaged by `decimate`, stretched with the shared
    per-channel asinh limits, and dropped onto a black canvas at its
    focal-plane position from `roman_phot._WFI_SCA_LAYOUT`. Nothing is
    reprojected: the canvas is the physical detector footprint (~266 x
    165 mm), so the frame has no blank corners from the roll angle, is the
    same orientation every time (+X focal-plane to the left, +Y up, same
    convention as roman_phot's mosaics), and peak memory is one decimated
    tile rather than three full-focal-plane arrays. With `title`, the
    canvas gets --gray's 5 mm pad and the title sits in the same top-centre
    gap.
    """
    from roman_phot import _WFI_SCA_LAYOUT

    g = _focal_plane_canvas(decimate, pad_mm=_FP_PAD_MM if title else 0.0)
    width, height = g.width, g.height
    canvas = np.zeros((height, width, 3), dtype=np.uint8)

    n_tiles = 0
    for sca in sorted(sca_layers):
        cx, cy, _ = _WFI_SCA_LAYOUT[sca]
        # Canvas column grows toward -X (East-left), row grows toward -Y.
        # Raw array row 0 lands at the bottom of the tile: the same flipud
        # the WCS path applies to the whole mosaic.
        col0, row0 = g.px(cx + g.half, cy + g.half)
        for idx, channel in enumerate(('red', 'green', 'blue')):
            arr = sca_layers[sca].get(channel)
            if arr is None:
                continue
            lo, hi = limits[channel]
            tile = np.flipud(_asinh_scale(_block_mean(arr, decimate), lo, hi))
            h, w = tile.shape
            r1, c1 = min(row0 + h, height), min(col0 + w, width)
            canvas[row0:r1, col0:c1, idx] = (
                255 * tile[:r1 - row0, :c1 - col0] + 0.5).astype(np.uint8)
        n_tiles += 1

    print(f'[rgb] focal-plane layout: {n_tiles} SCAs, decimate={decimate}',
          file=sys.stderr)
    if not title:
        _write_rgb_png(canvas, png_path)
        return
    from PIL import Image, ImageDraw
    im = Image.fromarray(canvas, mode='RGB')
    del canvas
    _draw_gap_title(ImageDraw.Draw(im), g, title, _TITLE_FRAC * g.width,
                    fill=(255, 255, 255))
    _paste_fp_logo(im, g, fill=(255, 255, 255))
    _write_pil_png(im, png_path)


def _stitch_channels(sca_layers, limits, ref_hdrs, *, fits_dir=None,
                     png_path=None, channel_meta=None, png_wcs=False,
                     png_bin=4, title=None, fits_layout='split',
                     sky_levels=None):
    """Stitch each channel's per-SCA aligned arrays into one focal-plane image.

    All three channels land on the same celestial grid (derived from blue's
    per-SCA WCS headers). Per channel, optionally:
      - write the stitched image as plain float32 FITS to
        `fits_dir/stitched_{channel}.fits` (uncompressed — the DS9 MEFs
        written by _run_ds9_mosaic are per-SCA tiles, not a single image);
      - fold it into an RGB PNG (same asinh + per-channel limits as the DS9
        push) saved to `png_path` via matplotlib, no DS9 needed. Only when
        `png_wcs` is set; the default PNG is the fixed focal-plane layout
        from `_focal_plane_png`, which needs no reprojection.

    Either PNG is written pixel-exact after block-averaging by `png_bin`
    (1 = native resolution). `title` goes in the focal-plane gap, or in a
    band above the WCS-grid PNG.

    Channels are processed one at a time and dropped before the next so
    only one ~0.8 GB full-focal-plane array is resident.

    `fits_layout` picks the FITS files: 'split' (one stitched_{channel}.fits
    each), 'mef' (one stitched_rgb.fits with RED, GREEN and BLUE image
    extensions on the shared WCS, which image viewers can show as an RGB
    composite), or 'both'.

    `sky_levels` ({channel: level}, from `_match_channel_skies`) marks the
    FITS of channels whose SCA skies were moved to one level, with
    roman-mosaic's MOSSKY / SKYLEVEL keywords.
    """
    if png_path is not None and not png_wcs:
        # Default PNG: fixed focal-plane tiling. Cheap, and no blank corners
        # from putting a rolled focal plane on a north-up sky grid.
        _focal_plane_png(sca_layers, limits, png_path, decimate=png_bin,
                         title=title)
        png_path = None
    if fits_dir is None and png_path is None:
        return

    def _tiles(channel):
        return [(sca_layers[sca][channel], ref_hdrs[sca])
                for sca in sorted(sca_layers)
                if channel in sca_layers[sca]]

    # Common grid from blue's tiles; green/red are pixel-aligned to blue
    # so they share its WCS.
    common_wcs = common_shape = None
    rgb = None
    mef = None
    for idx, channel in enumerate(('red', 'green', 'blue')):
        tiles = _tiles(channel)
        if not tiles:
            print(f'[rgb] stitch: no {channel} tiles; skipping',
                  file=sys.stderr)
            continue
        if common_wcs is None:
            common_wcs, common_shape = mosaic_grid(_tiles('blue') or tiles)
        print(f'[rgb] stitching {channel} ({len(tiles)} SCAs)',
              file=sys.stderr)
        mosaic, _, _, _ = stitch_mosaic(
            tiles, common_wcs=common_wcs, shape_out=common_shape,
        )

        if fits_dir is not None:
            extra = {
                'CHANNEL': (channel, 'RGB channel'),
                'NTILES': (len(tiles), 'Number of SCA tiles stitched'),
                'COMBINE': ('mean', 'reproject_and_coadd combine_function'),
            }
            if channel in (sky_levels or {}):
                extra['MOSSKY'] = ('match', "per-SCA sky set to SKYLEVEL")
                extra['SKYLEVEL'] = (round(sky_levels[channel], 6),
                                     'Common sky level (data units)')
            meta = (channel_meta or {}).get(channel)
            if meta:
                extra['FILTER'] = (meta['filter'], 'Optical element / filter')
                extra['VISITID'] = (meta['visit_id'], 'Roman visit ID')
                extra['EXPNUM'] = (meta['exp'], 'Exposure number within visit')
                extra['OBSNUM'] = (meta['obs'], 'Observation number')
            if fits_layout in ('split', 'both'):
                write_mosaic_fits(
                    os.path.join(fits_dir, f'stitched_{channel}.fits'),
                    mosaic, common_wcs, extra=extra,
                )
            if fits_layout in ('mef', 'both'):
                if mef is None:
                    primary = {'ORIGIN': ('roman-mast-tools', 'roman-color stitched RGB mosaic')}
                    if meta:
                        primary['VISITID'] = (meta['visit_id'], 'Roman visit ID')
                    mef = SequentialFitsWriter(os.path.join(fits_dir, 'stitched_rgb.fits'), primary)
                hdr = common_wcs.to_header()
                hdr['EXTNAME'] = (channel.upper(), 'RGB channel')
                for key, val in extra.items():
                    hdr[key] = val
                mef.add_image(mosaic, hdr)

        if png_path is not None:
            binned = _block_mean(mosaic, png_bin)
            if rgb is None:
                rgb = np.zeros(binned.shape + (3,), dtype=np.uint8)
            lo, hi = limits[channel]
            rgb[:, :, idx] = 255 * _asinh_scale(binned, lo, hi) + 0.5
            del binned
        del mosaic

    if mef is not None:
        mef.close()
        size_mb = os.path.getsize(mef.path) / 1e6
        print(f'[rgb] wrote {mef.path} ({common_shape[0]}x{common_shape[1]} x3, {size_mb:.0f} MB)',
              file=sys.stderr)

    if png_path is not None and rgb is not None:
        # Astropy WCS puts DEC increasing in array Y; flip vertically so
        # the PNG is north-up like DS9's default.
        print(f'[rgb] WCS grid PNG, bin={png_bin}', file=sys.stderr)
        if not title:
            _write_rgb_png(np.flipud(rgb), png_path)
            return
        im, _, _ = _with_title_band(np.flipud(rgb), title,
                                    _TITLE_FRAC * rgb.shape[1],
                                    bg=(0, 0, 0), fill=(255, 255, 255))
        del rgb
        _write_pil_png(im, png_path)


def _run_ds9_mosaic(sca_layers, limits, ref_hdrs, out_dir=None):
    """Push a single WCS-stitched RGB mosaic into DS9.

    Builds three MEFs (one per channel, each holding all 18 SCAs as
    extensions with SIP WCS headers) and pipes each into DS9's
    `fits mosaicimage wcs` command on the matching rgb channel of one
    RGB frame. Every channel of the frame becomes a full-focal-plane
    mosaic, and DS9 combines the three into a single color view.

    Optionally also writes the three MEFs to `out_dir/mosaic_{rgb}.fits`
    so downstream tools can inspect them.
    """
    d = _connect_ds9()
    d.set('frame delete all')
    d.set('frame new rgb')

    for channel in ('red', 'green', 'blue'):
        out_path = (os.path.join(out_dir, f'mosaic_{channel}.fits')
                    if out_dir else None)
        mef = _build_channel_mef(sca_layers, ref_hdrs, channel,
                                 out_path=out_path)
        print(f'[rgb] piping {channel} mosaic ({len(mef)/1e6:.0f} MB) into DS9',
              file=sys.stderr)
        d.set(f'rgb channel {channel}')
        d.set('fits mosaicimage wcs', mef)
        lo, hi = limits[channel]
        d.set(f'scale limits {lo} {hi}')
        d.set('scale asinh')

    d.set('rgb channel red')
    # Default alignment: image coords, not WCS. Roman commissioning WCS
    # isn't calibrated yet, so image-aligned display matches the raw pixel
    # frames we already aligned by FFT.
    d.set('wcs align no')
    d.set('zoom to fit')


def run_mosaic(specs, out_dir, *, workers=8, from_cache=False,
               save_png=None, save_fits=False, no_ds9=False, png_wcs=False,
               png_bin=4, png_dir=None, fits_layout='split', sky='keep'):
    """Stream all 18 SCAs for each of the three channels, align per-SCA
    (blue as pivot), then: write per-SCA aligned FITS, optionally stitch
    each channel into one full-focal-plane image (`save_fits` → plain FITS,
    `save_png` → RGB PNG in the fixed focal-plane layout, or on the common
    WCS grid when `png_wcs`; block-averaged by `png_bin`), and push one WCS-stitched RGB frame into DS9
    unless `no_ds9`. File products are written before the DS9 push, and a
    DS9 failure after them is a warning, not an error.

    `save_png` is a path (relative ones go under `png_dir`, default
    `out_dir`) or `_AUTO_PNG` for `_rgb_png_name` of the channels' exposures
    (or cached FITS) in `png_dir`.

    `sky='match'` moves each SCA's sky to the median of the 18, per channel
    (`_match_channel_skies`), after the aligned per-SCA FITS are written, so
    the cache stays as calibrated and --from-cache can match again."""
    import glob as _glob

    if from_cache:
        # Load 18×3 aligned FITS from disk.
        sca_layers = {}
        ref_hdrs = {}
        pool = {'red': [], 'green': [], 'blue': []}
        cached = {}  # channel -> one of its cached FITS, for the title
        for sca in ALL_SCAS:
            layers_sca = {}
            hdr_ref = None
            for channel in ('red', 'green', 'blue'):
                pattern = os.path.join(
                    out_dir, f'{channel}_*_sca{sca:02d}.fits',
                )
                matches = sorted(_glob.glob(pattern))
                if not matches:
                    print(f'[rgb] mosaic --from-cache: no {channel} FITS for '
                          f'SCA {sca:02d}', file=sys.stderr)
                    continue
                cached.setdefault(channel, matches[0])
                with fits.open(matches[0]) as hdul:
                    layers_sca[channel] = np.asarray(hdul[0].data,
                                                     dtype=np.float32)
                    hdr = hdul[0].header
                if channel == 'blue':
                    hdr_ref = hdr
                pool[channel].append(layers_sca[channel])
            if layers_sca:
                sca_layers[sca] = layers_sca
                if hdr_ref is not None:
                    ref_hdrs[sca] = hdr_ref
        if not sca_layers:
            raise FileNotFoundError(
                f'--from-cache --mosaic: no aligned FITS found in {out_dir}'
            )
        sky_levels = _match_channel_skies(sca_layers, sky)
        limits = _stretch_per_channel(pool)
        save_png = _resolve_png_path(save_png, png_dir or out_dir,
                                     _rgb_png_name(cached, specs=specs))
        _stitch_channels(sca_layers, limits, ref_hdrs,
                         fits_dir=out_dir if save_fits else None,
                         png_path=save_png, png_wcs=png_wcs,
                         png_bin=png_bin,
                         title=save_png and _rgb_title(
                             cached, limits, sky_matched=bool(sky_levels)),
                         fits_layout=fits_layout, sky_levels=sky_levels)
        if not no_ds9:
            _push_ds9(_run_ds9_mosaic, sca_layers, limits, ref_hdrs,
                      out_dir=out_dir,
                      file_outputs=bool(save_png or save_fits))
        print(f'[rgb] done (mosaic cache).', file=sys.stderr)
        return

    # Stream: one call per filter, each pulling all 18 SCAs in parallel.
    channel_data = {}
    channel_meta = {}
    for channel, spec in specs.items():
        print(f'[rgb] mosaic: streaming {channel} '
              f'(18 SCAs, {workers} workers)', file=sys.stderr)
        per_sca, meta = fetch_exposure(spec, ALL_SCAS, max_workers=workers)
        channel_data[channel] = per_sca
        channel_meta[channel] = meta

    # Per-SCA alignment (blue is pivot). Parallelized: each SCA's
    # (green→blue, red→blue) alignment is independent, and scipy's FFT
    # releases the GIL during the transform, so threads work here without
    # the pickling overhead of a ProcessPoolExecutor.
    from concurrent.futures import ThreadPoolExecutor, as_completed

    def _align_one_sca(sca):
        blue = channel_data['blue'].get(sca)
        if blue is None:
            return sca, None, None
        blue_arr = blue['data'].astype(np.float32)
        out = {'blue': blue_arr}
        for channel in ('green', 'red'):
            src = channel_data[channel].get(sca)
            if src is None:
                continue
            out[channel] = align_to_ref(src['data'], blue_arr,
                                        label=f'SCA{sca:02d} {channel}')
        return sca, out, blue['hdr']

    sca_layers = {}
    ref_hdrs = {}
    pool = {'red': [], 'green': [], 'blue': []}

    align_workers = min(workers, len(ALL_SCAS))
    print(f'[rgb] mosaic: aligning 18 SCAs in parallel '
          f'(workers={align_workers})', file=sys.stderr)
    with ThreadPoolExecutor(max_workers=align_workers) as ex:
        futures = [ex.submit(_align_one_sca, sca) for sca in ALL_SCAS]
        for fut in as_completed(futures):
            sca, layers_sca, hdr = fut.result()
            if layers_sca is None:
                print(f'[rgb] mosaic: SCA {sca:02d} missing in blue; skipping',
                      file=sys.stderr)
                continue
            sca_layers[sca] = layers_sca
            ref_hdrs[sca] = hdr
            for channel, arr in layers_sca.items():
                pool[channel].append(arr)

    # Write aligned FITS to disk (serial — I/O bound and cheap next to align).
    for sca in sorted(sca_layers):
        layers_sca = sca_layers[sca]
        hdr = ref_hdrs[sca]
        for channel, arr in layers_sca.items():
            name = cache_name(channel, {
                'obs': channel_meta[channel]['obs'],
                'exp': channel_meta[channel]['exp'],
                'filter': channel_meta[channel]['filter'],
            }, sca)
            write_fits(os.path.join(out_dir, name), arr, hdr)

    # After the cache is written: the per-SCA FITS stay as calibrated.
    sky_levels = _match_channel_skies(sca_layers, sky)
    # One stretch shared across all SCAs so the mosaic looks uniform.
    limits = _stretch_per_channel(pool)
    sources = {ch: m['exps'] for ch, m in channel_meta.items()}
    save_png = _resolve_png_path(save_png, png_dir or out_dir,
                                 _rgb_png_name(sources))
    title = save_png and _rgb_title(sources, limits,
                                    sky_matched=bool(sky_levels))
    _stitch_channels(sca_layers, limits, ref_hdrs,
                     fits_dir=out_dir if save_fits else None,
                     png_path=save_png, channel_meta=channel_meta,
                     png_wcs=png_wcs, png_bin=png_bin, title=title,
                     fits_layout=fits_layout, sky_levels=sky_levels)
    if not no_ds9:
        _push_ds9(_run_ds9_mosaic, sca_layers, limits, ref_hdrs,
                  out_dir=out_dir, file_outputs=bool(save_png or save_fits))
    print(f'[rgb] mosaic done. FITS in {out_dir}', file=sys.stderr)


# --gray PNG styling, matched to roman_phot.make_image_mosaic_png.
_GRAY_BG = 26            # '#1a1a1a' frame background
_GRAY_EDGE = 85          # '#555555' SCA outline (with data)
_GRAY_EDGE_EMPTY = 51    # '#333333' SCA outline (no data)
_GRAY_LABEL = 136        # '#888888' SCA label (with data)
_GRAY_LABEL_EMPTY = 85   # '#555555' SCA label (no data)
_FP_PAD_MM = 5.0         # frame padding around the focal plane, mm
# roman-phot's title is 12 pt on a 14 in figure, i.e. ~1.3 % of the width
# of the focal-plane frame; SCA labels are 7 pt, the watermark 5 pt.
_TITLE_FRAC = 0.013


def _pil_font(size, *, mono=False):
    """TrueType font at `size` px: roman-phot's serif stack (Times, then the
    DejaVu Serif matplotlib ships), or DejaVu Sans Mono for the watermark."""
    from matplotlib import font_manager
    from PIL import ImageFont
    family = (['DejaVu Sans Mono'] if mono
              else ['Times New Roman', 'Times', 'DejaVu Serif'])
    path = font_manager.findfont(font_manager.FontProperties(family=family))
    return ImageFont.truetype(path, max(int(round(size)), 1))


def _fit_text(draw, text, size, max_w, max_h=None):
    """Font no larger than `size` px so multiline `text` fits max_w x max_h.
    Returns (font, line_spacing_px)."""
    font = _pil_font(size)
    l, t, r, b = draw.multiline_textbbox((0, 0), text, font=font,
                                         spacing=0.25 * size)
    scale = min(1.0, max_w / max(r - l, 1),
                (max_h / max(b - t, 1)) if max_h else 1.0)
    if scale < 1.0:
        size *= scale
        font = _pil_font(size)
    return font, 0.25 * size


def _draw_colorbar(im, draw, lo, hi, unit, *, x0, y0, width, fs,
                   stretch=None):
    """Horizontal asinh colorbar at (x0, y0): gray ramp linear in data value,
    tick labels and `unit` underneath, `fs` = label font size in px.
    `stretch` as `_asinh_scale` (default GRAY_STRETCH)."""
    from PIL import Image, ImageDraw as _ImageDraw
    from matplotlib.ticker import MaxNLocator
    width = int(width)
    bar_h = max(int(0.6 * fs), 2)
    ramp = (255 * _asinh_scale(np.linspace(lo, hi, width), lo, hi, stretch)
            + 0.5).astype(np.uint8)
    im.paste(Image.fromarray(np.ascontiguousarray(
        np.broadcast_to(ramp, (bar_h, width))), mode='L'), (int(x0), int(y0)))
    lw = max(int(fs / 40), 1)
    draw.rectangle([x0 - lw, y0 - lw, x0 + width - 1 + lw, y0 + bar_h - 1 + lw],
                   outline=_GRAY_EDGE, width=lw)
    font = _pil_font(fs)
    # Ticks equispaced along the ramp (5 stops in stretched space). Invert
    # the active stretch to get the data value at each stop, then label.
    s = stretch or GRAY_STRETCH
    ys = np.linspace(0.0, 1.0, 5)
    if s == 'sqrt':
        xs = ys ** 2
    elif s == 'log':
        xs = (10.0 ** ys - 1.0) / 9.0
    elif s == 'midtone':
        xs = _mtf(1.0 - MIDTONE, ys)
    elif s == 'linear':
        xs = ys
    else:
        xs = np.sinh(ys * np.arcsinh(10.0)) / 10.0
    # Rotated (45 deg) tick labels: render each to its own image, rotate,
    # paste with the top-centre of the rotated stamp under the tick. This
    # avoids overlap when labels are wide relative to the bar.
    max_label_h = 0
    for y_frac, x_frac in zip(ys, xs):
        t = lo + x_frac * (hi - lo)
        x = x0 + y_frac * (width - 1)
        draw.line([x, y0 + bar_h, x, y0 + bar_h + 0.3 * fs], fill=255,
                  width=lw)
        label = f'{t + 0.0:.3g}'
        _, tt, tw, tb = font.getbbox(label)
        lw_px = max(int(tw) + 2, 1)
        lh_px = max(int(tb - tt) + 2, 1)
        stamp = Image.new('L', (lw_px, lh_px), 0)
        sd = _ImageDraw.Draw(stamp)
        sd.text((0, -tt), label, fill=255, font=font)
        rot = stamp.rotate(45, resample=Image.BILINEAR, expand=True)
        rw, rh = rot.size
        # PIL's rotate() is CCW; with expand=True the rotated stamp's
        # bbox has the original top-right of the text near its top edge.
        # Placing the stamp's top-right just under the tick makes the
        # label read down-and-left from the tick (right-justified against
        # the tick, tilting away below the bar).
        px = int(round(x - rw + 0.35 * fs))
        py = int(round(y0 + bar_h + 0.2 * fs))
        im.paste(rot, (px, py), rot)
        max_label_h = max(max_label_h, rh)
    unit_y = y0 + bar_h + 0.4 * fs + max_label_h + 0.2 * fs
    # A long label (sky note, see _sky_unit_label) shrinks to stay on the
    # image, centred under the bar.
    cx = x0 + width / 2
    font, _ = _fit_text(draw, unit, fs, 2 * min(cx, im.width - cx) - fs)
    draw.text((cx, unit_y), unit, fill=255, font=font, anchor='ma')


def _sky_unit_label(unit, sky=None, what='SCA'):
    """Colorbar label for data whose per-SCA sky offsets were removed and
    replaced by one common level `sky` (same units): values stay `unit`, but
    the background is that level everywhere, not the sky each detector
    measured. `sky` None = data as calibrated, plain `unit`. `what`: the
    inputs whose offsets went ('visit' for roman-mosaic --l3)."""
    if sky is None or not unit or not np.isfinite(sky):
        return unit
    return f'{unit}  ({what} sky offsets removed, sky = {sky:.4g})'


def _draw_watermark(im, draw, fs, tool='roman-color', fill=_GRAY_LABEL):
    """Creation date + tool name in the bottom-right corner (as roman-phot).
    `fill` is a gray level; pass an (r, g, b) tuple on RGB images."""
    draw.text((im.width - 0.5 * fs, im.height - 0.3 * fs),
              f'{datetime.date.today().isoformat()}  {tool}',
              fill=fill, font=_pil_font(fs, mono=True), anchor='rd')


def _draw_gap_title(draw, g, title, fs, fill=255):
    """Title on focal-plane canvas `g` (padded by _FP_PAD_MM): the gap
    between SCAs 4 and 13, from the top of the frame down to just above
    the SCA 1/10 labels. `fs` is the largest font size in px."""
    from roman_phot import _WFI_SCA_LAYOUT
    gap_x = _WFI_SCA_LAYOUT[13][0] - _WFI_SCA_LAYOUT[4][0] - 2 * g.half
    top_mm = g.y_hi - 0.5 * _FP_PAD_MM
    bot_mm = _WFI_SCA_LAYOUT[1][1] + g.half + 0.5 + 2 * fs * g.mm_per_px
    font, spacing = _fit_text(draw, title, fs,
                              0.95 * gap_x / g.mm_per_px,
                              (top_mm - bot_mm) / g.mm_per_px)
    draw.multiline_text(g.px(0.0, top_mm), title, fill=fill, font=font,
                        anchor='ma', align='center', spacing=spacing)


def _with_title_band(tile, title, fs, *, bg, fill, foot_h=0):
    """PIL image of `tile` (2-D 'L' or (H, W, 3) 'RGB' uint8) under a band
    holding `title` with the Roman logo left of it, plus `foot_h` px of
    `bg` below it. Returns (image, draw, band height)."""
    from PIL import Image, ImageDraw
    import roman_logo
    h, w = tile.shape[:2]
    mode = 'RGB' if tile.ndim == 3 else 'L'
    probe = ImageDraw.Draw(Image.new('L', (1, 1)))

    def _band(max_w):
        font, spacing = _fit_text(probe, title, fs, max_w)
        l, t, r, b = probe.multiline_textbbox((0, 0), title, font=font,
                                              spacing=spacing)
        return font, spacing, r - l, int(b - t + 1.5 * fs)

    # Logo as tall as the band; the centred title keeps clear of it on
    # both sides (it shrinks if it would not fit).
    _, _, _, head_h = _band(0.95 * w)
    logo_h = max(0.8 * head_h, 2.0 * fs)
    logo_w = logo_h * roman_logo.logo_aspect()
    font, spacing, text_w, head_h = _band(w - 2 * (logo_w + 1.5 * fs))
    head_h = max(head_h, int(logo_h / 0.8))
    im = Image.new(mode, (w, head_h + h + foot_h), bg)
    im.paste(Image.fromarray(np.ascontiguousarray(tile), mode=mode),
             (0, head_h))
    draw = ImageDraw.Draw(im)
    draw.multiline_text((w / 2, 0.75 * fs), title, fill=fill, font=font,
                        anchor='ma', align='center', spacing=spacing)
    roman_logo.paste_logo(im, max((w - text_w) / 2 - fs, logo_w + 0.5 * fs),
                          head_h / 2, logo_h, anchor='rm', fill=fill)
    return im, draw, head_h


def _paste_fp_logo(im, g, fill=255):
    """Roman logo in the bottom-left corner of focal-plane canvas `g`,
    under SCA 18 (the gray colorbar holds the bottom-right corner)."""
    import roman_logo
    from roman_phot import _fp_logo_spot
    x, y, h = _fp_logo_spot('left')
    roman_logo.paste_logo(im, *g.px(x, y), h / g.mm_per_px, anchor='mm',
                          fill=fill)


def _gray_focal_plane_png(sca_data, lo, hi, png_path, *, decimate=1,
                          title='', unit=''):
    """Grayscale focal-plane PNG in roman-phot's image-mosaic style.

    Same fixed WFI layout and orientation as `_focal_plane_png` (no
    reprojection), on roman-phot's dark frame with a 5 mm pad: every SCA
    outlined and labelled WFInn (dimmed when missing), the title block in
    the empty top-centre gap, the colorbar below SCA 9. Written pixel-exact
    after block-averaging by `decimate` (1 = full resolution).
    """
    from PIL import Image, ImageDraw
    from roman_phot import _WFI_SCA_LAYOUT

    g = _focal_plane_canvas(decimate, pad_mm=_FP_PAD_MM)
    canvas = np.full((g.height, g.width), _GRAY_BG, dtype=np.uint8)
    for sca in sorted(sca_data):
        cx, cy, _ = _WFI_SCA_LAYOUT[sca]
        col0, row0 = g.px(cx + g.half, cy + g.half)
        tile = np.flipud(_asinh_scale(_block_mean(sca_data[sca], decimate),
                                      lo, hi))
        h, w = tile.shape
        r1, c1 = min(row0 + h, g.height), min(col0 + w, g.width)
        canvas[row0:r1, col0:c1] = (
            255 * tile[:r1 - row0, :c1 - col0] + 0.5).astype(np.uint8)
    print(f'[rgb] gray focal plane: {len(sca_data)} SCAs, '
          f'decimate={decimate}', file=sys.stderr)

    im = Image.fromarray(canvas, mode='L')
    del canvas
    draw = ImageDraw.Draw(im)
    fs = _TITLE_FRAC * g.width
    lw = max(int(round(0.0006 * g.width)), 1)
    label_font = _pil_font(fs * 7 / 12)
    for sca, (cx, cy, _) in _WFI_SCA_LAYOUT.items():
        has = sca in sca_data
        x0, y0 = g.px(cx + g.half, cy + g.half)
        x1, y1 = g.px(cx - g.half, cy - g.half)
        draw.rectangle([x0, y0, x1, y1], width=lw,
                       outline=_GRAY_EDGE if has else _GRAY_EDGE_EMPTY)
        draw.text(g.px(cx, cy + g.half + 0.5), f'WFI{sca:02d}',
                  fill=_GRAY_LABEL if has else _GRAY_LABEL_EMPTY,
                  font=label_font, anchor='md')

    _draw_gap_title(draw, g, title, fs)
    _paste_fp_logo(im, g)

    # Colorbar: the empty corner below SCA 9, outside SCA 6.
    x_in = _WFI_SCA_LAYOUT[6][0] - g.half          # SCA 6's -X edge
    y_top = _WFI_SCA_LAYOUT[9][1] - g.half          # SCA 9's bottom edge
    c_left, _ = g.px(x_in, 0.0)
    corner_w = g.width - c_left
    _, r_top = g.px(0.0, y_top)
    bar_w = 0.6 * corner_w
    _draw_colorbar(im, draw, lo, hi, unit, fs=fs * 0.8, width=bar_w,
                   x0=c_left + (corner_w - bar_w) / 2,
                   y0=r_top + 0.35 * (g.height - r_top))
    _draw_watermark(im, draw, fs * 5 / 12)
    _write_pil_png(im, png_path)


def _gray_sca_png(arr, lo, hi, png_path, *, png_bin=1, title='', unit='',
                  tool='roman-color'):
    """Grayscale single-SCA PNG: the SCA (row 0 at the bottom, as DS9 and
    `_sca_png`) under a roman-phot style title band, colorbar beneath."""
    tile = (255 * np.flipud(_asinh_scale(_block_mean(arr, png_bin), lo, hi))
            + 0.5).astype(np.uint8)
    h, w = tile.shape
    fs = 0.022 * w
    im, draw, head_h = _with_title_band(tile, title, fs, bg=_GRAY_BG,
                                        fill=255, foot_h=int(5.2 * fs))
    del tile
    _draw_colorbar(im, draw, lo, hi, unit, fs=0.8 * fs, width=0.5 * w,
                   x0=0.25 * w, y0=head_h + h + 0.5 * fs)
    _draw_watermark(im, draw, fs * 5 / 12, tool=tool)
    _write_pil_png(im, png_path)


def _pointing_lines(exp, *, start=None):
    """roman-phot's RA/DEC/start, ecliptic/galactic and pitch/roll title
    lines for one exposure. `start` replaces the displayed start time (a
    stack shows its first → last start); pitch/roll still use `exp`'s."""
    from roman_phot import _mosaic_title_lines
    pitch = roll = None
    try:
        from roman_mast import compute_pitch_roll
        pitch, roll = compute_pitch_roll(exp)
    except Exception as e:  # optional roman_opup_tools, or missing metadata
        print(f'[rgb] WARNING: could not compute pitch/roll: {e}',
              file=sys.stderr)
    if start is None and exp.exposure_start_time:
        start = str(exp.exposure_start_time)
    return _mosaic_title_lines(ra=exp.ra_v1, dec=exp.dec_v1,
                               exp_start=start, pitch=pitch, roll=roll)


def _gray_title(exp, sca=None):
    """(exp_label, title) for --gray: roman-phot's exposure title line plus
    its RA/DEC/start, ecliptic/galactic and pitch/roll lines."""
    from roman_phot import _exposure_names
    exp_label, exp_title, _ = _exposure_names(SimpleNamespace(exp=exp,
                                                             pairs=None))
    head = exp_title + (f'  WFI{sca:02d}' if sca is not None else '')
    return exp_label, '\n'.join([head] + _pointing_lines(exp))


# RGB title note for --sky match (RGB PNGs have no colorbar to carry it).
_SKY_MATCHED_NOTE = 'SCA skies matched'


def _channel_weights(limits) -> dict:
    """Relative weight of each RGB channel. The asinh stretch maps
    [lo, hi] to [0, 1], so a channel's data is scaled by 1 / (hi - lo);
    normalised so the weights sum to 1."""
    inv = {ch: 1.0 / max(hi - lo, 1e-12) for ch, (lo, hi) in limits.items()}
    total = sum(inv.values())
    return {ch: v / total for ch, v in inv.items()}


# Cached aligned FITS name, see cache_name().
_CACHE_RE = re.compile(r'_obs(\d+)_exp(\d+)_(.+)_sca\d+\.fits$')


def _channel_desc(src) -> str:
    """'WFI <visit>  Exp: NNNN  Fxxx  T s' (roman-phot's exposure title) for
    the exposures stacked into one channel; for --from-cache, `src` is the
    cached FITS path and only filter / observation / exposure are known."""
    if isinstance(src, str):
        m = _CACHE_RE.search(os.path.basename(src))
        if not m:
            return os.path.basename(src)
        obs, expn, filt = m.groups()
        return f'{filt}  Obs: {int(obs)}  Exp: {int(expn):04d}  (cached)'
    exps = list(src)
    first = exps[0]
    if len({e.visit_id for e in exps}) == 1:
        ids = (f'WFI {first.visit_id}  Exp: '
               + ','.join(f'{int(e.exposure):04d}' for e in exps))
    else:
        ids = 'WFI ' + ', '.join(f'{e.visit_id} Exp: {int(e.exposure):04d}'
                                 for e in exps)
    t = first.exposure_time
    if t is None:
        exptime = ''
    elif len(exps) > 1:
        exptime = f'  {len(exps)}×{float(t):.1f}s'
    else:
        exptime = f'  {float(t):.1f}s'
    return f'{ids}  {first.optical_element or "?"}{exptime}'


def _rgb_title(sources, limits, *, sca=None, sky_matched=False) -> str:
    """Title for an RGB PNG: one line per channel (R, G, B) naming the
    exposure(s) in it and the channel's weight (`_channel_weights`), then
    the pointing lines of the blue exposure, which the other channels are
    aligned to.

    `sources[channel]` is the list of Exposures stacked into that channel,
    or for --from-cache the path of one of its cached aligned FITS.
    `sky_matched` adds a note that the SCA skies were moved to one level
    (--sky match).
    """
    weights = _channel_weights(limits)
    blue = sources.get('blue')
    pointing = (_pointing_lines(blue[0])
                if isinstance(blue, (list, tuple)) and blue else [])
    head = ('RGB composite' + (f'  WFI{sca:02d}' if sca is not None else '')
            + ('  (pointing: B)' if pointing else '')
            + (f'  {_SKY_MATCHED_NOTE}' if sky_matched else ''))
    lines = [head]
    for ch, tag in (('red', 'R'), ('green', 'G'), ('blue', 'B')):
        if sources.get(ch) is not None and ch in weights:
            lines.append(f'{tag}: {_channel_desc(sources[ch])}  '
                         f'weight {weights[ch]:.2f}')
    return '\n'.join(lines + pointing)


# Roman visit_id = PPPPP CC AAA SSS OOO VVV: program, execution plan, pass,
# segment, observation, visit. (label, start, end) for the PNG filename.
_VISIT_FIELDS = (('p', 0, 5), ('ep', 5, 7), ('pass', 7, 10),
                 ('seg', 10, 13), ('obs', 13, 16), ('v', 16, 19))


def _rgb_name_fields(src) -> dict:
    """Filename fields of one RGB channel: the visit_id split into its
    fields, the exposure(s) and the filter. `src` is what `_rgb_title`
    takes (list of Exposures, or a --from-cache FITS path) or the meta dict
    of a --*-stack directory. Unknown fields are left out."""
    if isinstance(src, str):
        m = _CACHE_RE.search(os.path.basename(src))
        if not m:
            return {}
        obs, expn, filt = m.groups()
        return {'obs': f'{int(obs):03d}', 'exp': f'{int(expn):04d}',
                'filter': filt.lower()}
    if isinstance(src, dict):  # --*-stack meta
        visit, exp, filt = src.get('visit_id'), 'stack', src.get('filter')
    else:
        exps = list(src)
        visit, filt = exps[0].visit_id, exps[0].optical_element
        exp = '+'.join(f'{int(e.exposure):04d}' for e in exps)
    out = {'exp': exp, 'filter': str(filt or 'unknown').lower()}
    visit = str(visit or '')
    if len(visit) == 19 and visit.isdigit():
        out.update({k: visit[a:b] for k, a, b in _VISIT_FIELDS})
    elif visit:
        out['visit'] = visit
    return out


# Spec key -> (filename field, digits), to fill in visit fields that the
# --from-cache FITS names don't carry.
_SPEC_NAME_FIELDS = {'program': ('p', 5), 'execution_plan': ('ep', 2),
                     'pass_': ('pass', 3), 'segment': ('seg', 3),
                     'observation': ('obs', 3), 'visit': ('v', 3)}


def _rgb_png_name(sources, *, sca=None, specs=None) -> str:
    """Default --save-png filename for an RGB composite, built from what is
    actually in each channel (`sources` as for `_rgb_title`, or stack meta
    dicts). Each field is written once when the three channels share it,
    else as its blue-green-red values joined by '-'; the filters always
    come last in B-G-R order, e.g.

        p01043_ep01_pass001_seg001_obs001-003-008_v001_exp0004_f062-f129-f213_rgb_mosaic.png

    `specs` (channel -> parsed spec) fills fields the sources don't know.
    """
    fields = {}
    for ch in ('blue', 'green', 'red'):
        if sources.get(ch) is None:
            continue
        spec = (specs or {}).get(ch) or {}
        fields[ch] = {key: f'{int(spec[k]):0{n}d}'
                      for k, (key, n) in _SPEC_NAME_FIELDS.items()
                      if isinstance(spec.get(k), int)}
        fields[ch].update(_rgb_name_fields(sources[ch]))
    parts = []
    for key in [k for k, _, _ in _VISIT_FIELDS] + ['visit', 'exp']:
        vals = [f.get(key) for f in fields.values()]
        if all(v is None for v in vals):
            continue
        label = '' if key == 'visit' else key
        if len(set(vals)) == 1:
            parts.append(f'{label}{vals[0]}')
        else:
            parts.append(label + '-'.join(v or 'x' for v in vals))
    parts.append('-'.join(f.get('filter', 'unknown') for f in fields.values()))
    parts.append('rgb_mosaic' if sca is None else f'rgb_sca{sca:02d}')
    return '_'.join(parts) + '.png'


def _stream_sca_data(exps, missions, scas, workers, *, skip_phot=False):
    """({sca: float32 image}, unit) for one or more exposures.

    For a single exposure, one stream_materialized call per SCA on a
    `workers`-thread pool, each closed as soon as its science array is
    copied out (peak RAM = workers × ~0.4 GB).

    For N > 1 exposures the exposures are stacked same-SCA via
    `stack_exposures_same_sca` (sequential across exposures, parallel across
    SCAs within each). Scaled to MJy/sr when the file carries
    photometry.conversion_megajanskys (unless `skip_phot=True`), else left
    in DN/s.
    """
    from concurrent.futures import ThreadPoolExecutor

    if not isinstance(exps, (list, tuple)):
        exps = [exps]

    def _apply_photcal(dm, arr):
        if skip_phot:
            return arr, 'DN/s'
        try:
            return arr * float(dm.meta.photometry.conversion_megajanskys), \
                'MJy/sr'
        except (AttributeError, KeyError, TypeError):
            return arr, 'DN/s'

    if len(exps) > 1:
        dm_dict = stack_exposures_same_sca(
            exps, missions, scas=scas, max_workers=workers, clean=CLEANER,
        )
        try:
            data, units = {}, set()
            for sca in scas:
                dm = dm_dict.get(sca)
                if dm is None:
                    print(f'[rgb] WARNING: SCA {sca} stream returned None',
                          file=sys.stderr)
                    continue
                arr = _cleaned(np.asarray(dm.data[...], dtype=np.float32))
                arr, unit = _apply_photcal(dm, arr)
                data[sca] = arr
                units.add(unit)
            return data, (units.pop() if len(units) == 1 else 'mixed units')
        finally:
            close_streams(dm_dict)

    exp = exps[0]

    def _one(sca):
        dm_dict = stream_materialized(exp, missions, scas=[sca],
                                      max_workers=1, clean=CLEANER)
        try:
            dm = dm_dict.get(sca)
            if dm is None:
                return sca, None, None
            data = _cleaned(np.asarray(dm.data[...], dtype=np.float32))
            data, unit = _apply_photcal(dm, data)
            return sca, data, unit
        finally:
            close_streams(dm_dict)

    data, units = {}, set()
    with ThreadPoolExecutor(max_workers=max(1, min(workers, len(scas)))) as ex:
        for sca, arr, unit in ex.map(_one, scas):
            if arr is None:
                print(f'[rgb] WARNING: SCA {sca} stream returned None',
                      file=sys.stderr)
                continue
            data[sca] = arr
            units.add(unit)
    return data, (units.pop() if len(units) == 1 else 'mixed units')


def _lookup_phot_bkg(exp_label, program, config, unit, *, sca=None):
    """Read an existing roman-phot `{exp_label}_summary.csv` and return
    (bkg_med, bkg_rms, per_sca) with per_sca = {sca_num: bkg_level_mjysr}
    for every finite row (empty when `sca` is set: only that row's stats).
    None when the file is missing, the columns are absent, or `unit` is
    not MJy/sr. Program is `first['visit_id'][:5]`."""
    from roman_phot import load_config, _is_writable_root
    root = None
    if config:
        import configparser
        cp = configparser.ConfigParser()
        cp.read(config)
        cand = cp.get('paths', 'output_root', fallback=None) if 'paths' in cp else None
        if cand:
            cand = os.path.expandvars(os.path.expanduser(cand))
            if _is_writable_root(cand):
                root = cand
    if root is None:
        try:
            root = load_config(quiet=True)
        except Exception:
            root = None
    if not root:
        return None
    path = os.path.join(root, program, 'exposures', exp_label,
                        f'{exp_label}_summary.csv')
    if not os.path.exists(path):
        return None
    if unit != 'MJy/sr':
        print(f'[rgb] gray: found {path} but data is in {unit}; not using '
              'roman-phot background', file=sys.stderr)
        return None
    try:
        from astropy.table import Table
        t = Table.read(path, format='ascii.csv')
    except Exception as e:
        print(f'[rgb] gray: could not read {path}: {e}', file=sys.stderr)
        return None
    if 'bkg_level_mjysr' not in t.colnames or 'bkg_rms' not in t.colnames:
        return None
    per_sca = {}
    if sca is not None and 'sca' in t.colnames:
        row = t[t['sca'] == sca]
        if len(row) == 0:
            return None
        med = float(row['bkg_level_mjysr'][0])
        rms = float(row['bkg_rms'][0])
    else:
        med_arr = np.asarray(t['bkg_level_mjysr'], dtype=float)
        rms_arr = np.asarray(t['bkg_rms'], dtype=float)
        med = float(np.nanmedian(med_arr)) if np.isfinite(med_arr).any() else float('nan')
        rms = float(np.nanmedian(rms_arr)) if np.isfinite(rms_arr).any() else float('nan')
        if 'sca' in t.colnames:
            for r in t:
                v = float(r['bkg_level_mjysr'])
                if np.isfinite(v) and v > 0:
                    per_sca[int(r['sca'])] = v
    if not (np.isfinite(med) and np.isfinite(rms)):
        return None
    print(f'[rgb] gray: using roman-phot background from {path}: '
          f'bkg={med:.4g}  rms={rms:.4g}  (per-SCA: {len(per_sca)})',
          file=sys.stderr)
    return med, rms, per_sca


def run_gray(spec, *, sca=None, workers=4, out_dir=None, config=None,
             save_png=None, png_bin=1, hi_pct=99.5, lo_sigma=1.0,
             hi_mjysr=None, lo_mjysr=None, sky='match', no_phot=False):
    """Stream one exposure (all 18 SCAs, or just `sca`) and write it as a
    grayscale PNG with a roman-phot style title. When a matching roman-phot
    `{exp_label}_summary.csv` already exists, the stretch is (bkg + 2*rms,
    99.5th percentile of streamed pixels) — clip sky at ~2sigma below, let
    the source distribution set the top. Otherwise the pooled sigma-clipped
    stats of the streamed pixels with GAIN_SIGMA['gray']. `save_png` is a path (absolute or relative to the
    output dir) or None for {exp_label}_gray_mosaic.png / _gray_scaNN.png.
    `lo_mjysr` and `hi_mjysr` set explicit stretch limits (in MJy/sr); they
    override lo_sigma and hi_pct respectively (ignored if `no_phot=True`,
    in which case limits should be in DN/s).
    `sky='match'` (focal plane only) moves every SCA's clipped-median sky
    to their median, which then stands in for the roman-phot background in
    the stretch. 'keep' shows the SCAs as calibrated.
    `no_phot=True` keeps data in DN/s instead of converting to MJy/sr."""
    scas = [sca] if sca is not None else ALL_SCAS
    exps, missions, _ = _resolve_exposure(spec)
    exp = exps[0]
    _log_filenames(exp, scas, tag=f'gray exp={int(exp.exposure)} '
                                  f'filter={exp.optical_element}')
    data, unit = _stream_sca_data(exps, missions, scas, workers, skip_phot=no_phot)
    if not data:
        raise RuntimeError('--gray: no SCA data streamed')
    from roman_phot import _exposure_names
    exp_label, _, program = _exposure_names(SimpleNamespace(exp=exp, pairs=None))
    _, title = _gray_title(exp, sca)

    if out_dir:
        out_dir = os.path.abspath(out_dir)
    else:
        prog = spec.get('program')
        sub = f'{exp_label}_gray'
        out_dir = _default_out_dir(
            os.path.join(f'{int(prog):05d}', sub) if prog is not None
            else sub, config)
    os.makedirs(out_dir, exist_ok=True)
    auto = (f'{exp_label}_gray_sca{sca:02d}.png' if sca is not None
            else f'{exp_label}_gray_mosaic.png')
    png_path = _resolve_png_path(save_png or _AUTO_PNG, out_dir, auto)

    phot_bkg = _lookup_phot_bkg(exp_label, program, config, unit, sca=sca)
    level = None
    if sky == 'match' and sca is None:
        # Move each SCA's background onto one level so the mosaic reads as
        # one exposure instead of an 18-panel patchwork. An offset, not a
        # scale (as roman-mosaic --sky match): sources keep their MJy/sr
        # above the sky, and the colorbar says the sky was moved. Measured
        # on the pixels shown, not taken from roman-phot's per-SCA
        # background: on 1043 F213 that sat 5-15 % below the streamed
        # data's sky, by a different amount per SCA, and left the steps in.
        level, _ = _match_sca_skies(data, tag='gray sky match')
        if level is not None:
            unit = _sky_unit_label(unit, level)
    unit_str = unit if unit != 'mixed units' else 'DN/s'
    if lo_mjysr is not None and hi_mjysr is not None:
        lo, hi = float(lo_mjysr), float(hi_mjysr)
        print(f'[rgb] gray: explicit limits=[{lo:.4g}, {hi:.4g}] {unit_str}',
              file=sys.stderr)
    elif phot_bkg is not None:
        med, rms, _ = phot_bkg
        if level is not None:
            med = level  # the black level follows the sky the SCAs now share
        # High end from the actual pixel distribution (99.5th percentile),
        # so the bright end is set by how the sources actually populate
        # this exposure — not by an N-sigma multiple that saturates most
        # of the range to white when sources are common.
        samples = np.concatenate([
            arr[np.isfinite(arr)].ravel()[::8] for arr in data.values()])
        if hi_mjysr is not None:
            hi = float(hi_mjysr)
            hi_desc = f'{hi_mjysr:g} {unit_str} (override)'
        else:
            hi = float(np.percentile(samples, hi_pct))
            hi_desc = f'{hi_pct:g}th percentile'
        if lo_mjysr is not None:
            lo = float(lo_mjysr)
            lo_desc = f'{lo_mjysr:g} {unit_str} (explicit)'
        else:
            lo = float(med + lo_sigma * rms)
            lo_desc = f'bkg + {lo_sigma:g}*sigma'
        if hi <= lo:  # unusually source-poor field: fall back to N-sigma
            hi = float(med + GAIN_SIGMA['gray'] * rms)
            hi_desc = f'{GAIN_SIGMA["gray"]:g}*sigma fallback'
        print(f'[rgb] gray: stretch from roman-phot bkg: '
              f'limits=[{lo:.4g}, {hi:.4g}] {unit_str} '
              f'({lo_desc} .. {hi_desc})',
              file=sys.stderr)
    else:
        lo, hi = _stretch_per_channel({'gray': list(data.values())})['gray']
        if lo_mjysr is not None:
            lo = float(lo_mjysr)
            print(f'[rgb] gray: lo override to {lo:.4g} {unit_str}', file=sys.stderr)
        if hi_mjysr is not None:
            hi = float(hi_mjysr)
            print(f'[rgb] gray: hi override to {hi:.4g} {unit_str}', file=sys.stderr)
    if sca is not None:
        _gray_sca_png(data[sca], lo, hi, png_path, png_bin=png_bin,
                      title=title, unit=unit)
    else:
        _gray_focal_plane_png(data, lo, hi, png_path, decimate=png_bin,
                              title=title, unit=unit)
    print(f'[rgb] gray done: {png_path}', file=sys.stderr)
    return png_path


# Sentinel for `--save-png` given without a path: main() substitutes a
# mode-specific default filename inside --out-dir.
_AUTO_PNG = '__auto__'


def _load_stack_dir_mjy(stack_dir, scas=None):
    """Load a roman-fits --stack output directory as a per-SCA dict in MJy/sr.

    Reuses `roman_phot.load_stack_dir` for the on-disk parsing (data, wcs
    header, PHOTMJSR as float, filter, visit_id, start_time), then multiplies
    data by PHOTMJSR so it matches what `fetch_sca` / `fetch_exposure` return.

    Returns `({sca: {'data': arr, 'hdr': Header}}, meta_dict)` where meta has
    `filter`, `visit_id`, `exp_label`, `start_time`, `exptime`, `stack_dir`,
    plus what `_stack_meta` reads for the title (members, stack method,
    V1 pointing, image centre). `scas`, if given, restricts the returned
    SCAs.
    """
    from roman_phot import load_stack_dir
    arrays = load_stack_dir(stack_dir)
    if scas is not None:
        arrays = {s: a for s, a in arrays.items() if s in scas}
    if not arrays:
        raise FileNotFoundError(
            f'no SCA files loaded from --stack-dir {stack_dir}')
    per_sca = {}
    for sca, a in arrays.items():
        data = a['data']
        photcal = a['photcal']
        if photcal is not None and np.isfinite(photcal):
            data = data * np.float32(photcal)
        hdr = fits.Header(a['wcs_hdr'])
        per_sca[sca] = {'data': np.asarray(data, dtype=np.float32), 'hdr': hdr}
    first = next(iter(arrays.values()))
    hdr0 = first['wcs_hdr']
    visit_id = hdr0.get('VISITID') or ''
    filt = first['filter_name']
    start_time = first['start_time']
    exptime = None
    try:
        exptime = float(hdr0.get('EXPTIME'))
    except (TypeError, ValueError):
        exptime = None
    label = os.path.basename(os.path.normpath(stack_dir))
    meta = {
        'filter': str(filt),
        'visit_id': str(visit_id),
        'start_time': str(start_time),
        'exptime': exptime,
        'stack_dir': stack_dir,
        'exp_label': label,
    }
    meta.update(_stack_meta(stack_dir, hdr0,
                            [d['hdr'] for d in per_sca.values()]))
    return per_sca, meta


def _stack_meta(stack_dir, hdr, sca_hdrs) -> dict:
    """Title metadata of a roman-fits --stack directory.

    `members`: one dict (visit_id, exposure, start, exptime) per input
    exposure, from stack_members.csv (reprojected stacks) or the STKnnn
    header cards; start/exptime are None when only the cards exist.
    `n_combine` falls back to the `_stackNN` directory suffix for stacks
    written before same-SCA stacks carried NCOMBINE. `method` is
    'reproject' or 'same-sca' (no STKMETH card = an older same-SCA stack).
    `ra_v1` / `dec_v1` / `pa_v3` come from the header when roman-fits wrote
    them; `centre` is the sky position of the loaded SCAs' centre, for
    stacks without them.
    """
    def _float(key):
        try:
            v = float(hdr.get(key))
        except (TypeError, ValueError):
            return None
        return v if np.isfinite(v) else None

    members = []
    csv_path = os.path.join(stack_dir, 'stack_members.csv')
    if os.path.exists(csv_path):
        import csv
        with open(csv_path, newline='') as f:
            for row in csv.DictReader(f):
                try:
                    t = float(row.get('exptime'))
                except (TypeError, ValueError):
                    t = None
                start = row.get('start')
                members.append({
                    'visit_id': row.get('visit_id', ''),
                    'exposure': int(row['exposure']),
                    'start': start if start not in (None, '', 'None') else None,
                    'exptime': t})
    if not members:
        for j in range(1, 1000):
            card = hdr.get(f'STK{j:03d}')
            if card is None:
                break
            visit, _, expn = str(card).rpartition('_')
            if expn.isdigit():
                members.append({'visit_id': visit, 'exposure': int(expn),
                                'start': None, 'exptime': None})
    n = hdr.get('NCOMBINE')
    if n is None:
        m = re.search(r'_stack(\d+)$',
                      os.path.basename(os.path.normpath(stack_dir)))
        n = len(members) or (int(m.group(1)) if m else None)
    ref = str(hdr.get('STKREF') or '')
    try:
        expnum = int(hdr.get('EXPNUM'))
    except (TypeError, ValueError):
        expnum = None
    return {
        'members': members,
        'n_combine': int(n) if n is not None else None,
        'method': str(hdr.get('STKMETH') or 'same-sca'),
        'ref': ref,
        'registered': bool(hdr.get('STKREG', False)),
        'expnum': expnum,
        'ra_v1': _float('RA_V1'), 'dec_v1': _float('DEC_V1'),
        'pa_v3': _float('PA_V3'),
        'centre': None if _float('RA_V1') is not None
        else _image_centre(sca_hdrs),
    }


def _image_centre(hdrs):
    """(ra, dec) in degrees of the mean of the SCA centres in `hdrs` (FITS
    SIP headers), or None."""
    import warnings
    from astropy.wcs import WCS
    vecs = []
    for h in hdrs:
        try:
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                ra, dec = WCS(h).all_pix2world(
                    (h['NAXIS1'] - 1) / 2.0, (h['NAXIS2'] - 1) / 2.0, 0)
        except Exception:
            continue
        ra, dec = np.radians(float(ra)), np.radians(float(dec))
        vecs.append((np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra),
                     np.sin(dec)))
    if not vecs:
        return None
    x, y, z = np.mean(vecs, axis=0)
    return (float(np.degrees(np.arctan2(y, x)) % 360.0),
            float(np.degrees(np.arctan2(z, np.hypot(x, y)))))


def _stack_exposure_line(meta) -> str:
    """'WFI <visit>  Exp: 0001,0002,0003  F158  3×139.8s', roman-phot's
    exposure title line for the exposures in a --stack-dir. A stack across
    visits (dithers) names the first visit and how many more."""
    members = meta.get('members') or []
    n = meta.get('n_combine') or len(members) or 1
    visit = meta.get('visit_id') or (members[0]['visit_id'] if members
                                     else '?')
    visits = list(dict.fromkeys(m['visit_id'] for m in members))
    if len(visits) > 1:
        ids = f'WFI {visits[0]} +{len(visits) - 1} visits  {n} exp'
    elif members:
        ids = (f'WFI {visits[0]}  Exp: '
               + ','.join(f'{m["exposure"]:04d}' for m in members))
    elif meta.get('expnum') is not None:
        ids = (f'WFI {visit}  Exp: {meta["expnum"]:04d}'
               + (f' +{n - 1} more' if n > 1 else ''))
    else:
        ids = f'WFI {visit}'
    times = [m['exptime'] for m in members]
    if not times or any(t is None for t in times):
        times = ([meta['exptime']] * n if meta.get('exptime') is not None
                 else [])
    if not times:
        exptime = ''
    elif len({round(t, 1) for t in times}) > 1:
        exptime = f'  {sum(times):.1f}s total'
    elif len(times) > 1:
        exptime = f'  {len(times)}×{times[0]:.1f}s'
    else:
        exptime = f'  {times[0]:.1f}s'
    return f'{ids}  {meta.get("filter") or "?"}{exptime}'


def _stack_method_line(meta) -> str:
    """'Stack of 3 exposures  |  reprojected onto Exp 0001, registered  |
    <dir name>'."""
    n = meta.get('n_combine')
    bits = [f'Stack of {n} exposures' if n else 'Stack']
    if meta.get('method') == 'reproject':
        visit, _, expn = (meta.get('ref') or '').rpartition('_')
        if visit and visit == meta.get('visit_id') and expn.isdigit():
            ref = f'Exp {int(expn):04d}'
        else:
            ref = meta.get('ref') or 'the first exposure'
        bits.append(f'reprojected onto {ref}'
                    + (', registered' if meta.get('registered') else ''))
    else:
        bits.append('same-SCA, no resampling')
    if meta.get('exp_label'):
        bits.append(meta['exp_label'])
    return '  |  '.join(bits)


def _stack_pointing_lines(meta):
    """roman-phot's RA/DEC/start, ecliptic/galactic and pitch/roll lines for
    a --stack-dir: the V1 pointing of the reference exposure when the
    headers carry it (as --gray), else the image centre from the WCS, marked
    as such (no pitch/roll then). Start is the first → last member start."""
    from roman_phot import _mosaic_title_lines
    starts = sorted(str(m['start']).split('.')[0]
                    for m in meta.get('members') or [] if m.get('start'))
    if not starts and meta.get('start_time') not in (None, '', 'None'):
        starts = [str(meta['start_time']).split('.')[0]]
    start = None
    if starts:
        start = (starts[0] if starts[0] == starts[-1]
                 else f'{starts[0]} → {starts[-1]}')
    if meta.get('ra_v1') is not None and meta.get('dec_v1') is not None:
        exp = SimpleNamespace(ra_v1=meta['ra_v1'], dec_v1=meta['dec_v1'],
                              pa_v3=meta.get('pa_v3'),
                              exposure_start_time=starts[0] if starts
                              else None)
        return _pointing_lines(exp, start=start)
    centre = meta.get('centre')
    if centre is None:
        return _mosaic_title_lines(exp_start=start)
    lines = _mosaic_title_lines(ra=centre[0], dec=centre[1], exp_start=start)
    dec = f'DEC: {centre[1]:.3f}°'
    lines[0] = lines[0].replace(dec, f'{dec} (image centre)', 1)
    return lines


def _stack_title(meta, *, sca=None):
    """Grayscale title for a --stack-dir source, laid out like --gray's:
    the exposure line (+ WFInn), the stack line, then the pointing lines."""
    head = _stack_exposure_line(meta) + (f'  WFI{sca:02d}' if sca is not None
                                         else '')
    return '\n'.join([head, _stack_method_line(meta)]
                     + _stack_pointing_lines(meta))


def _stack_channel_desc(meta) -> str:
    """One-line channel description for an RGB title when the source is a
    --stack-dir."""
    return _stack_exposure_line(meta) + '  (stack)'


def run_gray_stack(stack_dir, *, sca=None, out_dir=None, config=None,
                   save_png=None, png_bin=1, hi_pct=99.5, lo_sigma=1.0,
                   hi_mjysr=None, lo_mjysr=None, sky='match', no_phot=False):
    """`--gray --stack-dir`: read a roman-fits --stack output directory and
    render it as grayscale PNG. Same stretch logic as run_gray; no roman-phot
    summary lookup (no exp_label mapping exists for a stacked exposure).
    `lo_mjysr` and `hi_mjysr` set explicit stretch limits (in MJy/sr, or DN/s
    if `no_phot=True`).
    `sky` as in run_gray. `no_phot=True` skips photcal conversion (always DN/s
    for stacks unless they were already photometrically calibrated before
    stacking)."""
    scas = [sca] if sca is not None else ALL_SCAS
    data_per_sca, meta = _load_stack_dir_mjy(stack_dir, scas=scas)
    if no_phot:
        data = {s: d['data'] / float(d['hdr'].get('PHOTMJSR', 1.0))
                for s, d in data_per_sca.items()}
        unit = 'DN/s'
    else:
        data = {s: d['data'] for s, d in data_per_sca.items()}
        unit = 'MJy/sr'
    if not data:
        raise RuntimeError('--gray --stack-dir: no SCA data loaded')

    # No roman-phot summary exists for a stacked exposure, so measure each
    # SCA's sky with sigma-clipped stats and move every SCA's sky to the
    # median across SCAs: an offset, as the streaming path, so sources keep
    # their MJy/sr (or DN/s) above the sky.
    if sky == 'match' and sca is None:
        level, _ = _match_sca_skies(data, tag='gray --stack-dir sky match')
        if level is not None:
            unit = _sky_unit_label(unit, level)

    if out_dir:
        out_dir = os.path.abspath(out_dir)
    else:
        out_dir = os.path.abspath(stack_dir)
    os.makedirs(out_dir, exist_ok=True)
    label = meta.get('exp_label') or 'stack'
    auto = (f'{label}_gray_sca{sca:02d}.png' if sca is not None
            else f'{label}_gray_mosaic.png')
    png_path = _resolve_png_path(save_png or _AUTO_PNG, out_dir, auto)

    samples = np.concatenate([
        arr[np.isfinite(arr)].ravel()[::8] for arr in data.values()])
    unit_str = unit if unit != 'mixed units' else 'DN/s'
    if lo_mjysr is not None and hi_mjysr is not None:
        lo, hi = float(lo_mjysr), float(hi_mjysr)
        print(f'[rgb] gray --stack-dir: explicit limits=[{lo:.4g}, {hi:.4g}] {unit_str}',
              file=sys.stderr)
    else:
        if hi_mjysr is not None:
            hi = float(hi_mjysr)
            hi_desc = f'{hi_mjysr:g} {unit_str} (override)'
        else:
            hi = float(np.nanpercentile(samples, hi_pct))
            hi_desc = f'{hi_pct:g}th percentile'
        _, med, rms = sigma_clipped_stats(samples, sigma=3.0, maxiters=5)
        if lo_mjysr is not None:
            lo = float(lo_mjysr)
            lo_desc = f'{lo_mjysr:g} {unit_str} (explicit)'
        else:
            lo = float(med + lo_sigma * rms)
            lo_desc = f'bkg + {lo_sigma:g}*sigma'
        if hi <= lo:
            hi = float(med + GAIN_SIGMA['gray'] * rms)
            hi_desc = f'{GAIN_SIGMA["gray"]:g}*sigma fallback'
        print(f'[rgb] gray --stack-dir: stretch limits=[{lo:.4g}, {hi:.4g}] {unit_str} '
              f'({lo_desc} .. {hi_desc})', file=sys.stderr)

    title = _stack_title(meta, sca=sca)
    if sca is not None:
        _gray_sca_png(data[sca], lo, hi, png_path, png_bin=png_bin,
                      title=title, unit=unit)
    else:
        _gray_focal_plane_png(data, lo, hi, png_path, decimate=png_bin,
                              title=title, unit=unit)
    print(f'[rgb] gray --stack-dir done: {png_path}', file=sys.stderr)
    return png_path


def _run_rgb_from_stacks(stack_dirs, args, *, png_bin):
    """RGB from three roman-fits --stack output dirs. Mirrors the streaming
    RGB branch of main(): same-SCA pixel-space alignment (blue is pivot),
    then --sca writes aligned FITS + optional PNG + DS9, --mosaic calls
    _stitch_channels / _run_ds9_mosaic. No reprojection, no --from-cache."""
    scas = ALL_SCAS if args.mosaic else [args.sca]
    channels = ('blue', 'green', 'red')

    per_channel = {}  # channel -> ({sca: {'data', 'hdr'}}, meta)
    for ch in channels:
        print(f'[rgb] loading {ch} stack: {stack_dirs[ch]}', file=sys.stderr)
        per_channel[ch] = _load_stack_dir_mjy(stack_dirs[ch], scas=scas)

    # Default out_dir uses the blue stack's directory as the natural anchor
    # (its program/exposure are not available from the stack headers in
    # general; the stack dir itself is the one unambiguous handle).
    if args.out_dir:
        out_dir = os.path.abspath(args.out_dir)
    else:
        base = os.path.dirname(os.path.abspath(stack_dirs['blue']))
        label = per_channel['blue'][1].get('exp_label') or 'rgb_stack'
        suffix = 'mosaic' if args.mosaic else f'sca{args.sca:02d}'
        out_dir = os.path.join(base, f'{label}_rgb_{suffix}')
    os.makedirs(out_dir, exist_ok=True)
    print(f'[rgb] output dir: {out_dir}', file=sys.stderr)

    stack_metas = {ch: per_channel[ch][1] for ch in channels}
    sources_for_title = {ch: _stack_channel_desc(stack_metas[ch])
                         for ch in channels}

    def _rgb_title_stack(limits, *, sca=None, sky_matched=False):
        weights = _channel_weights(limits)
        head = ('RGB composite'
                + (f'  WFI{sca:02d}' if sca is not None else '')
                + '  (pointing: B)'
                + (f'  {_SKY_MATCHED_NOTE}' if sky_matched else ''))
        lines = [head]
        for ch, tag in (('red', 'R'), ('green', 'G'), ('blue', 'B')):
            if ch in weights:
                lines.append(f'{tag}: {sources_for_title[ch]}  '
                             f'weight {weights[ch]:.2f}')
        return '\n'.join(lines + _stack_pointing_lines(stack_metas['blue']))

    if args.mosaic:
        # Align each SCA independently (blue pivot).
        from concurrent.futures import ThreadPoolExecutor, as_completed
        channel_data = {ch: per_channel[ch][0] for ch in channels}
        sca_layers = {}
        ref_hdrs = {}
        pool = {ch: [] for ch in channels}

        def _align_one(sca):
            blue = channel_data['blue'].get(sca)
            if blue is None:
                return sca, None, None
            blue_arr = blue['data'].astype(np.float32)
            layers_sca = {'blue': blue_arr}
            for ch in ('green', 'red'):
                src = channel_data[ch].get(sca)
                if src is None:
                    return sca, None, None
                layers_sca[ch] = align_to_ref(src['data'].astype(np.float32),
                                              blue_arr, label=f'{ch}@sca{sca}')
            return sca, layers_sca, blue['hdr']

        workers = args.workers or 8
        with ThreadPoolExecutor(max_workers=max(1, min(workers, len(scas)))) as ex:
            futures = [ex.submit(_align_one, s) for s in scas]
            for fut in as_completed(futures):
                sca, layers_sca, hdr = fut.result()
                if layers_sca is None:
                    continue
                sca_layers[sca] = layers_sca
                ref_hdrs[sca] = hdr
                for ch in channels:
                    pool[ch].append(layers_sca[ch])

        if not sca_layers:
            raise RuntimeError('--*-stack --mosaic: no SCAs survived alignment')

        sky_levels = _match_channel_skies(sca_layers, args.sky)
        limits = _stretch_per_channel(pool)

        save_png = _resolve_png_path(args.save_png, out_dir,
                                     _rgb_png_name(stack_metas))
        _stitch_channels(sca_layers, limits, ref_hdrs,
                         fits_dir=out_dir if args.save_fits else None,
                         png_path=save_png, png_wcs=args.png_wcs,
                         png_bin=png_bin,
                         title=save_png and _rgb_title_stack(
                             limits, sky_matched=bool(sky_levels)),
                         fits_layout=args.fits_layout, sky_levels=sky_levels)
        if not args.no_ds9:
            _push_ds9(_run_ds9_mosaic, sca_layers, limits, ref_hdrs,
                      out_dir=out_dir,
                      file_outputs=bool(save_png or args.save_fits))
        print('[rgb] done (mosaic stacks).', file=sys.stderr)
        return

    # --sca mode
    if args.save_fits or args.png_wcs:
        raise SystemExit('[roman_color] --save-fits / --png-wcs only apply '
                         'with --mosaic')
    sca = args.sca
    png_path = _resolve_png_path(args.save_png, out_dir,
                                 _rgb_png_name(stack_metas, sca=sca))
    layers = {}
    for ch in channels:
        per_sca, meta = per_channel[ch]
        src = per_sca.get(sca)
        if src is None:
            raise RuntimeError(f'--{ch}-stack has no SCA {sca} in '
                               f'{stack_dirs[ch]}')
        layers[ch] = {'data': src['data'], 'hdr': src['hdr'],
                      'filter': meta['filter'],
                      'obs': 0, 'exp': 0, 'visit_id': meta.get('visit_id'),
                      'exps': None, 'stack_meta': meta}
    blue = layers['blue']
    blue['aligned'] = blue['data']
    for ch in ('green', 'red'):
        lyr = layers[ch]
        lyr['aligned'] = align_to_ref(lyr['data'], blue['aligned'], label=ch)
    for ch in ('red', 'green', 'blue'):
        lyr = layers[ch]
        name = (f'{ch}_stack_{lyr["filter"]}_sca{sca:02d}.fits')
        write_fits(os.path.join(out_dir, name), lyr['aligned'], blue['hdr'])

    if png_path:
        limits = _png_limits(layers)
        _sca_png(layers, limits, png_path, png_bin=png_bin,
                 title=_rgb_title_stack(limits, sca=sca))
    pushed = False
    if not args.no_ds9:
        pushed = _push_ds9(_run_ds9, layers, blue,
                           file_outputs=bool(png_path))
    print(f'[rgb] done (stacks). FITS written to {out_dir}'
          f'{". RGB loaded in DS9" if pushed else ""}', file=sys.stderr)


# ---------------------------------------------------------------------------
# roman-mosaic folders as input (--mosaic-dir, --*-mosaic): no MAST
# ---------------------------------------------------------------------------

def run_gray_mosaic_dir(mosaic_dir, *, sca=None, clip_to_scas=False,
                        out_dir=None, save_png=None, png_bin=None,
                        hi_pct=99.5, lo_sigma=1.0, hi_mjysr=None, lo_mjysr=None,
                        stretch='asinh', no_phot=False):
    """`--gray --mosaic-dir`: grayscale PNG of a roman-mosaic folder, with
    --gray's stretch flags. The whole mosaic (binned to stay under 8192 px
    unless --png-bin), or with `sca` the first exposure's SCA `sca` at full
    resolution, gap-filled from the other exposures and blank outside the
    SCA outline. `clip_to_scas` blanks everything outside the first
    exposure's SCA outlines. `lo_mjysr` and `hi_mjysr` set explicit stretch
    limits (in MJy/sr, or DN/s if `no_phot=True`)."""
    from roman_mosaic import MosaicProducts, render_tiles
    mp = MosaicProducts(mosaic_dir)
    auto = (f'{mp.label}_gray_sca{sca:02d}.png' if sca is not None else
            f'{mp.label}_gray_mosaic{"_scas" if clip_to_scas else ""}.png')
    png = _resolve_png_path(save_png or _AUTO_PNG,
                            os.path.abspath(out_dir) if out_dir else mp.root,
                            auto)
    display = dict(stretch=stretch, lo_sigma=lo_sigma, hi_pct=hi_pct,
                   hi_sigma=None, hi=hi_mjysr, lo=lo_mjysr, no_phot=no_phot)
    render_tiles(mp, bin_=png_bin or 'auto', sca=sca,
                 clip_to_scas=clip_to_scas, display=display, png=png,
                 tool='roman-color')
    print(f'[rgb] gray --mosaic-dir done: {png}', file=sys.stderr)
    return png


def _mosaic_onto(mp, out_wcs, shape, b, shift=(0.0, 0.0)):
    """Mosaic `mp` block-averaged by `b` and resampled (normalized bilinear,
    NaN where it has no data) onto the binned grid `out_wcs` of `shape`.
    `shift` = (dy, dx) output px, as `align_to_ref`: the result at p is
    the resampled value at p - shift."""
    from scipy.ndimage import map_coordinates
    ny, nx = shape
    t = np.linspace(0.0, 1.0, 17)
    ex = np.r_[t * (nx - 1), np.full(17, nx - 1.0), t * (nx - 1), np.zeros(17)]
    ey = np.r_[np.zeros(17), t * (ny - 1), np.full(17, ny - 1.0), t * (ny - 1)]
    ex, ey = ex - shift[1], ey - shift[0]
    gx, gy = mp.grid.to_pixel(*out_wcs.wcs_pix2world(ex, ey, 0))
    pad = 2 * b
    box = (max(0, int(np.floor(gx.min())) - pad),
           min(mp.grid.nx, int(np.ceil(gx.max())) + pad + 1),
           max(0, int(np.floor(gy.min())) - pad),
           min(mp.grid.ny, int(np.ceil(gy.max())) + pad + 1))
    out = np.full(shape, np.nan, np.float32)
    if box[1] - box[0] < b or box[3] - box[2] < b:
        print(f'[rgb] WARNING: {mp.label} does not overlap the blue mosaic',
              file=sys.stderr)
        return out
    src, sw = mp.load(b, box)
    valid = np.isfinite(src).astype(np.float32)
    src = np.where(valid > 0, src, 0.0).astype(np.float32)
    xs = np.arange(nx, dtype=np.float64) - shift[1]
    for r0 in range(0, ny, 256):
        r1 = min(r0 + 256, ny)
        xx, yy = np.meshgrid(xs, np.arange(r0, r1, dtype=np.float64) - shift[0])
        px, py = sw.wcs_world2pix(*out_wcs.wcs_pix2world(xx, yy, 0), 0)
        w = map_coordinates(valid, [py, px], order=1, cval=0.0)
        v = map_coordinates(src, [py, px], order=1, cval=0.0)
        with np.errstate(divide='ignore', invalid='ignore'):
            out[r0:r1] = np.where(w >= 0.5, v / w, np.nan)
    return out


def _mosaic_shift(ref, mov, size=1024):
    """(dy, dx) that `align_to_ref` would apply to `mov`, measured on the
    central `size` x `size` px; (0, 0) when too little overlaps."""
    ny, nx = ref.shape
    y0, x0 = max(0, (ny - size) // 2), max(0, (nx - size) // 2)
    r = ref[y0:y0 + size, x0:x0 + size]
    m = mov[y0:y0 + size, x0:x0 + size]
    if (np.isfinite(r) & np.isfinite(m)).mean() < 0.3:
        return 0.0, 0.0
    dy, dx, _ = _bounded_shift(r, m)
    return dy, dx


def _mosaic_rgb_name(mps, *, sca=None, clip=False) -> str:
    """'<label without the filter>_<fB-fG-fR>_rgb_mosaic.png' (or _scaNN);
    the three labels joined with '+' when they differ beyond the filter."""
    rest = [re.sub(r'_?filter_[^_]+', '', mps[ch].label)
            for ch in ('blue', 'green', 'red')]
    base = rest[0] if len(set(rest)) == 1 else '+'.join(rest)
    filters = '-'.join(mps[ch].filter.lower() for ch in ('blue', 'green', 'red'))
    tail = (f'sca{sca:02d}' if sca is not None
            else 'mosaic' + ('_scas' if clip else ''))
    return f'{base}_{filters}_rgb_{tail}.png'


def run_rgb_mosaic_dirs(dirs, *, sca=None, clip_to_scas=False, out_dir=None,
                        save_png=None, png_bin=None, save_fits=False):
    """RGB PNG from three roman-mosaic folders (`dirs` = {channel: path}).
    The blue mosaic's grid is the frame: green and red are resampled onto
    it through their WCS, then shifted by the residual offset measured by
    cross-correlation (as `align_to_ref`). Pixels missing in any channel
    are left black. `sca` / `clip_to_scas` as run_gray_mosaic_dir, using the
    blue mosaic's first exposure. `save_fits` also writes the three
    resampled channels (same binned grid) as FITS."""
    from PIL import ImageDraw
    from roman_mosaic import MosaicProducts, _auto_bin, _compass
    channels = ('blue', 'green', 'red')
    mps = {ch: MosaicProducts(dirs[ch]) for ch in channels}
    ref = mps['blue']
    box = ref.box_sca(sca) if sca is not None else ref.whole()
    b = png_bin or _auto_bin(box)
    layers = {}
    layers['blue'], wb = ref.load(b, box)
    for ch in ('green', 'red'):
        print(f'[rgb] resampling {ch} ({mps[ch].label}) onto the blue grid',
              file=sys.stderr)
        arr = _mosaic_onto(mps[ch], wb, layers['blue'].shape, b)
        dy, dx = _mosaic_shift(layers['blue'], arr)
        print(f'[rgb] {ch} residual shift (dy, dx) = ({dy:+.0f}, {dx:+.0f}) '
              f'px at bin {b}', file=sys.stderr)
        if dy or dx:
            arr = _mosaic_onto(mps[ch], wb, layers['blue'].shape, b,
                               shift=(dy, dx))
        layers[ch] = arr
    keep = np.logical_and.reduce([np.isfinite(layers[ch]) for ch in channels])
    if sca is not None or clip_to_scas:
        keep &= ref.outline_mask(keep.shape, b, box,
                                 scas=None if sca is None else [sca])
    for ch in channels:
        layers[ch][~keep] = np.nan
    print(f'[rgb] {keep.mean():.1%} of the frame has all three channels',
          file=sys.stderr)
    if not keep.any():
        raise RuntimeError('the three mosaics have no pixel in common')
    limits = _stretch_per_channel({ch: [layers[ch]] for ch in channels})

    base = (os.path.abspath(out_dir) if out_dir
            else os.path.dirname(ref.root))
    os.makedirs(base, exist_ok=True)
    if save_fits:
        hdr = wb.to_header()
        hdr['BUNIT'] = ref.units
        for ch in channels:
            path = os.path.join(base, f'{ch}_{mps[ch].label}_bin{b}.fits')
            write_fits(path, layers[ch], hdr)
    png = _resolve_png_path(save_png or _AUTO_PNG, base,
                            _mosaic_rgb_name(mps, sca=sca, clip=clip_to_scas))
    weights = _channel_weights(limits)
    head = ('RGB composite' + (f'  WFI{sca:02d} of the first B exposure'
                               if sca is not None else '')
            + '  (grid: B)')
    lines = [head]
    for ch, tag in (('red', 'R'), ('green', 'G'), ('blue', 'B')):
        m = mps[ch]
        lines.append(f'{tag}: {m.label}  {m.filter}  {m.n_exposures()} exp  '
                     f'weight {weights[ch]:.2f}')
    blue_title = ref.title(b, box).split('\n')
    lines += blue_title[1:]
    rgb = np.zeros(keep.shape + (3,), dtype=np.uint8)
    for idx, ch in enumerate(('red', 'green', 'blue')):
        lo, hi = limits[ch]
        rgb[:, :, idx] = 255 * _asinh_scale(layers[ch], lo, hi, 'asinh') + 0.5
        layers[ch] = None
    fs = 0.022 * rgb.shape[1]
    im, _, head_h = _with_title_band(np.flipud(rgb), '\n'.join(lines), fs,
                                     bg=(0, 0, 0), fill=(255, 255, 255))
    del rgb
    draw = ImageDraw.Draw(im)
    _compass(draw, wb.pixel_scale_matrix, 3.0 * fs, head_h + 3.0 * fs,
             1.8 * fs, fs, fill=(255, 255, 255))
    _draw_watermark(im, draw, fs * 5 / 12, fill=(_GRAY_LABEL,) * 3)
    _write_pil_png(im, png)
    print(f'[rgb] done (mosaics): {png}', file=sys.stderr)
    return png


def _resolve_png_path(p, base, auto_name):
    """None -> None; the --save-png sentinel -> auto_name in base;
    relative -> under base; absolute unchanged. Creates the parent."""
    if p is None:
        return None
    if p == _AUTO_PNG:
        p = auto_name
    path = p if os.path.isabs(p) else os.path.join(base, p)
    os.makedirs(os.path.dirname(path) or '.', exist_ok=True)
    return path


def _limit_value(text):
    """argparse type for one --*-limits value: a number, or 'auto' (None)."""
    if text.strip().lower() == 'auto':
        return None
    try:
        v = float(text)
    except ValueError:
        raise argparse.ArgumentTypeError(
            f'{text!r} is not a number or "auto"') from None
    if not np.isfinite(v):
        raise argparse.ArgumentTypeError(f'{text!r} is not finite')
    return v


def _main_mosaic_dirs(ap, args, mosaic_dirs):
    """main() for --mosaic-dir (gray) and --blue/--green/--red-mosaic."""
    rgb = any(mosaic_dirs.values())
    if rgb and not all(mosaic_dirs.values()):
        ap.error('--blue-mosaic / --green-mosaic / --red-mosaic must be '
                 'passed together')
    if rgb and (args.mosaic_dir or args.gray is not None):
        ap.error('--mosaic-dir / --gray is one grayscale mosaic; '
                 '--*-mosaic is RGB. Pick one.')
    for flag, val in (('--filters', args.filters), ('--blue', args.blue),
                      ('--green', args.green), ('--red', args.red),
                      ('--from-cache', args.from_cache),
                      ('--stack-dir', args.stack_dir),
                      ('--*-stack', args.blue_stack or args.green_stack
                       or args.red_stack),
                      ('--png-wcs', args.png_wcs),
                      ('--sky (set when roman-mosaic made the folder)',
                       args.sky)):
        if val:
            ap.error(f'{flag} does not apply with roman-mosaic folders')
    if args.save_fits and not rgb:
        ap.error('--save-fits applies with --*-mosaic (RGB) only')
    if args.png_bin is not None and args.png_bin < 1:
        ap.error('--png-bin must be >= 1')
    if args.sca is not None and args.mosaic:
        ap.error('--sca N or --mosaic, not both')
    save_png = None if args.save_png == _AUTO_PNG else args.save_png
    try:
        if rgb:
            run_rgb_mosaic_dirs(mosaic_dirs, sca=args.sca,
                                clip_to_scas=args.clip_to_scas,
                                out_dir=args.out_dir, save_png=save_png,
                                png_bin=args.png_bin,
                                save_fits=args.save_fits)
        else:
            run_gray_mosaic_dir(args.mosaic_dir, sca=args.sca,
                                clip_to_scas=args.clip_to_scas,
                                out_dir=args.out_dir, save_png=save_png,
                                png_bin=args.png_bin,
                                hi_pct=args.gray_hi_pct,
                                lo_sigma=args.gray_lo_sigma,
                                hi_mjysr=args.gray_hi or args.gray_hi_mjysr,
                                lo_mjysr=args.gray_lo,
                                stretch=args.gray_stretch,
                                no_phot=args.gray_no_phot)
    except (ValueError, FileNotFoundError) as e:
        raise SystemExit(f'[roman_color] {e}')


@roman_cmdlog.logged('roman-color')
def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument('--sca', type=int, default=None,
                    help='SCA number (1-18). Required unless --mosaic is set.')
    ap.add_argument('--mosaic', action='store_true',
                    help='Build the full 18-SCA color mosaic. Streams every '
                         'SCA in each of the three filters, aligns each SCA '
                         'independently (blue as pivot), writes per-SCA '
                         'aligned FITS, and loads one WCS-stitched RGB frame '
                         'into DS9 (unless --no-ds9). Add --save-png and/or '
                         '--save-fits for stitched file output.')
    ap.add_argument('--workers', type=int, default=None,
                    help='Concurrent SCA streams per filter (default 8; 4 '
                         'with --gray, which holds one full datamodel per '
                         'stream).')
    ap.add_argument('--program', type=int, default=None,
                    help='Global program ID inherited by all three layers '
                         '(override per-layer via the spec).')
    ap.add_argument('--l2-dir', dest='l2_dir', action='append', default=None,
                    metavar='PATH',
                    help='Pick the exposures from local L2 _cal.asdf files '
                         'instead of MAST: a folder (searched recursively), '
                         'a cal_files.txt list or one file; repeatable. '
                         "E.g. roman-l1-batch's <root>/<program>/l2. The "
                         'specs select among them as they would on MAST.')
    ap.add_argument('--pass', dest='pass_', type=int, default=None,
                    help='Global pass number inherited by all three layers.')
    ap.add_argument('--execution-plan', type=int, default=None,
                    help='Global execution-plan number.')
    ap.add_argument('--segment', type=int, default=None,
                    help='Global segment number.')
    ap.add_argument('--observation', type=int, default=None,
                    help='Global observation number inherited by all layers.')
    ap.add_argument('--visit', type=int, default=None,
                    help='Global visit number inherited by all layers.')
    ap.add_argument('--filters', default=None, metavar='BLUE,GREEN,RED',
                    help='Shorthand: three comma-separated filter names in '
                         'blue,green,red order (e.g. F062,F129,F213). '
                         'Synthesizes --blue filter=F062,exposure=N etc. '
                         'Requires --exposure (or exposure= in each spec). '
                         'Mutually exclusive with explicit --blue/--green/--red.')
    ap.add_argument('--exposure', default=None, metavar='N',
                    help='Global exposure number inherited by all three layers '
                         '(override per-layer via the spec). Required when '
                         '--filters is used. Accepts a list ("1,3,5") or '
                         'range ("1-4") to co-add those exposures same-SCA '
                         '(inverse-variance weighted, bad-pixel DQ bits '
                         'dropped; see roman-fits --stack-weight) before '
                         'display — streamed one exposure at a time so peak '
                         'RAM is independent of the stack depth.')
    ap.add_argument('--gray', default=None, metavar='FILTER|SPEC',
                    help='Grayscale mode: one exposure in one filter as a '
                         'full-resolution grayscale PNG titled like '
                         'roman-phot\'s image mosaics (visit, exposure, '
                         'filter, RA/DEC, start, ecl/gal l/b, pitch/roll). '
                         'A bare filter name (F062) uses --exposure; or '
                         'give a spec, e.g. filter=F062,exposure=4. With '
                         '--mosaic the 18 SCAs are tiled in the WFI '
                         'focal-plane layout; with --sca N one SCA. '
                         '--png-bin defaults to 1 here in both modes; '
                         '--save-png PATH sets the file name. PNG only: no '
                         'FITS, no DS9. Mutually exclusive with '
                         '--filters/--blue/--green/--red.')
    ap.add_argument('--gray-hi-pct', type=float, default=99.5,
                    metavar='P',
                    help='Upper stretch limit for --gray as the P-th '
                         'percentile of the streamed pixels (default 99.5). '
                         'Only used when a roman-phot summary CSV is found '
                         'and --gray-hi-mjysr is not given.')
    ap.add_argument('--gray-lo', type=float, default=None,
                    metavar='V',
                    help='Explicit low stretch limit for --gray in MJy/sr. '
                         'Overrides --gray-lo-sigma.')
    ap.add_argument('--gray-hi-mjysr', type=float, default=None,
                    metavar='V',
                    help='Override the --gray upper stretch limit with V '
                         'MJy/sr instead of using --gray-hi-pct.')
    ap.add_argument('--gray-hi', type=float, default=None,
                    metavar='V',
                    help='Explicit high stretch limit for --gray in MJy/sr. '
                         'Overrides --gray-hi-pct.')
    ap.add_argument('--gray-lo-sigma', type=float, default=1.0,
                    metavar='K',
                    help='Low stretch limit for --gray as bkg + K * bkg_rms '
                         '(default 1). Only used when a roman-phot summary '
                         'CSV is found and --gray-lo is not given.')
    ap.add_argument('--gray-stretch', default='asinh',
                    choices=('asinh', 'sqrt', 'log', 'midtone', 'linear'),
                    help='Intensity stretch for --gray (default asinh). '
                         'sqrt (gamma=0.5) and log lift the low end more, '
                         'exacerbating faint-source contrast. midtone = '
                         'midtones transfer function, 10%% of the range '
                         'maps to mid-gray.')
    ap.add_argument('--gray-no-phot', action='store_true',
                    help='Keep --gray data in native DN/s instead of converting '
                         'to MJy/sr. The stretch limits (--gray-lo/hi/hi-pct/'
                         'lo-sigma) must then be in DN/s. --gray-hi-mjysr is '
                         'ignored. Useful for debugging or comparing with '
                         'non-photometrically-calibrated reference images.')
    ap.add_argument('--red', default=None,
                    help='Red-layer spec, e.g. '
                         'observation=9,exposure=2  or  filter=F184,exposure=2')
    ap.add_argument('--green', default=None, help='Green-layer spec')
    ap.add_argument('--blue', default=None, help='Blue-layer spec')
    for ch in ('blue', 'green', 'red'):
        ap.add_argument(f'--{ch}-limits', nargs=2, type=_limit_value,
                        default=None, metavar=('LO', 'HI'),
                        help=f'Set the {ch} channel\'s stretch limits by '
                             'hand, in the image units (MJy/sr): LO maps to '
                             'black, HI to full colour. Either can be '
                             '"auto" to keep the automatic value (bkg - 1 '
                             'rms, bkg + {gain:g} rms; the log prints both '
                             'and the bkg/rms). Applies to every RGB mode: '
                             '--sca, --mosaic (one set for all 18 SCAs), '
                             '--from-cache, --*-stack, --*-mosaic, and the '
                             'DS9 frames. Changes the title\'s channel '
                             'weights.'.format(gain=GAIN_SIGMA[ch]))
    ap.add_argument('--out-dir', default=None,
                    help='Output directory for aligned FITS and PNGs. '
                         'Default: output_root from config.ini (see '
                         '--config), else current directory.')
    ap.add_argument('--config', default=None, metavar='PATH',
                    help='Path to config.ini (default: ~/config.ini then '
                         './config.ini). Sets output_root used when '
                         '--out-dir is not given.')
    add_clean_args(ap)
    ap.add_argument('--from-cache', action='store_true',
                    help='Skip MAST streaming + alignment; load the aligned '
                         'FITS files from --out-dir, then save/push as '
                         'requested.')
    ap.add_argument('--stack-dir', default=None, metavar='PATH',
                    help='(--gray only) Render a roman-fits --stack output '
                         'directory (sca_NN.fits files) as grayscale instead '
                         'of streaming from MAST. Pass --sca N or --mosaic. '
                         'PHOTMJSR from each stacked file is applied so the '
                         'stretch stays in MJy/sr. --exposure / --filters / '
                         'MAST filter args are ignored.')
    ap.add_argument('--blue-stack', default=None, metavar='PATH',
                    help='(RGB only) Load the blue channel from a roman-fits '
                         '--stack output directory instead of streaming. '
                         'Must be passed together with --green-stack and '
                         '--red-stack (all three channels come from stacks); '
                         'mutually exclusive with --filters/--blue/--green/'
                         '--red and --from-cache.')
    ap.add_argument('--green-stack', default=None, metavar='PATH',
                    help='(RGB only) Green-channel stack directory, see '
                         '--blue-stack.')
    ap.add_argument('--red-stack', default=None, metavar='PATH',
                    help='(RGB only) Red-channel stack directory, see '
                         '--blue-stack.')
    ap.add_argument('--mosaic-dir', default=None, metavar='PATH',
                    help='Grayscale PNG of a roman-mosaic folder (<label>/ '
                         'with tiles/) instead of streaming; implies --gray '
                         'and uses its stretch flags. Whole mosaic by '
                         'default (binned to stay under 8192 px unless '
                         '--png-bin); --sca N = the first exposure\'s SCA N '
                         'footprint at full resolution, gap-filled by the '
                         'other exposures. See --clip-to-scas. MAST filter '
                         'args are ignored; no DS9.')
    ap.add_argument('--blue-mosaic', default=None, metavar='PATH',
                    help='(RGB) Blue channel from a roman-mosaic folder; '
                         'pass with --green-mosaic and --red-mosaic. The '
                         'blue mosaic\'s grid is the frame: green and red '
                         'are resampled onto it by WCS, then cross-'
                         'correlated for a residual shift. Same --sca / '
                         '--png-bin / --clip-to-scas rules as --mosaic-dir; '
                         '--save-fits writes the three resampled channels. '
                         'PNG only, no DS9.')
    ap.add_argument('--green-mosaic', default=None, metavar='PATH',
                    help='(RGB) Green-channel roman-mosaic folder.')
    ap.add_argument('--red-mosaic', default=None, metavar='PATH',
                    help='(RGB) Red-channel roman-mosaic folder.')
    ap.add_argument('--clip-to-scas', action='store_true',
                    help='(--mosaic-dir / --*-mosaic) Blank everything '
                         'outside the SCA outlines of the (blue) mosaic\'s '
                         'first exposure: the native SCA layout, chip gaps '
                         'empty, dither edges cut. Needs the mosaic\'s '
                         'mosaic_footprint.csv (roman-mosaic writes it).')
    ap.add_argument('--save-png', nargs='?', const=_AUTO_PNG, default=None,
                    metavar='PATH',
                    help='Write an RGB PNG using the same '
                         'asinh stretch as the DS9 view. Works with or '
                         'without DS9, in both --sca and --mosaic modes. '
                         'PATH is absolute or relative to --out-dir; with '
                         'no PATH the name is built from the three channels '
                         '(visit fields, exposure, filters), e.g. '
                         'p01043_ep01_pass001_seg001_obs001-003-008_v001_'
                         'exp0004_f062-f129-f213_rgb_mosaic.png (or '
                         '..._rgb_sca07.png), in --out-dir, or in the '
                         'program folder when all channels share a program '
                         'and --out-dir is not given. With --mosaic the 18 SCAs are tiled in '
                         'the fixed WFI focal-plane layout (no reprojection) '
                         'unless --png-wcs is given. Titled with the three '
                         'exposures and their channel weights.')
    ap.add_argument('--png-bin', type=int, default=None, metavar='N',
                    help='Resolution of the --save-png image: block-average '
                         'N x N detector pixels into one PNG pixel. The PNG '
                         'is written pixel-exact (no figure/DPI resampling). '
                         '1 = full resolution (4088x4088 per SCA; the full '
                         'mosaic is then ~1.3 GB of RAM and a very large '
                         'PNG). Default: 1 with --sca, 4 with --mosaic.')
    ap.add_argument('--png-wcs', action='store_true',
                    help='(--mosaic only) With --save-png, reproject the '
                         'PNG onto a common north-up celestial grid instead '
                         'of the fixed focal-plane layout. Holds three '
                         'full-focal-plane arrays in RAM and pads the frame '
                         'with blank corners from the roll angle.')
    ap.add_argument('--save-fits', action='store_true',
                    help='(--mosaic only) Stitch each channel\'s 18 aligned '
                         'SCAs into one full-focal-plane image on a common '
                         'WCS and write it as plain uncompressed float32 '
                         'FITS: stitched_{red,green,blue}.fits in --out-dir '
                         '(see --fits-layout).')
    ap.add_argument('--fits-layout', choices=('split', 'mef', 'both'),
                    default='split',
                    help='(--save-fits) split: one stitched_{channel}.fits '
                         'per channel (default). mef: one stitched_rgb.fits '
                         'with RED/GREEN/BLUE extensions on the shared WCS, '
                         'which Pixel Clarity opens as an RGB composite. '
                         'both: write both.')
    ap.add_argument('--sky', choices=('match', 'keep'), default=None,
                    help='Focal-plane mosaics (--mosaic, also from '
                         '--*-stack / --stack-dir): match = add one offset '
                         'per SCA (and per channel) so every SCA\'s sky '
                         '(sigma-clipped median) sits at the median of the '
                         'SCA skies, as '
                         'roman-mosaic --sky match: no SCA-shaped steps or '
                         'colour tints, sources keep their MJy/sr above the '
                         'sky. keep = as calibrated. Default: match for '
                         '--gray, keep for RGB. The per-SCA aligned FITS '
                         'cache is always as calibrated; --save-fits and '
                         'the DS9 frames carry the matched data. Not used '
                         'with --sca N or roman-mosaic folders.')
    ap.add_argument('--no-ds9', action='store_true',
                    help='Skip the DS9 push entirely (both modes). Not '
                         'required just to get files: if DS9 is unavailable '
                         'after --save-png / --save-fits were written, the '
                         'run warns and exits cleanly anyway.')
    args = ap.parse_args()
    sky_given = args.sky is not None
    global L2_DIR
    L2_DIR = args.l2_dir

    for ch in ('blue', 'green', 'red'):
        lim = getattr(args, f'{ch}_limits')
        if lim is None:
            continue
        if args.gray is not None or args.mosaic_dir:
            ap.error(f'--{ch}-limits is for RGB; --gray uses '
                     '--gray-lo-sigma / --gray-hi-mjysr / --gray-hi-pct')
        lo, hi = lim
        if lo is not None and hi is not None and not hi > lo:
            ap.error(f'--{ch}-limits: LO ({lo:g}) must be below HI ({hi:g})')
        if lo is not None or hi is not None:
            CHANNEL_LIMITS[ch] = (lo, hi)

    mosaic_dirs = {'blue': args.blue_mosaic, 'green': args.green_mosaic,
                   'red': args.red_mosaic}
    global CLEANER
    CLEANER = cleaner_from_args(args, ap.error)
    if CLEANER is not None:
        # Every run path ends differently; the record of what was filled
        # must land whichever one this is.
        atexit.register(CLEANER.write_csv, args.out_dir or os.getcwd())
    if CLEANER is not None and (args.from_cache or args.mosaic_dir
                                or getattr(args, 'stack_dir', None)
                                or any(mosaic_dirs.values())
                                or args.blue_stack or args.green_stack
                                or args.red_stack):
        ap.error('--clean works on L2 files as they stream; give it to '
                 'roman-mosaic / roman-fits --stack, or rerun without '
                 '--from-cache')
    if args.mosaic_dir or any(mosaic_dirs.values()):
        _main_mosaic_dirs(ap, args, mosaic_dirs)
        return
    if args.clip_to_scas:
        ap.error('--clip-to-scas applies with --mosaic-dir / --*-mosaic')
    if args.sky is None:
        args.sky = 'match' if args.gray is not None else 'keep'
    if sky_given and args.sky == 'match' and args.sca is not None \
            and not args.mosaic:
        print('[rgb] --sky match: one SCA (--sca), nothing to match it to; '
              'shown as calibrated', file=sys.stderr)

    if args.gray is not None:
        if args.filters or args.blue or args.green or args.red:
            ap.error('--gray is mutually exclusive with '
                     '--filters/--blue/--green/--red')
        for flag, on in (('--from-cache', args.from_cache),
                         ('--save-fits', args.save_fits),
                         ('--png-wcs', args.png_wcs)):
            if on:
                ap.error(f'{flag} does not apply with --gray')
        if not args.mosaic and args.sca is None:
            ap.error('--gray needs --sca N or --mosaic')
        if args.png_bin is not None and args.png_bin < 1:
            ap.error('--png-bin must be >= 1')
        if args.stack_dir:
            global GRAY_STRETCH
            GRAY_STRETCH = args.gray_stretch
            run_gray_stack(
                args.stack_dir,
                sca=None if args.mosaic else args.sca,
                out_dir=args.out_dir, config=args.config,
                save_png=None if args.save_png == _AUTO_PNG
                else args.save_png,
                png_bin=args.png_bin or 1,
                hi_pct=args.gray_hi_pct,
                lo_sigma=args.gray_lo_sigma,
                hi_mjysr=args.gray_hi or args.gray_hi_mjysr,
                lo_mjysr=args.gray_lo,
                sky=args.sky,
                no_phot=args.gray_no_phot,
            )
            return
        gray = args.gray.strip()
        if '=' not in gray:
            if args.exposure is None:
                ap.error('--gray FILTER requires --exposure N')
            gray = f'filter={gray},exposure={args.exposure}'
        elif 'exposure=' not in gray and args.exposure is not None:
            gray += f',exposure={args.exposure}'
        spec = parse_spec(gray)
        for k, v in (('program', args.program), ('pass_', args.pass_),
                     ('execution_plan', args.execution_plan),
                     ('segment', args.segment),
                     ('observation', args.observation),
                     ('visit', args.visit)):
            if v is not None:
                spec.setdefault(k, v)
        GRAY_STRETCH = args.gray_stretch
        run_gray(spec, sca=None if args.mosaic else args.sca,
                 workers=args.workers or 4, out_dir=args.out_dir,
                 config=args.config,
                 save_png=None if args.save_png == _AUTO_PNG
                 else args.save_png,
                 png_bin=args.png_bin or 1,
                 hi_pct=args.gray_hi_pct,
                 lo_sigma=args.gray_lo_sigma,
                 hi_mjysr=args.gray_hi or args.gray_hi_mjysr,
                 lo_mjysr=args.gray_lo,
                 sky=args.sky,
                 no_phot=args.gray_no_phot)
        return

    stack_dirs = {'blue': args.blue_stack, 'green': args.green_stack,
                  'red': args.red_stack}
    use_stacks = any(stack_dirs.values())
    if use_stacks:
        if not all(stack_dirs.values()):
            ap.error('--blue-stack / --green-stack / --red-stack must be '
                     'passed together (one stack per channel).')
        for flag, val in (('--filters', args.filters), ('--blue', args.blue),
                          ('--green', args.green), ('--red', args.red),
                          ('--from-cache', args.from_cache)):
            if val:
                ap.error(f'{flag} is mutually exclusive with --*-stack')

    # --filters shorthand: synthesize --blue/--green/--red from filter names.
    if not use_stacks and args.filters is not None:
        if args.blue or args.green or args.red:
            ap.error('--filters is mutually exclusive with --blue/--green/--red')
        parts = [f.strip() for f in args.filters.split(',')]
        if len(parts) != 3:
            ap.error('--filters expects exactly three comma-separated filter names '
                     '(blue,green,red), e.g. F062,F129,F213')
        exp_n = args.exposure
        if exp_n is None:
            ap.error('--filters requires --exposure N')
        args.blue  = f'filter={parts[0]},exposure={exp_n}'
        args.green = f'filter={parts[1]},exposure={exp_n}'
        args.red   = f'filter={parts[2]},exposure={exp_n}'
    elif not use_stacks:
        if not (args.blue and args.green and args.red):
            ap.error('supply either --filters BLUE,GREEN,RED, all three of '
                     '--blue/--green/--red, or all three of '
                     '--blue-stack/--green-stack/--red-stack.')
        # --exposure without --filters: inject into any spec that lacks exposure=
        if args.exposure is not None:
            def _inject_exposure(spec_str, exp_n):
                if 'exposure=' not in spec_str:
                    return spec_str + f',exposure={exp_n}'
                return spec_str
            args.blue  = _inject_exposure(args.blue,  args.exposure)
            args.green = _inject_exposure(args.green, args.exposure)
            args.red   = _inject_exposure(args.red,   args.exposure)

    if not args.mosaic and args.sca is None:
        ap.error('either --sca N or --mosaic is required')
    if args.png_bin is not None and args.png_bin < 1:
        ap.error('--png-bin must be >= 1')
    png_bin = args.png_bin or (4 if args.mosaic else 1)

    if use_stacks:
        _run_rgb_from_stacks(
            stack_dirs, args, png_bin=png_bin,
        )
        return

    globals_ = {}
    for k, v in (('program', args.program), ('pass_', args.pass_),
                 ('execution_plan', args.execution_plan),
                 ('segment', args.segment),
                 ('observation', args.observation),
                 ('visit', args.visit)):
        if v is not None:
            globals_[k] = v

    def _merge(spec_str):
        spec = parse_spec(spec_str)
        # Per-layer values override the globals.
        return {**globals_, **spec}

    specs = {'blue': _merge(args.blue),
             'green': _merge(args.green),
             'red': _merge(args.red)}

    def _png_dir(out_dir_arg):
        """Base directory for auto-named PNGs: the program dir when a program
        number is shared across all three channels, else the FITS out_dir."""
        if out_dir_arg:
            return os.path.abspath(out_dir_arg)
        progs = {spec.get('program') for spec in specs.values()
                 if spec.get('program') is not None}
        if len(progs) == 1:
            prog = next(iter(progs))
            d = _default_out_dir(f'{int(prog):05d}', args.config)
            os.makedirs(d, exist_ok=True)
            return d
        # fall back: reuse whatever out_dir will be for this invocation
        if args.mosaic:
            return _default_out_dir(_spec_dir_name(specs) + '_mosaic', args.config)
        return _default_out_dir(_spec_dir_name(specs, sca=args.sca), args.config)

    if args.mosaic:
        out_dir = (os.path.abspath(args.out_dir) if args.out_dir
                   else _default_out_dir(_spec_dir_name(specs) + '_mosaic', args.config))
        os.makedirs(out_dir, exist_ok=True)
        print(f'[rgb] output dir: {out_dir}', file=sys.stderr)
        run_mosaic(
            specs, out_dir, workers=args.workers or 8,
            from_cache=args.from_cache,
            save_png=args.save_png,
            save_fits=args.save_fits,
            no_ds9=args.no_ds9,
            png_wcs=args.png_wcs,
            png_bin=png_bin,
            png_dir=_png_dir(args.out_dir) if args.save_png else None,
            fits_layout=args.fits_layout,
            sky=args.sky,
        )
        return

    if args.save_fits or args.png_wcs:
        ap.error('--save-fits and --png-wcs only apply with --mosaic')

    sca = args.sca
    out_dir = (os.path.abspath(args.out_dir) if args.out_dir
               else _default_out_dir(_spec_dir_name(specs, sca=sca), args.config))
    os.makedirs(out_dir, exist_ok=True)
    print(f'[rgb] output dir: {out_dir}', file=sys.stderr)
    png_dir = _png_dir(args.out_dir) if args.save_png else None

    layers = {}

    if args.from_cache:
        # For cache mode we need channel filenames — reconstruct from spec.
        # We don't know the actual filter name without streaming, so also
        # accept `filter=Fxxx` in the spec (optional).
        for channel, spec in specs.items():
            obs = int(spec.get('observation', 0))
            expn = int(spec['exposure'])
            filt = str(spec.get('optical_element',
                                spec.get('filter', 'UNKNOWN'))).upper()
            candidate = os.path.join(
                out_dir,
                cache_name(channel, {'obs': obs, 'exp': expn, 'filter': filt},
                           sca),
            )
            if not os.path.exists(candidate):
                # Fall back to glob: any file matching channel + sca.
                import glob
                pattern = os.path.join(
                    out_dir, f'{channel}_*_sca{sca:02d}.fits',
                )
                matches = sorted(glob.glob(pattern))
                if not matches:
                    raise FileNotFoundError(
                        f'--from-cache: no {channel} FITS matches {pattern}. '
                        f'Run without --from-cache to generate them.'
                    )
                candidate = matches[0]
            print(f'[rgb] loading {candidate}', file=sys.stderr)
            with fits.open(candidate) as hdul:
                data = np.asarray(hdul[0].data, dtype=np.float32)
                hdr = hdul[0].header
            layers[channel] = {'aligned': data, 'hdr': hdr,
                               'obs': obs, 'exp': expn, 'filter': filt,
                               'path': candidate}
        blue = layers['blue']
        png_path = _resolve_png_path(
            args.save_png, png_dir,
            _rgb_png_name({ch: lyr['path'] for ch, lyr in layers.items()},
                          sca=sca, specs=specs))
        if png_path:
            limits = _png_limits(layers)
            _sca_png(layers, limits, png_path, png_bin=png_bin,
                     title=_rgb_title({ch: lyr['path']
                                       for ch, lyr in layers.items()},
                                      limits, sca=sca))
        if not args.no_ds9:
            _push_ds9(_run_ds9, layers, blue, file_outputs=bool(png_path))
        print('[rgb] done (cache).', file=sys.stderr)
        return

    # Stream all three layers.
    for channel, spec in specs.items():
        data, hdr, filt, obs, expn, visit_id, exps = fetch_sca(spec, sca)
        layers[channel] = {'data': data, 'hdr': hdr, 'filter': filt,
                           'obs': obs, 'exp': expn, 'visit_id': visit_id,
                           'exps': exps}

    # Pure pixel-space alignment. Roman commissioning WCS isn't trustworthy
    # yet (the whole point of this stack is helping calibrate it), so we
    # DON'T reproject — every SCA n comes off the same detector at the same
    # 4088×4088 pixel grid, and the small dither between exposures shows up
    # as an integer-ish (dy, dx) shift we can measure directly.
    blue = layers['blue']
    blue['aligned'] = blue['data']

    for channel in ('green', 'red'):
        lyr = layers[channel]
        lyr['aligned'] = align_to_ref(lyr['data'], blue['aligned'],
                                      label=channel)

    # Write aligned FITS (all share the blue WCS header).
    for channel in ('red', 'green', 'blue'):
        lyr = layers[channel]
        path = os.path.join(out_dir, cache_name(channel, lyr, sca))
        write_fits(path, lyr['aligned'], blue['hdr'])

    # PNG before DS9, so a missing DS9 can't cost us the file.
    png_path = _resolve_png_path(
        args.save_png, png_dir,
        _rgb_png_name({ch: lyr['exps'] for ch, lyr in layers.items()},
                      sca=sca))
    if png_path:
        limits = _png_limits(layers)
        _sca_png(layers, limits, png_path, png_bin=png_bin,
                 title=_rgb_title({ch: lyr['exps']
                                   for ch, lyr in layers.items()},
                                  limits, sca=sca))
    pushed = False
    if not args.no_ds9:
        pushed = _push_ds9(_run_ds9, layers, blue,
                           file_outputs=bool(png_path))
    print(f'[rgb] done. FITS written to {out_dir}'
          f'{". RGB loaded in DS9" if pushed else ""}', file=sys.stderr)


if __name__ == '__main__':
    main()
