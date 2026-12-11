"""FITS + DS9 output layer for roman-mast-tools.

Builds on the streaming primitives in `roman_mast`. All entry points here
take a streamed `{sca: AsdfFile}` dict (i.e. what `DataResults.stream()`
returns) plus the originating `Exposure`, so streaming stays decoupled from
output — you can stream once and dispatch to disk *and* DS9, or reuse the
same in-memory data for something else entirely.

Public surface
--------------
    to_fits_files(af_dict, exposure, out_dir=None, compress=False, ...)
        Write one FITS file per SCA, with SIP-approximated WCS headers.

    to_ds9(af_dict, exposure, dq_overlay=True, catalog_paths=None, ...)
        Pipe every SCA into a single DS9 WCS mosaic frame via XPA, optionally
        with a DQ mask overlay and/or L4 catalog source overlays. No local
        files touched (except the temp parquet cache for catalogs).

    download_catalogs(exposure, missions, out_dir=None, ...)
        Fetch the per-SCA L4 catalog (`cat_sca`) parquet files for an
        exposure. Returns {sca: local_path or None}. Silently returns None
        for SCAs that don't have a catalog on MAST.

    mosaic_grid(tiles) / stitch_mosaic(tiles, common_wcs=None, ...)
        Derive one celestial grid covering a list of (array, WCS) tiles, and
        reproject + coadd them onto it as a single full-focal-plane image.

    write_mosaic_fits(path, mosaic, wcs, extra=None, compress=False, ...)
        Write one stitched mosaic as a plain (uncompressed by default)
        float32 FITS image with its celestial WCS.

    select_coadd_tiles(groups, skycells=None, near=None, ...)
    stitch_coadd_tiles(filenames, missions, bin=1, ...)
    write_coadd_png(image, wcs, path, title='')
        L3 visit coadds: pick skycell tiles from `DataResults.coadd_groups`,
        paste them onto their shared sky grid (exact TAN WCS, optional
        block-average), and render a north-up quick-look PNG.

Both are also exposed as convenience methods `DataResults.to_fits()` and
`DataResults.to_ds9()` in `roman_mast`, which do the stream + output in
one call.

Notes on the SIP WCS
--------------------
Roman ships a gwcs object per SCA. DS9 / astropy consume FITS headers only,
so we approximate gwcs → FITS SIP via `wcs.to_fits_sip(degree=sip_degree)`.
Default degree=4 is accurate to ~0.1 pixel across a Roman SCA, which is
plenty for DS9 mosaicking and typical analysis.
"""

from __future__ import annotations

import io
import os
import weakref
from typing import Any, Optional

import numpy as np
from astropy.io import fits
import roman_datamodels as rdm

from roman_mast import Exposure, _log, close_streams
import roman_cmdlog


# Side-channel storage for pre-computed SIP WCS headers. roman_datamodels
# now blocks setattr for private attributes other than _data/_read_tag, so
# we can't stash the header on the DataModel itself. A WeakKeyDictionary
# auto-cleans when the DataModel is garbage-collected.
_SIP_WCS_STORE: "weakref.WeakKeyDictionary" = weakref.WeakKeyDictionary()


def _sip_key(dm):
    # ImageModel uses __slots__ without __weakref__, so it can't be a weak
    # key itself (the store silently held nothing and MAST-mode catalogs
    # lost ra/dec). Key on the AsdfFile it wraps: same lifetime as the dm.
    return getattr(dm, '_asdf', None) or dm


def attach_sip_wcs(dm, header):
    """Record a pre-computed SIP header for ``dm`` (retrievable via get_sip_wcs)."""
    try:
        _SIP_WCS_STORE[_sip_key(dm)] = header
    except TypeError:
        _log(f"WARNING: cannot attach SIP WCS to {type(dm).__name__} "
             "(not weak-referenceable); ra/dec will be missing")


def get_sip_wcs(dm):
    """Return the SIP header previously attached with attach_sip_wcs, or None."""
    try:
        return _SIP_WCS_STORE.get(_sip_key(dm))
    except TypeError:
        return None


def _write_hdulist(hdul: fits.HDUList, path: str, *, overwrite: bool = True) -> None:
    """Write an HDUList to ``path`` as ONE sequential write of the whole file.

    Why not just ``hdul.writeto(path)``?  astropy writes the data section via
    ``ndarray.tofile()``, which dup()s the file descriptor, fwrite()s through
    the copy and then fclose()s it *before* astropy writes the FITS padding and
    closes the original fd.  On a POSIX disk that is harmless.  On an S3 bucket
    mounted with Mountpoint for Amazon S3 (RES's ``/science-*`` mounts) the
    close of the dup'd fd is a FUSE ``flush`` that COMPLETES the upload — the
    object is finalised and every later write/close on the original fd fails
    with ``[Errno 9] Bad file descriptor``.  Mountpoint also forbids random
    access, so anything that seeks/rewrites (e.g. checksum rewrites) breaks.

    Serialising to memory and pushing the bytes out with a single open/write/
    close (the same pattern pandas' ``to_csv`` uses, which works on these
    mounts) sidesteps all of that.  Cost: one file's worth of RAM (~67 MB per
    uncompressed SCA).
    """
    if os.path.exists(path):
        if not overwrite:
            raise FileExistsError(f"{path} exists (overwrite=False)")
        try:
            os.remove(path)
        except PermissionError as exc:
            # Mountpoint-S3 needs --allow-delete for unlink and --allow-overwrite
            # for O_TRUNC on an existing key; neither may be enabled on a RES mount.
            raise PermissionError(
                f"Cannot replace existing {path}: {exc}. If this is an S3 mount, "
                "the bucket was mounted without --allow-delete/--allow-overwrite; "
                "delete the object another way (aws s3 rm) or write to a new name."
            ) from exc
    buf = io.BytesIO()
    hdul.writeto(buf)
    with open(path, 'wb') as f:
        f.write(buf.getbuffer())


class SequentialFitsWriter:
    """Write a multi-extension FITS file one image HDU at a time, front to back.

    For files too big for `_write_hdulist`'s in-memory buffer (three ~0.8 GB
    stitched channels): headers and data go out through plain ``write`` calls
    on one file object, in row blocks, with no seeks and no dup'd descriptors,
    so it is safe on Mountpoint-S3 mounts and holds only one channel in RAM.

        with SequentialFitsWriter(path, primary_cards) as w:
            w.add_image(array, header)
    """

    _BLOCK = 2880

    def __init__(self, path: str, primary_cards: Optional[dict] = None, *, overwrite: bool = True):
        if os.path.exists(path):
            if not overwrite:
                raise FileExistsError(f"{path} exists (overwrite=False)")
            os.remove(path)
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
        self.path = path
        self._f = open(path, 'wb')
        primary = fits.PrimaryHDU()
        for key, val in (primary_cards or {}).items():
            primary.header[key] = val
        self._f.write(primary.header.tostring().encode('ascii'))

    def add_image(self, data, header: fits.Header, *, rows_per_write: int = 2048) -> None:
        data = np.asarray(data, dtype=np.float32)
        hdr = fits.ImageHDU(data=data, header=header).header  # fills XTENSION/BITPIX/NAXISn
        self._f.write(hdr.tostring().encode('ascii'))
        for r0 in range(0, data.shape[0], rows_per_write):
            self._f.write(data[r0:r0 + rows_per_write].astype('>f4').tobytes())
        pad = -data.nbytes % self._BLOCK
        if pad:
            self._f.write(b'\0' * pad)

    def close(self) -> None:
        if not self._f.closed:
            self._f.close()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()


# DQ bit flags sourced from roman_datamodels.dqflags.pixel — populated lazily
# so import-time failure in the flags module (rare) doesn't break the rest
# of roman_fits.
def _dq_flag_map() -> dict:
    """Return {flag_name: bit_value} from roman_datamodels.dqflags.pixel."""
    from roman_datamodels.dqflags import pixel
    return {f.name: int(f.value) for f in pixel if int(f.value) != 0}


# Default palette for --dq-flags: the four bits worth calling out visually.
# Order matters — first is drawn first (bottom of the stack).
_DQ_DEFAULT_PALETTE = [
    ('DO_NOT_USE',       'red'),
    ('SATURATED',        'orange'),
    ('JUMP_DET',         'green'),
    ('GW_AFFECTED_DATA', 'cyan'),
    ('HOT',              'magenta'),
]


def _parse_dq_flags_spec(spec: str) -> list:
    """Parse a --dq-flags spec into [(name, bit, color), ...].

    Accepted forms:
        'FLAG,FLAG,FLAG'                 → uses colors from _DQ_DEFAULT_PALETTE
        'FLAG:color,FLAG:color'          → explicit color per flag
        'default'                        → the full _DQ_DEFAULT_PALETTE

    Unknown flag names raise ValueError with the full valid list.
    """
    if spec is None or spec.strip().lower() == 'default':
        entries = list(_DQ_DEFAULT_PALETTE)
    else:
        entries = []
        default_colors = [c for _, c in _DQ_DEFAULT_PALETTE] + ['magenta', 'green', 'blue', 'white']
        for i, token in enumerate([t.strip() for t in spec.split(',') if t.strip()]):
            if ':' in token:
                name, color = token.split(':', 1)
                entries.append((name.strip(), color.strip()))
            else:
                color = default_colors[i] if i < len(default_colors) else 'white'
                entries.append((token, color))

    valid = _dq_flag_map()
    out = []
    for name, color in entries:
        if name not in valid:
            raise ValueError(
                f"Unknown DQ flag {name!r}. Valid flags: {', '.join(sorted(valid))}"
            )
        out.append((name, valid[name], color))
    return out


# Which array attributes we pre-fetch off the datamodel. Kept to the two
# arrays the current sinks actually consume:
#   - `data` → FITS ImageHDU pixels, DS9 science mosaic, CSV data stats
#   - `dq`   → DS9 mask overlay
# Add `err` / `var_poisson` / `var_rnoise` / `var_flat` here if a future
# sink wants uncertainty maps — each one is another ~17-67 MB per SCA
# (×18 SCAs), so we leave them out until something needs them.
_MATERIALIZE_ATTRS = ('data', 'dq', 'err')


def _materialize_dm(dm, extra_attrs=()) -> None:
    """Force-load a datamodel's big array attributes into in-memory ndarrays.

    Roman AsdfFiles stream lazily via fsspec + a MAST-issued pre-signed S3
    URL that expires after 60 s. If we return the dm and let a downstream
    sink read `dm.data` (or worse, `dm.data` *then* `dm.dq`, which live at
    different block offsets and re-fetch from S3) minutes later, that second
    fetch hits HTTP 403. Reading every array we care about here — while the
    URL is still fresh — makes the dm self-contained; sinks never re-hit S3.

    Writes materialized ndarrays back onto the dm in place when the model
    accepts it, so `dm.data` etc. keep working transparently. `extra_attrs`
    (e.g. ('dumo',) for roman-phot) are read too, for callers that need them.
    """
    for attr in tuple(_MATERIALIZE_ATTRS) + tuple(extra_attrs):
        try:
            arr = getattr(dm, attr, None)
        except (AttributeError, KeyError):
            continue
        if arr is None:
            continue
        try:
            materialized = np.asarray(arr[...])
        except Exception:
            continue  # Not an array-like attribute after all — skip.
        try:
            setattr(dm, attr, materialized)
        except Exception:
            # Datamodel refused the assignment (some fields are validated).
            # The read still populated fsspec's block cache, so subsequent
            # reads within the URL lifetime will hit the cache. This is
            # a best-effort belt-and-suspenders — the main win is the read.
            pass


def _stream_one_sca(sca: int, filename: str, missions, timings=None,
                    retries: int = 3, keep=None, extra_attrs=(), clean=None):
    """Worker: open one SCA, wrap it, materialize its arrays. Thread-safe.

    Returns (sca, dm) on success, (sca, None) on failure. Failures are
    logged here so the pool doesn't swallow them silently. If `timings` is a
    dict, per-step wall seconds (read_product/open/materialize/sip) land in it.

    Transient MAST failures (HTTP 400 Bad Request / 429 rate-limit / 5xx /
    fsspec's opaque FileNotFoundError wrapping any of those) are retried
    with exponential backoff. The default `retries=3` adds attempts at
    +2s, +4s, +8s on top of the first try.

    `keep(dm)`, if given, is called on the opened (not yet downloaded) dm;
    False closes it and returns (sca, None) without fetching the arrays.
    `extra_attrs` are materialized on top of _MATERIALIZE_ATTRS. `clean`: a
    `roman_clean.Cleaner`, run on the materialized dm (--clean).
    """
    import time
    t = {} if timings is None else timings

    def _attempt():
        t0 = time.perf_counter()
        af = missions.read_product(filename)
        t1 = time.perf_counter()
        dm = rdm.open(af)
        t2 = time.perf_counter()
        if keep is not None and not keep(dm):
            close_streams({sca: dm})
            return None
        _materialize_dm(dm, extra_attrs)
        t3 = time.perf_counter()
        t.update(read_product=t1 - t0, open=t2 - t1, materialize=t3 - t2)
        # Compute SIP WCS while the ASDF file is still open — gwcs.to_fits_sip
        # needs the live tree and will fail silently once the pre-signed URL
        # expires. roman_datamodels blocks setattr on private attrs, so stash
        # the header in a WeakKeyDictionary side-channel instead.
        try:
            from roman_view_sca import _compute_sip_wcs
            attach_sip_wcs(dm, _compute_sip_wcs(dm))
        except Exception as e:
            _log(f"WARNING: SIP WCS failed for SCA {sca:02d}: {type(e).__name__}: {e}")
            attach_sip_wcs(dm, None)
        t['sip'] = time.perf_counter() - t3
        if clean is not None:
            clean(dm, sca, filename, dumo='dumo' in extra_attrs)
        return dm

    last_exc = None
    for attempt in range(retries + 1):
        try:
            return sca, _attempt()
        except Exception as e:
            last_exc = e
            # 404 = the SCA file genuinely isn't on MAST (missing / not yet
            # processed). Not transient — retrying just wastes time.
            msg = str(e)
            if '404' in msg or 'Not Found' in msg:
                _log(f"SCA {sca:02d} ({filename}) not available on MAST "
                     f"(404); skipping without retry")
                return sca, None
            if attempt < retries:
                delay = 2.0 * (2 ** attempt)   # 2s, 4s, 8s
                _log(f"transient error streaming SCA {sca:02d} ({filename}) "
                     f"attempt {attempt + 1}/{retries + 1}: "
                     f"{type(e).__name__}: {e}; retrying in {delay:.0f}s")
                time.sleep(delay)
    _log(f"ERROR streaming SCA {sca:02d} ({filename}) after "
         f"{retries + 1} attempts: {type(last_exc).__name__}: {last_exc}")
    return sca, None


def stream_materialized(exposure: Exposure, missions, *, scas=None,
                        show_progress=True, max_workers: int = 8,
                        timings: Optional[dict] = None, extra_attrs=(),
                        clean=None) -> dict:
    """Stream every SCA of `exposure` in parallel and pre-load arrays inline.

    Like `roman_mast.stream_exposure`, but (a) interleaves the S3 open with
    an immediate array read per SCA — so no consumer downstream ever needs
    the (60 s) pre-signed URL again — and (b) fans the per-SCA reads out
    over a thread pool. Threads are the right shape here: each `read_product`
    call is a blocking-network-I/O read that releases the GIL, and MAST
    mints an independent pre-signed URL per request so there's nothing
    shared for the threads to contend on.

    Parameters
    ----------
    max_workers : int
        Concurrent SCA fetches. Default 8 — empirically saturates the
        per-connection bandwidth on the /home/mrizzo node without tripping
        S3 request throttling. Set to 1 to force sequential fetching if a
        machine is bandwidth-shared or you want deterministic ordering in
        logs.

    timings : dict, optional
        If given, filled with {sca: {read_product, open, materialize, sip}}
        wall seconds.

    clean : roman_clean.Cleaner, optional
        Run on every SCA as it arrives (--clean).

    Returns
    -------
    dict[int, DataModel]
        Mapping SCA integer → open roman_datamodels DataModel with its
        big arrays already resident in memory. A None value marks an SCA
        we failed to stream.
    """
    from concurrent.futures import ThreadPoolExecutor, as_completed

    try:
        from tqdm.auto import tqdm
    except ImportError:  # pragma: no cover
        def tqdm(iterable, **_):
            return iterable

    if scas is not None:
        wanted = set(int(s) for s in scas)
        pairs = [(s, f) for s, f in zip(exposure.scas, exposure.filenames)
                 if s in wanted]
        missing = wanted - {s for s, _ in pairs}
        if missing:
            _log(f"WARNING: exposure has no filenames for SCAs {sorted(missing)}")
    else:
        pairs = list(zip(exposure.scas, exposure.filenames))

    workers = max(1, min(max_workers, len(pairs)))
    _log(f"Streaming exposure visit_id={exposure.visit_id} "
         f"exp={exposure.exposure} ({len(pairs)} SCA files, "
         f"{workers} workers, materializing inline)")

    dm_dict: dict = {}
    if timings is not None:
        for sca, _ in pairs:
            timings[sca] = {}

    def _t(sca):
        return None if timings is None else timings[sca]

    if workers == 1:
        # Preserve the sequential codepath verbatim — one less thing to
        # debug when a machine misbehaves under threading.
        iterator = tqdm(pairs, desc="Streaming SCAs", disable=not show_progress)
        for sca, filename in iterator:
            _, dm = _stream_one_sca(sca, filename, missions, _t(sca),
                                    extra_attrs=extra_attrs, clean=clean)
            dm_dict[sca] = dm
        return dm_dict

    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures = [
            pool.submit(_stream_one_sca, sca, filename, missions, _t(sca),
                        extra_attrs=extra_attrs, clean=clean)
            for sca, filename in pairs
        ]
        iterator = tqdm(
            as_completed(futures), total=len(futures),
            desc="Streaming SCAs", disable=not show_progress,
        )
        for fut in iterator:
            sca, dm = fut.result()
            dm_dict[sca] = dm

    # Return in SCA order so downstream logs/CSV rows come out ascending.
    return {sca: dm_dict[sca] for sca in sorted(dm_dict)}


# ---------------------------------------------------------------------------
# Same-SCA stack across N exposures (memory-efficient coadd)
# ---------------------------------------------------------------------------


# DQ handling shared by both stacks (this one and roman_stack's reprojected
# stack). Bits from roman_datamodels.dqflags.pixel.
#
# STACK_BAD_BITS: zero weight. Isolated pixels whose value is often wrong,
# not just noisy. On 1031 EP3 (two repeats, SCA 1), pixels carrying only
# HOT, DEAD or NO_LIN_CORR sit > 5σ off their neighbours 30–65 % of the
# time, WARM 5 %, NO_GAIN_VALUE 2 %, UNRELIABLE_SLOPE 1.2 % (clean 0.1 %);
# NONLINEAR / NO_FLAT_FIELD / UNRELIABLE_FLAT come with DEAD.
#
# STACK_JUMP_BITS: a tie-break weight, so any unflagged exposure wins. Where
# every exposure has the pixel jump-flagged the flagged values are averaged
# rather than dropped: that is the core of nearly every bright star (22 of
# the 32 brightest star peaks on that SCA), which interpolation erased.
#
# Every other bit counts as clean. GW_AFFECTED_DATA (a 15–99 column band
# the full height of the SCA), PERSISTENCE, LOW_QE and OTHER_BAD_PIXEL come
# from static maps (the same pixels in every exposure) and their values
# match clean pixels between repeats, so masking them only cut holes that a
# same-pointing or slightly dithered stack had to interpolate over.
STACK_BAD_BITS = (
    1             # DO_NOT_USE
    | 8           # DROPOUT
    | 512         # NON_SCIENCE
    | 1024        # DEAD
    | 2048        # HOT
    | 4096        # WARM
    | 65536       # NONLINEAR
    | 131072      # BAD_REF_PIXEL
    | 262144      # NO_FLAT_FIELD
    | 524288      # NO_GAIN_VALUE
    | 1048576     # NO_LIN_CORR
    | 16777216    # UNRELIABLE_SLOPE
    | 33554432    # UNRELIABLE_FLAT
    | 2147483648  # REFERENCE_PIXEL
)
STACK_JUMP_BITS = 4   # JUMP_DET
# Weight factor for jump-flagged pixels. Small enough that a cosmic ray of
# 1e4 DN/s next to one clean exposure shifts it by ~1e-6 DN/s, large enough
# for float32 accumulators.
STACK_JUMP_WEIGHT = 1e-10


# Set by roman-mosaic --saturated-as-jump: SATURATED (DQ 2) pixels join the
# jump class (STACK_JUMP_WEIGHT, a tie-breaker) instead of full weight, so a
# cosmic ray romancal flagged SATURATED loses to any clean exposure, while a
# star core saturated in every exposure still gets a value.
SATURATED_AS_JUMP = False


def stack_dq_classes(dq, data):
    """(bad, jump) boolean masks for one input of a stack.

    `bad`: a STACK_BAD_BITS bit or non-finite data (zero weight).
    `jump`: a STACK_JUMP_BITS bit and not bad (STACK_JUMP_WEIGHT).

    The two 16x16 guide-window corner blocks (`roman_clean.GW_CORNER_BOXES`,
    padded to detector [8:36]) are always bad on a full 4088² SCA: DQ flags
    them only GW_AFFECTED_DATA, and one per SCA holds junk ±300–6000 DN/s
    about 4 px off the flag (notes/gw_corner_blocks_1084_f129_2026-12-01.md).
    """
    bad = ~np.isfinite(data)
    if bad.shape == (4088, 4088):
        from roman_clean import gw_corner_mask
        bad |= gw_corner_mask(bad.shape)
    if dq is None:
        return bad, np.zeros_like(bad)
    dq = np.asarray(dq).astype(np.uint32, copy=False)
    bad |= (dq & np.uint32(STACK_BAD_BITS)) != 0
    bits = STACK_JUMP_BITS | (2 if SATURATED_AS_JUMP else 0)
    jump = ((dq & np.uint32(bits)) != 0) & ~bad
    return bad, jump


def stack_exposures_same_sca(
    exposures,
    missions,
    *,
    scas=None,
    max_workers: int = 8,
    weight: str = 'ivar',
    show_progress: bool = True,
    interpolate: bool = True,
    interp_sigma: float = 1.0,
    destripe=None,
    clean=None,
) -> dict:
    """Stack N exposures by same-SCA — streams one exposure at a time.

    Each exposure's SCAs are streamed in parallel (via `stream_materialized`),
    folded into per-SCA running sum/weight accumulators, then released before
    the next exposure is streamed. Peak RAM ≈ one exposure's dm_dict (~1.5 GB
    for 18 SCAs) + the accumulators (~0.9 GB per SCA set × 2 for data +
    weight), independent of N.

    Weighting:
      - 'ivar'   : weight = 1 / err² where err > 0; else 0.
                   Falls back to 'uniform' for any SCA whose `err` is missing.
      - 'uniform': weight = 1. Combine = plain mean.
    Either way, STACK_BAD_BITS pixels get weight 0 and JUMP_DET pixels
    STACK_JUMP_WEIGHT × the weight (see `stack_dq_classes`); other DQ bits
    don't change the weight. Pixels with weight 0 in every exposure are
    interpolated from their neighbours (`interpolate`).

    `destripe`: None, or keyword arguments for `roman_destripe.row_offsets`;
    each input SCA's row stripes are then subtracted before it is added.

    Returns {sca: carrier_dm} where carrier_dm is the first contributing
    exposure's DataModel with `.data` replaced by the stacked image and
    `.dq` replaced by 0 where the stack has a value, JUMP_DET where only
    jump-flagged values went in, else the bitwise OR of all contributors'
    DQ. SIP WCS header on the carrier is left intact (taken from the first
    exposure) so downstream sinks (`to_fits_files`, `to_ds9`) consume it
    unchanged.
    """
    exposures = list(exposures)
    if not exposures:
        raise ValueError("stack_exposures_same_sca: no exposures given")

    if weight not in ('ivar', 'uniform'):
        raise ValueError(f"weight must be 'ivar' or 'uniform', got {weight!r}")

    _log(f"Stacking {len(exposures)} exposure(s) same-SCA "
         f"(weight={weight}, max_workers={max_workers})")

    # Accumulators keyed by SCA.
    sum_wd: dict = {}         # Σ w·data           (float64)
    sum_w: dict = {}          # Σ w                (float64)
    n_contrib: dict = {}      # count of exposures that contributed per SCA
    n_clean: dict = {}        # per-pixel count of unflagged exposures (int16)
    dq_or: dict = {}          # bitwise-OR of input DQs (int32), for provenance
    carrier: dict = {}        # first contributing dm per SCA (kept until end)

    for i, exp in enumerate(exposures):
        _log(f"  [{i + 1}/{len(exposures)}] visit_id={exp.visit_id} "
             f"exp={exp.exposure}")
        dm_dict = stream_materialized(
            exp, missions, scas=scas, max_workers=max_workers,
            show_progress=show_progress, clean=clean,
        )
        try:
            for sca, dm in dm_dict.items():
                if dm is None:
                    continue
                try:
                    data = np.asarray(dm.data[...], dtype=np.float64)
                except Exception as e:
                    _log(f"  SCA {sca:02d}: no data on exposure "
                         f"{exp.visit_id}/{exp.exposure}: {e}")
                    continue
                try:
                    dq = np.asarray(dm.dq[...])
                except (AttributeError, KeyError):
                    dq = np.zeros_like(data, dtype=np.int32)
                # STACK_BAD_BITS → weight 0, JUMP_DET → STACK_JUMP_WEIGHT
                # (any unflagged exposure wins; if every exposure is
                # jump-flagged, their values are averaged). Every other bit
                # (GW_AFFECTED_DATA, PERSISTENCE, …) is a normal pixel.
                bad, jump = stack_dq_classes(dq, data)
                good = ~bad
                if destripe is not None:
                    from roman_destripe import log_stripes, row_offsets
                    off, info = row_offsets(data, good & ~jump, **destripe)
                    data -= off[:, None]
                    log_stripes(f"{exp.visit_id}/{exp.exposure} SCA {sca:02d}",
                                info)

                w = None
                if weight == 'ivar':
                    try:
                        err = np.asarray(dm.err[...], dtype=np.float64)
                        with np.errstate(divide='ignore', invalid='ignore'):
                            w = np.where((err > 0) & np.isfinite(err),
                                         1.0 / (err * err), 0.0)
                    except (AttributeError, KeyError):
                        w = None
                if w is None:
                    w = np.ones_like(data)
                w = np.where(bad, 0.0, np.where(jump, w * STACK_JUMP_WEIGHT, w))

                if sca not in sum_wd:
                    sum_wd[sca] = np.zeros_like(data, dtype=np.float64)
                    sum_w[sca] = np.zeros_like(data, dtype=np.float64)
                    n_contrib[sca] = 0
                    n_clean[sca] = np.zeros(data.shape, dtype=np.int16)
                    dq_or[sca] = np.zeros_like(dq, dtype=np.int32)
                    # Keep this exposure's dm as the WCS/header carrier.
                    # We detach it from dm_dict so close_streams below won't
                    # free the AsdfFile out from under us — materialize_dm
                    # already copied .data into a numpy array, so the dm is
                    # self-contained for subsequent header reads.
                    carrier[sca] = dm
                    dm_dict[sca] = None  # don't close this one

                # np.where to zero out NaN contributions before adding so a
                # non-finite data pixel doesn't poison the running sum via
                # 0*NaN = NaN.
                clean_data = np.where(good, data, 0.0)
                sum_wd[sca] += w * clean_data
                sum_w[sca] += w
                n_contrib[sca] += 1
                # Per-pixel tally of exposures that are neither bad nor
                # jump-flagged; 0 marks pixels the stack took from jump-flagged
                # values only (they keep JUMP_DET in the output DQ).
                n_clean[sca] += (good & ~jump).astype(np.int16)
                dq_or[sca] |= dq.astype(np.int32)
        finally:
            close_streams(dm_dict)

    # Finalize: write stacked data+dq back onto the carrier dms.
    stacked: dict = {}
    for sca in sorted(carrier):
        with np.errstate(divide='ignore', invalid='ignore'):
            data = np.where(sum_w[sca] > 0,
                            sum_wd[sca] / sum_w[sca], np.nan)
        data = data.astype(np.float32)
        # Interpolate only where nothing contributed: STACK_BAD_BITS (or
        # non-finite) in every exposure. Before, any DQ bit in every exposure
        # counted, which filled the 47-column GW_AFFECTED_DATA band (static,
        # so flagged in every exposure of a same-pointing stack) from its
        # edges.
        bad = sum_w[sca] <= 0
        n_bad = int(np.sum(bad))
        if interpolate and n_bad:
            try:
                from astropy.convolution import (Gaussian2DKernel,
                                                 interpolate_replace_nans)
                data = np.where(bad, np.nan, data).astype(np.float32)
                kernel = Gaussian2DKernel(x_stddev=interp_sigma)
                # Gaussian σ=1 → 9x9 default kernel; iterate twice so clumps
                # of ≥5-pixel bad regions still fill in from neighbors.
                data = interpolate_replace_nans(data, kernel)
                remaining = int(np.sum(~np.isfinite(data)))
                if remaining:
                    data = interpolate_replace_nans(data, kernel)
                    remaining = int(np.sum(~np.isfinite(data)))
                data = data.astype(np.float32)
                _log(f"  SCA {sca:02d}: interpolated over {n_bad:,} / "
                     f"{data.size:,} pixels ({n_bad / data.size * 100:.2f}%)"
                     + (f"; {remaining:,} still NaN (isolated clumps)"
                        if remaining else ""))
            except ImportError:
                _log("WARNING: astropy.convolution unavailable; leaving "
                     f"{n_bad:,} bad pixels as NaN on SCA {sca:02d}")
        elif n_bad:
            frac = n_bad / data.size
            _log(f"  SCA {sca:02d}: {n_bad:,} / {data.size:,} pixels "
                 f"({frac*100:.2f}%) flagged bad → NaN (interpolate=False)")
        # Final DQ: 0 where some exposure was neither bad nor jump-flagged
        # (n_clean > 0) or where interpolation filled the pixel; JUMP_DET
        # where only jump-flagged values went in; the OR of the input DQ
        # bits where the pixel is still NaN.
        dq_final = np.where(
            n_clean[sca] > 0, 0,
            np.where(~bad, STACK_JUMP_BITS,
                     np.where(np.isfinite(data), 0, dq_or[sca]))
        ).astype(np.int32)

        dm = carrier[sca]
        try:
            dm.data = data
        except Exception:
            pass
        try:
            dm.dq = dq_final
        except Exception:
            pass
        stacked[sca] = dm

    _log(f"Stacked {len(stacked)} SCA(s) over {len(exposures)} exposure(s) "
         f"(contrib range: "
         f"{min(n_contrib.values()) if n_contrib else 0}–"
         f"{max(n_contrib.values()) if n_contrib else 0})")
    return stacked


# ---------------------------------------------------------------------------
# Coadd mosaic streaming
# ---------------------------------------------------------------------------

def _stream_one_coadd(filename: str, missions) -> tuple:
    """Worker: open one coadd tile, materialize arrays. Thread-safe.

    Returns (filename, dm) on success, (filename, None) on failure.
    """
    def _attempt():
        dm = rdm.open(missions.read_product(filename))
        _materialize_dm(dm)
        return dm
    return filename, _retry_stream(f"coadd {filename}", _attempt)


def stream_coadd(
    filenames,
    missions,
    *,
    show_progress: bool = True,
    max_workers: int = 8,
) -> dict:
    """Stream coadd mosaic tile files in parallel, materializing arrays inline.

    Like `stream_materialized` for SCAs, but operates on a flat list of coadd
    filenames (``_coadd.asdf``) rather than a per-SCA Exposure structure. Each
    file is opened, wrapped into a roman_datamodels DataModel, and has its big
    arrays pre-loaded so no downstream sink ever re-hits the 60 s pre-signed
    S3 URL.

    Parameters
    ----------
    filenames : list of str
        Coadd filenames to stream (e.g. from ``DataResults.filenames`` when
        ``kinds='coadd'`` was used).
    missions : MastMissions
        Authenticated session (e.g. ``res.missions``).
    show_progress : bool
        Show a tqdm progress bar. Default True.
    max_workers : int
        Concurrent tile fetches. Default 8.

    Returns
    -------
    dict[str, DataModel]
        Mapping filename → open DataModel with arrays resident in memory.
        A None value marks a tile that failed to stream.
    """
    from concurrent.futures import ThreadPoolExecutor, as_completed

    try:
        from tqdm.auto import tqdm
    except ImportError:  # pragma: no cover
        def tqdm(iterable, **_):
            return iterable

    filenames = list(filenames)
    workers = max(1, min(max_workers, len(filenames)))
    _log(f"Streaming {len(filenames)} coadd tile(s) "
         f"({workers} workers, materializing inline)")

    dm_dict: dict = {}

    if workers == 1:
        iterator = tqdm(filenames, desc="Streaming coadd tiles",
                        disable=not show_progress)
        for filename in iterator:
            _, dm = _stream_one_coadd(filename, missions)
            dm_dict[filename] = dm
        return dm_dict

    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures = [
            pool.submit(_stream_one_coadd, filename, missions)
            for filename in filenames
        ]
        iterator = tqdm(
            as_completed(futures), total=len(futures),
            desc="Streaming coadd tiles", disable=not show_progress,
        )
        for fut in iterator:
            filename, dm = fut.result()
            dm_dict[filename] = dm

    # Preserve input order.
    return {fn: dm_dict[fn] for fn in filenames if fn in dm_dict}


def _build_coadd_header(dm, sip_degree: int) -> fits.Header:
    """Return a FITS header for one coadd tile — SIP WCS + metadata keywords.

    Mirrors `_build_sca_header` but without SCA-specific fields. L3 skycell
    tiles get their exact TAN grid (no SIP fit needed); anything else falls
    back to the SIP approximation or a standard FITS WCS.
    """
    wcs = getattr(getattr(dm, 'meta', None), 'wcs', None)
    grid = _coadd_grid(dm) if wcs is not None else None
    if grid is not None:
        hdr = _grid_wcs(grid['params'], 1, *grid['origin']).to_header()
    elif wcs is not None and hasattr(wcs, 'to_fits_sip'):
        try:
            bb = getattr(wcs, 'bounding_box', None)
            hdr = wcs.to_fits_sip(bounding_box=bb, degree=sip_degree)
        except Exception:
            hdr = fits.Header()
    elif wcs is not None and hasattr(wcs, 'to_header'):
        hdr = wcs.to_header()
    else:
        hdr = fits.Header()

    for src, dest, comment in _META_KEYWORDS:
        try:
            val = dm.meta
            for attr in src.split('.'):
                val = getattr(val, attr)
            hdr[dest] = (str(val), comment)
        except AttributeError:
            pass

    if grid is not None:
        meta = _coadd_tile_meta(dm)
        hdr['BUNIT'] = ('MJy/sr', 'L3 coadd surface brightness')
        for key, card, comment in (
                ('skycell', 'SKYCELL', 'Roman skycell name'),
                ('filter', 'FILTER', 'Optical element'),
                ('time_first', 'DATE-BEG', 'First input exposure'),
                ('time_last', 'DATE-END', 'Last input exposure'),
                ('max_exptime', 'MAXEXPT', 'Max per-pixel exposure time [s]')):
            if key in meta:
                v = meta[key]
                hdr[card] = (float(v) if key == 'max_exptime' else str(v), comment)
        hdr['NINPUTS'] = (len(meta.get('members', [])), 'L2 input files')
    return hdr


def to_fits_files_coadd(
    dm_dict: dict,
    *,
    out_dir: Optional[str] = None,
    compress: bool = False,
    sip_degree: int = 4,
    overwrite: bool = True,
) -> str:
    """Write each coadd tile to its own FITS file.

    Parameters
    ----------
    dm_dict : dict[str, DataModel]
        Mapping filename → DataModel, as returned by `stream_coadd`.
    out_dir : str, optional
        Output directory. Defaults to ``coadd_fits/`` in the cwd.
    compress : bool
        RICE_1 tile-compressed ``.fits.fz`` if True. Default False.
    sip_degree : int
        SIP polynomial degree for the gwcs → FITS approximation. Default 4.
    overwrite : bool
        Overwrite existing files. Default True.

    Returns
    -------
    str
        The output directory path.
    """
    if out_dir is None:
        out_dir = 'coadd_fits'
    os.makedirs(out_dir, exist_ok=True)
    ext = 'fits.fz' if compress else 'fits'

    _log(f"Writing coadd FITS files → {out_dir}/  "
         f"(compress={compress}, sip_degree={sip_degree})")

    written = 0
    for filename, dm in dm_dict.items():
        if dm is None:
            _log(f"  {filename}: no data, skipping")
            continue

        data = np.asarray(dm.data[...]).astype(np.float32)
        hdr = _build_coadd_header(dm, sip_degree)

        stem = os.path.basename(filename)
        for suffix in ('.asdf', '.fits'):
            if stem.endswith(suffix):
                stem = stem[:-len(suffix)]
        out_path = os.path.join(out_dir, f'{stem}.{ext}')

        if compress:
            comp = fits.CompImageHDU(
                data=data, header=hdr,
                compression_type='RICE_1', tile_shape=(256, 256),
            )
            hdul = fits.HDUList([fits.PrimaryHDU(), comp])
        else:
            hdul = fits.HDUList([fits.PrimaryHDU(data=data, header=hdr)])

        _write_hdulist(hdul, out_path, overwrite=overwrite)
        size_mb = os.path.getsize(out_path) / 1e6
        _log(f"  {stem}: wrote {out_path}  "
             f"({data.shape[0]}x{data.shape[1]}, {size_mb:.0f} MB)")
        written += 1

    _log(f"Wrote {written} coadd FITS file(s) in {out_dir}/")
    _log(f"  Open in DS9:  ds9 -mosaic {out_dir}/*.{ext}")
    return out_dir


# ---------------------------------------------------------------------------
# Stitched mosaic — many tiles → one image on a common celestial grid
# ---------------------------------------------------------------------------

def _wcs_tiles(tiles) -> list:
    """Normalize [(array, WCS | fits.Header)] → [(float32 array, WCS)]."""
    from astropy.wcs import WCS
    out = [
        (np.asarray(arr, dtype=np.float32),
         w if isinstance(w, WCS) else WCS(w))
        for arr, w in tiles
    ]
    if not out:
        raise ValueError("no tiles given")
    return out


def mosaic_grid(tiles) -> tuple:
    """Return (common_wcs, shape_out): the smallest celestial grid covering
    every tile. Cheap (no reprojection) — call once, then feed the pair to
    `stitch_mosaic` for each channel/layer that must share the grid."""
    from reproject.mosaicking import find_optimal_celestial_wcs
    common_wcs, shape_out = find_optimal_celestial_wcs(_wcs_tiles(tiles))
    _log(f"stitch grid: shape={tuple(shape_out)} "
         f"CRVAL=({common_wcs.wcs.crval[0]:.6f}, "
         f"{common_wcs.wcs.crval[1]:.6f})")
    return common_wcs, shape_out


def stitch_mosaic(
    tiles,
    *,
    common_wcs=None,
    shape_out=None,
    combine_function: str = 'mean',
) -> tuple:
    """Reproject `tiles` onto one celestial WCS and coadd them into one image.

    Unlike the per-SCA / per-tile writers above, which keep every detector as
    its own HDU and let DS9 do the stitching at display time, this produces a
    single full-focal-plane array — what you want for a plain image on disk.

    Parameters
    ----------
    tiles : list of (ndarray, WCS | fits.Header)
        Input images with their celestial WCS. A FITS header (e.g. the SIP
        header from `_build_sca_header`) is wrapped with `astropy.wcs.WCS`.
    common_wcs, shape_out : optional
        Output grid. Omit both to have `find_optimal_celestial_wcs` derive
        the smallest grid that covers every tile. Pass the pair returned by
        a previous call to put several channels on the *same* grid.
    combine_function : str
        How overlapping tiles are combined (`reproject_and_coadd` option).

    Returns
    -------
    (mosaic, footprint, common_wcs, shape_out)
        `mosaic` is float32 with NaN where no tile contributed.
    """
    # reproject is a declared dependency, but importing it pulls in a lot
    # (dask, scipy) — keep it off the import path of the plain FITS/DS9 sinks.
    from reproject import reproject_interp
    from reproject.mosaicking import reproject_and_coadd

    inputs = _wcs_tiles(tiles)
    if common_wcs is None or shape_out is None:
        common_wcs, shape_out = mosaic_grid(inputs)

    mosaic, footprint = reproject_and_coadd(
        inputs, common_wcs, shape_out=shape_out,
        reproject_function=reproject_interp,
        combine_function=combine_function,
    )
    mosaic = np.asarray(mosaic, dtype=np.float32)
    # reproject_and_coadd zero-fills uncovered pixels; NaN is the honest
    # value there and keeps sigma-clipped stats downstream from seeing a
    # spurious spike at 0.
    mosaic[footprint == 0] = np.nan
    return mosaic, footprint, common_wcs, shape_out


def write_mosaic_fits(
    path: str,
    mosaic,
    wcs,
    *,
    extra: Optional[dict] = None,
    compress: bool = False,
    overwrite: bool = True,
) -> str:
    """Write one stitched mosaic to `path` as a float32 FITS image.

    Default is a plain PrimaryHDU — no tile compression — so the file
    round-trips bit-for-bit and loads in anything that reads FITS.
    `compress=True` mirrors `to_fits_files` (RICE_1, 256×256 tiles) for
    the cases where disk space matters more than fidelity.

    Parameters
    ----------
    wcs : astropy.wcs.WCS | fits.Header
        Celestial WCS of `mosaic` (the `common_wcs` from `stitch_mosaic`).
    extra : dict, optional
        Additional header cards, ``{KEYWORD: value}`` or
        ``{KEYWORD: (value, comment)}``.
    """
    from astropy.wcs import WCS

    hdr = wcs.to_header() if isinstance(wcs, WCS) else fits.Header(wcs)
    for key, val in (extra or {}).items():
        hdr[key] = val

    data = np.asarray(mosaic, dtype=np.float32)
    if compress:
        hdul = fits.HDUList([
            fits.PrimaryHDU(),
            fits.CompImageHDU(data=data, header=hdr,
                              compression_type='RICE_1',
                              tile_shape=(256, 256)),
        ])
    else:
        hdul = fits.HDUList([fits.PrimaryHDU(data=data, header=hdr)])

    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    _write_hdulist(hdul, path, overwrite=overwrite)
    size_mb = os.path.getsize(path) / 1e6
    _log(f"wrote {path}  ({data.shape[0]}x{data.shape[1]}, {size_mb:.0f} MB, "
         f"{'RICE_1' if compress else 'uncompressed'})")
    return path


# ---------------------------------------------------------------------------
# L3 visit coadds — pick skycell tiles, stitch them, quick-look PNG
# ---------------------------------------------------------------------------
#
# A visit coadd on MAST is ~100 skycell tiles (5000x5000 px, 0.055"/px,
# MJy/sr), not one image. Tiles of one projection cell share a TAN pixel
# grid and overlap by 200 px, so a stitched view is an integer-offset paste
# — no resampling. Tiles from a second projection cell (a visit straddling
# a cell edge) are reprojected onto the first cell's grid.

_SKYCELL_NPIX = 5000
_SKYCELL_HALF_DEG = 0.5 * _SKYCELL_NPIX * 0.055 / 3600.0
# Memory budget for one stitched view (binned tiles + canvas). The dev
# container has ~4 GB free; a whole visit at bin 1 would be ~10 GB.
_COADD_MAX_GB = 2.5


def _tile_covers(tile, ra, dec, radius_deg=0.0) -> bool:
    """True if `tile` (CoaddTile with a centre) lies within `radius_deg` of
    (ra, dec): a box test in the tile's local tangent plane. Skycells are
    north-up to within a few degrees, hence the 5 % slack."""
    if tile.ra is None or tile.dec is None:
        return False
    dra = (ra - tile.ra + 180.0) % 360.0 - 180.0
    dx = abs(dra * np.cos(np.radians(tile.dec)))
    dy = abs(dec - tile.dec)
    lim = 1.05 * _SKYCELL_HALF_DEG + radius_deg
    return dx <= lim and dy <= lim


def select_coadd_tiles(groups, *, indices=None, skycells=None, near=None,
                       radius_arcmin=0.0):
    """Narrow coadd groups to the tiles to stream.

    indices   : 1-based group numbers (as printed by --list), or None = all.
    skycells  : skycell names or fnmatch patterns ('292p46x5*'), or None.
    near      : (ra, dec) in degrees — keep tiles covering that point, or
                within `radius_arcmin` of it.
    Returns [(group, [tiles])], dropping groups left with no tiles.
    """
    import fnmatch

    if indices is not None:
        bad = [i for i in indices if i < 1 or i > len(groups)]
        if bad:
            raise ValueError(f"--groups {bad} out of range 1..{len(groups)}")
        groups = [groups[i - 1] for i in indices]
    out = []
    for g in groups:
        tiles = list(g.tiles)
        if skycells:
            tiles = [t for t in tiles
                     if any(fnmatch.fnmatch(t.skycell, p) for p in skycells)]
        if near is not None:
            tiles = [t for t in tiles
                     if _tile_covers(t, near[0], near[1], radius_arcmin / 60.0)]
        if tiles:
            out.append((g, tiles))
    return out


def coadd_extent_px(tiles) -> tuple:
    """(width, height) in native pixels of the sky the tiles cover: span of
    tile centres plus one tile. A planning estimate (before streaming)."""
    pts = [(t.ra, t.dec) for t in tiles if t.ra is not None and t.dec is not None]
    if not pts:
        return _SKYCELL_NPIX, _SKYCELL_NPIX
    ra, dec = np.array(pts, dtype=float).T
    dra = (ra - ra[0] + 180.0) % 360.0 - 180.0
    scale = 2 * _SKYCELL_HALF_DEG / _SKYCELL_NPIX
    return (int(np.ptp(dra) * np.cos(np.radians(np.median(dec))) / scale)
            + _SKYCELL_NPIX,
            int(np.ptp(dec) / scale) + _SKYCELL_NPIX)


def coadd_auto_bin(tiles, max_side: int = 8192) -> int:
    """Smallest binning that keeps a stitched view of `tiles` under
    `max_side` pixels on its long side."""
    return max(1, int(np.ceil(max(coadd_extent_px(tiles)) / max_side)))


def _coadd_grid(dm):
    """Exact TAN grid of one coadd tile, read from its gwcs.

    Returns dict(cell=hashable projection-cell key, params=(crval, cdelt,
    pc, lonpole), origin=(Ox, Oy)) where tile pixel (0, 0) is pixel
    (Ox, Oy) of the cell grid, or None if the tile's WCS is not a plain
    FITS-imaging transform (then we can't paste it on a grid).
    """
    try:
        t = dm.meta.wcs.forward_transform
        crpix = np.asarray(t.crpix.value, dtype=float).ravel()
        crval = tuple(float(v) for v in np.asarray(t.crval.value).ravel())
        cdelt = tuple(float(v) for v in np.asarray(t.cdelt.value).ravel())
        pc = tuple(float(v) for v in np.asarray(t.pc.value).ravel())
        lonpole = getattr(t, 'lon_pole', None)
        lonpole = 180.0 if lonpole is None else float(np.asarray(
            getattr(lonpole, 'value', lonpole)))
        # astropy's TAN model is Pix2Sky_Gnomonic (prj_code 'TAN').
        if getattr(t.projection, 'prj_code', None) != 'TAN':
            return None
    except Exception as e:
        _log(f"coadd WCS not readable as a TAN grid: {type(e).__name__}: {e}")
        return None
    # Cell pixel index p = tile pixel + O, with the tangent point at
    # p = -0.5 on every tile of the cell (MAST: crpix = -O - 0.5).
    o = -crpix - 0.5
    if np.any(np.abs(o - np.round(o)) > 1e-6):
        return None
    cell = (tuple(round(v, 9) for v in crval), tuple(round(v, 14) for v in cdelt),
            tuple(round(v, 9) for v in pc), round(lonpole, 6))
    return {'cell': cell, 'params': (crval, cdelt, pc, lonpole),
            'origin': (int(round(o[0])), int(round(o[1])))}


def _grid_wcs(params, b: int, j0x: int, j0y: int):
    """astropy WCS of a cell grid binned by `b`, whose pixel 0 is binned
    index (j0x, j0y). Binned pixel j covers cell pixels [j*b, (j+1)*b)."""
    from astropy.wcs import WCS
    crval, cdelt, pc, lonpole = params
    w = WCS(naxis=2)
    w.wcs.ctype = ['RA---TAN', 'DEC--TAN']
    w.wcs.crval = list(crval)
    w.wcs.cdelt = [c * b for c in cdelt]
    w.wcs.pc = np.reshape(pc, (2, 2))
    w.wcs.lonpole = lonpole
    # Tangent point sits at cell pixel -0.5 → binned 0-based index
    # -0.5/b - (b-1)/(2b) = -0.5, minus the canvas start; +1 for FITS.
    w.wcs.crpix = [0.5 - j0x, 0.5 - j0y]
    w.wcs.cunit = ['deg', 'deg']
    w.wcs.radesys = 'ICRS'
    return w


def _bin_on_grid(arr, origin, b: int):
    """Block-average `arr` (tile pixels) onto the cell grid binned by `b`.

    Blocks are aligned to the cell grid, not the tile edge, so every tile of
    a cell bins onto the same pixels. Returns (binned, (j0x, j0y)). NaN-aware:
    a block keeps the mean of its finite pixels.
    """
    ox, oy = origin
    j0x, j0y = ox // b, oy // b
    if b == 1:
        return arr, (j0x, j0y)
    px, py = ox - j0x * b, oy - j0y * b
    ny, nx = arr.shape
    h, w = -(-(ny + py) // b) * b, -(-(nx + px) // b) * b
    buf = np.full((h, w), np.nan, dtype=np.float32)
    buf[py:py + ny, px:px + nx] = arr
    ok = np.isfinite(buf)
    np.copyto(buf, 0.0, where=~ok)
    total = buf.reshape(h // b, b, w // b, b).sum(axis=(1, 3))
    n = ok.reshape(h // b, b, w // b, b).sum(axis=(1, 3))
    del buf, ok
    # Sum / count rather than np.nanmean: no all-NaN warnings from the
    # worker threads, and half the temporaries.
    with np.errstate(invalid='ignore', divide='ignore'):
        binned = (total / n).astype(np.float32)
    return binned, (j0x, j0y)


def _coadd_tile_meta(dm) -> dict:
    """The few tile-level facts the stitched header and PNG title use."""
    out = {}
    m = dm.meta
    for key, path in (('filter', 'instrument.optical_element'),
                      ('exptime', 'coadd_info.exposure_time'),
                      ('max_exptime', 'coadd_info.max_exposure_time'),
                      ('time_first', 'coadd_info.time_first'),
                      ('time_last', 'coadd_info.time_last'),
                      ('members', 'resample.members'),
                      ('skycell', 'wcsinfo.skycell_name')):
        try:
            v = m
            for a in path.split('.'):
                v = v[a]
            out[key] = v
        except Exception:
            pass
    if 'members' in out:
        out['members'] = [str(x) for x in out['members']]
    return out


def _retry_stream(label: str, attempt, retries: int = 3):
    """Run `attempt()`; retry transient MAST failures (2 s, 4 s, 8 s) the way
    `_stream_one_sca` does, give up at once on 404. None on failure."""
    import time
    for i in range(retries + 1):
        try:
            return attempt()
        except Exception as e:
            msg = str(e)
            if '404' in msg or 'Not Found' in msg:
                _log(f"{label} not available on MAST (404); skipping")
                return None
            if i < retries:
                delay = 2.0 * (2 ** i)
                _log(f"transient error streaming {label} attempt "
                     f"{i + 1}/{retries + 1}: {type(e).__name__}: {e}; "
                     f"retrying in {delay:.0f}s")
                time.sleep(delay)
            else:
                _log(f"ERROR streaming {label} after {retries + 1} attempts: "
                     f"{type(e).__name__}: {e}")
    return None


def _stream_coadd_tile_binned(filename: str, missions, b: int):
    """Worker: stream one coadd tile, keep only its binned science array.

    Reads `data` alone (not err/weight/context, each another 100 MB) and
    drops the full-resolution array before returning, so a worker holds one
    tile at a time.
    """
    def _attempt():
        af = missions.read_product(filename)
        dm = rdm.open(af)
        try:
            grid = _coadd_grid(dm)
            if grid is None:
                _log(f"WARNING: {filename}: WCS is not a skycell TAN grid; "
                     f"skipping it in the stitched view")
                return {'filename': filename, 'grid': None}
            meta = _coadd_tile_meta(dm)
            binned, j0 = _bin_on_grid(
                np.asarray(dm.data[...], dtype=np.float32), grid['origin'], b)
            if b == 1:
                binned = binned.copy()   # don't keep the ASDF block alive
        finally:
            dm.close()
        return {'filename': filename, 'grid': grid, 'binned': binned,
                'j0': j0, 'meta': meta}
    return _retry_stream(f"coadd {filename}", _attempt)


def stitch_coadd_tiles(filenames, missions, *, bin: int = 1,
                       max_workers: int = 4, show_progress: bool = True,
                       max_gb: float = _COADD_MAX_GB):
    """Stream coadd tiles and paste them into one image on their sky grid.

    Parameters
    ----------
    filenames : list of str
        ``_coadd.asdf`` files, typically one `CoaddGroup` (one visit, one
        filter) or a few of its tiles.
    bin : int
        Block-average factor (1 = native 0.055"/px). The whole visit at
        bin 1 is ~47k px square, so use `coadd_auto_bin` for overviews.
    max_workers : int
        Concurrent tile streams; each holds one 100 MB tile while binning.
    max_gb : float
        Refuse (ValueError) if the binned tiles would need more memory than
        this — they are all held until the canvas size is known.

    Returns
    -------
    (image, wcs, info)
        float32 image with NaN where no tile has data; its astropy TAN WCS
        (exact, no SIP); and a dict (n_tiles, filter, exptime range,
        time_first/last, n_inputs, bin, files that failed).
    """
    from collections import Counter
    from concurrent.futures import ThreadPoolExecutor

    try:
        from tqdm.auto import tqdm
    except ImportError:  # pragma: no cover
        def tqdm(iterable, **_):
            return iterable

    filenames = list(filenames)
    if not filenames:
        raise ValueError("stitch_coadd_tiles: no files given")
    b = max(1, int(bin))
    need_gb = len(filenames) * (_SKYCELL_NPIX / b) ** 2 * 4 / 1e9
    if need_gb > max_gb:
        raise ValueError(
            f"{len(filenames)} tiles at bin {b} need ~{need_gb:.1f} GB "
            f"(limit {max_gb:g} GB): pick fewer tiles or a larger --bin")

    workers = max(1, min(max_workers, len(filenames)))
    _log(f"Stitching {len(filenames)} coadd tile(s) at bin {b} "
         f"({workers} workers)")
    with ThreadPoolExecutor(max_workers=workers) as pool:
        tiles = list(tqdm(
            pool.map(lambda fn: _stream_coadd_tile_binned(fn, missions, b),
                     filenames),
            total=len(filenames), desc="Streaming coadd tiles",
            disable=not show_progress))
    failed = [fn for fn, t in zip(filenames, tiles) if t is None]
    tiles = [t for t in tiles if t is not None and t['grid'] is not None]
    if not tiles:
        raise RuntimeError("No coadd tile could be streamed")

    # Paste on the grid most tiles share; reproject the rest onto it.
    main_cell = Counter(t['grid']['cell'] for t in tiles).most_common(1)[0][0]
    params = next(t['grid']['params'] for t in tiles
                  if t['grid']['cell'] == main_cell)
    abs_wcs = _grid_wcs(params, b, 0, 0)   # pixel = absolute binned index
    boxes = []
    for t in tiles:
        h, w = t['binned'].shape
        if t['grid']['cell'] == main_cell:
            x0, y0 = t['j0']
            t['box'] = (x0, y0, x0 + w, y0 + h)
        else:
            own = _grid_wcs(t['grid']['params'], b, *t['j0'])
            cx = np.array([-0.5, w - 0.5, w - 0.5, -0.5])
            cy = np.array([-0.5, -0.5, h - 0.5, h - 0.5])
            px, py = abs_wcs.world_to_pixel(own.pixel_to_world(cx, cy))
            t['box'] = (int(np.floor(px.min() + 0.5)), int(np.floor(py.min() + 0.5)),
                        int(np.ceil(px.max() + 0.5)), int(np.ceil(py.max() + 0.5)))
            t['own_wcs'] = own
        boxes.append(t['box'])
    bx = np.array(boxes)
    X0, Y0 = int(bx[:, 0].min()), int(bx[:, 1].min())
    W, H = int(bx[:, 2].max()) - X0, int(bx[:, 3].max()) - Y0
    canvas_gb = W * H * 5 / 1e9
    if canvas_gb + need_gb > max_gb:
        raise ValueError(
            f"stitched image would be {W}x{H} px at bin {b} (~{canvas_gb:.1f} "
            f"GB on top of {need_gb:.1f} GB of tiles; limit {max_gb:g} GB): "
            f"use a larger --bin or fewer tiles")

    # Mean over overlapping tiles. The 200 px skycell margins carry the same
    # resampled data; a second projection cell covers the same sky again.
    image = np.zeros((H, W), dtype=np.float32)    # running sum, then mean
    count = np.zeros((H, W), dtype=np.uint8)

    def _add(arr, x0, y0):
        h, w = arr.shape
        ok = np.isfinite(arr)
        sl = (slice(y0 - Y0, y0 - Y0 + h), slice(x0 - X0, x0 - X0 + w))
        image[sl][ok] += arr[ok]
        count[sl][ok] += 1

    n_reproj = 0
    for t in tiles:
        x0, y0, x1, y1 = t['box']
        if 'own_wcs' not in t:
            _add(t.pop('binned'), x0, y0)
            continue
        # Reproject in row strips: reproject_interp's float64 coordinate
        # grids are ~40 bytes per output pixel.
        from reproject import reproject_interp
        src = (t.pop('binned'), t['own_wcs'])
        step = max(1, 4_000_000 // max(x1 - x0, 1))
        for r0 in range(y0, y1, step):
            r1 = min(r0 + step, y1)
            arr, _ = reproject_interp(src, _grid_wcs(params, b, x0, r0),
                                      shape_out=(r1 - r0, x1 - x0))
            _add(arr.astype(np.float32), x0, r0)
        n_reproj += 1
    empty = count == 0
    np.divide(image, count, out=image, where=~empty)
    image[empty] = np.nan

    metas = [t['meta'] for t in tiles]
    members = sorted({m for md in metas for m in md.get('members', [])})
    times = sorted(str(md[k]) for md in metas
                   for k in ('time_first', 'time_last') if k in md)
    exptimes = [float(md['max_exptime']) for md in metas if 'max_exptime' in md]
    info = {
        'n_tiles': len(tiles), 'bin': b, 'failed': failed,
        'n_reprojected': n_reproj,
        'filter': next((md['filter'] for md in metas if 'filter' in md), None),
        'n_inputs': len(members), 'members': members,
        'time_first': times[0] if times else None,
        'time_last': times[-1] if times else None,
        'max_exptime': max(exptimes) if exptimes else None,
        'skycells': [md.get('skycell') for md in metas],
    }
    _log(f"Stitched {len(tiles)} tile(s) → {W}x{H} px at bin {b} "
         f"({b * 0.055:.3g}\"/px)"
         + (f", {n_reproj} reprojected from another projection cell"
            if n_reproj else "")
         + (f"; {len(failed)} failed" if failed else ""))
    return image, _grid_wcs(params, b, X0, Y0), info


def coadd_mosaic_header(info: dict) -> dict:
    """Extra FITS cards for a stitched coadd (for `write_mosaic_fits`)."""
    cards = {
        'BUNIT': ('MJy/sr', 'L3 coadd surface brightness'),
        'FILTER': (str(info.get('filter') or ''), 'Optical element'),
        'NTILES': (info['n_tiles'], 'Skycell tiles stitched'),
        'BINNING': (info['bin'], 'Block-average factor vs 0.055"/px'),
        'NINPUTS': (info['n_inputs'], 'Distinct L2 input files'),
    }
    if info.get('time_first'):
        cards['DATE-BEG'] = (str(info['time_first']), 'First input exposure')
    if info.get('time_last'):
        cards['DATE-END'] = (str(info['time_last']), 'Last input exposure')
    if info.get('max_exptime') is not None:
        cards['MAXEXPT'] = (float(info['max_exptime']),
                            'Max per-pixel exposure time [s]')
    return cards


def write_coadd_png(image, wcs, path: str, *, title: str = '',
                    lo: Optional[float] = None, hi: Optional[float] = None,
                    max_side: int = 8192):
    """Grayscale quick-look PNG of a stitched coadd, roman-color's style.

    North up, east left (flipped from the array when the grid runs the
    other way). Default stretch: asinh from the sigma-clipped sky - 1 sigma
    to the 99.5th percentile of finite pixels (at most sky + 50 sigma).
    Block-averaged further if
    needed to stay under `max_side` px (the stretch makes float64 copies).
    """
    from astropy.stats import sigma_clipped_stats
    from roman_color import _block_mean, _gray_sca_png

    extra = int(np.ceil(max(image.shape) / max_side))
    if extra > 1:
        _log(f"coadd PNG: block-averaging {extra}x more to stay under "
             f"{max_side} px")
        image = _block_mean(image, extra)

    finite = image[np.isfinite(image)]
    if finite.size == 0:
        raise ValueError("write_coadd_png: image has no finite pixels")
    sample = finite[::max(1, finite.size // 2_000_000)]
    _, med, std = sigma_clipped_stats(sample)
    if lo is None:
        lo = float(med - std)
    if hi is None:
        # 99.5th percentile, but no higher than sky + 50 sigma: in sharp,
        # star-rich fields the percentile lands on stars and the sky goes black.
        hi = float(min(np.percentile(sample, 99.5), med + 50 * std))
        if hi <= lo:
            hi = float(med + 25 * std)
    _log(f"coadd PNG stretch: sky={med:.4g} rms={std:.4g} → "
         f"limits [{lo:.4g}, {hi:.4g}] MJy/sr (asinh)")
    # _gray_sca_png puts row 0 at the bottom; flip columns when RA grows
    # with x so east ends up on the left.
    cd = wcs.pixel_scale_matrix
    arr = image[:, ::-1] if cd[0, 0] > 0 else image
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    _gray_sca_png(arr, lo, hi, path, png_bin=1, title=title, unit='MJy/sr',
                  tool='roman-fits')
    _log(f"wrote {path}")
    return path


def coadd_title(group, info: dict, tiles=None) -> str:
    """Two-line PNG title: what the coadd is, then what went into it.
    RA/Dec is the centre of `tiles` (the selection) if given."""
    from roman_mast import _mean_radec
    head = (f"Program {group.program}  EP {group.execution_plan}  "
            f"pass {group.pass_}  seg {group.segment}  obs {group.observation}  "
            f"visit {group.visit}  {info.get('filter') or group.optical_element}"
            f"  — L3 visit coadd")
    ra, dec = _mean_radec(tiles) if tiles else (group.ra, group.dec)
    when = str(info.get('time_first') or '')[:19]
    line2 = (f"{info['n_tiles']} skycell tile(s), {info['n_inputs']} L2 inputs"
             + (f", up to {info['max_exptime']:.0f} s" if info.get('max_exptime') else '')
             + (f"  RA {ra:.4f}  Dec {dec:+.4f}" if ra is not None else '')
             + (f"  {when}" if when else '')
             + f"  bin {info['bin']} ({info['bin'] * 0.055:.3g}\"/px)  N up, E left")
    return head + "\n" + line2


def coadd_to_ds9(image, wcs, *, ds9_target: Optional[str] = None,
                 ds9_frame: Optional[int] = None):
    """Load one stitched coadd into DS9 (a single image, exact TAN WCS)."""
    if pyds9 is None:
        raise ImportError(
            "pyds9 is required for --to ds9. Install with `pip install pyds9` "
            "(and make sure DS9 itself is running: `ds9 &`).")
    d = pyds9.DS9(target=ds9_target) if ds9_target else pyds9.DS9()
    buf = io.BytesIO()
    fits.PrimaryHDU(data=image, header=wcs.to_header()).writeto(buf)
    if ds9_frame is not None:
        d.set(f'frame {ds9_frame}')
    else:
        d.set('frame delete all')
        d.set('frame new')
    d.set('fits', buf.getvalue())
    d.set('cmap gray')
    d.set('scale asinh')
    d.set('scale mode 99.5')
    d.set('zoom to fit')
    _log(f"Loaded stitched coadd ({image.shape[1]}x{image.shape[0]}) into DS9")
    return d


def to_ds9_coadd(
    dm_dict: dict,
    *,
    sip_degree: int = 4,
    dq_overlay: bool = True,
    dq_flags: Optional[list] = None,
    ds9_target: Optional[str] = None,
    ds9_frame: Optional[int] = None,
):
    """Pipe coadd mosaic tiles into DS9 as a WCS mosaic via XPA.

    Equivalent of `to_ds9` for coadd tiles — builds an in-memory MEF from
    the streamed DataModels and ships it to DS9 with
    ``fits mosaicimage wcs``. Nothing hits local disk.

    Parameters
    ----------
    dm_dict : dict[str, DataModel]
        Mapping filename → DataModel, as returned by `stream_coadd`.
    sip_degree : int
        SIP polynomial degree for gwcs → FITS. Default 4.
    dq_overlay : bool
        Send DQ as a mask overlay when available. Default True.
    ds9_target : str, optional
        DS9 XPA target name. Defaults to the first DS9 found.

    Returns
    -------
    pyds9.DS9
        The DS9 instance, loaded with the coadd mosaic.
    """
    if pyds9 is None:
        raise ImportError(
            "pyds9 is required for to_ds9_coadd. Install with `pip install pyds9` "
            "(and make sure DS9 itself is running: `ds9 &`)."
        )

    try:
        d = pyds9.DS9(target=ds9_target) if ds9_target else pyds9.DS9()
    except Exception as e:
        raise RuntimeError(
            f"Failed to connect to DS9: {e}\n"
            f"Make sure DS9 is running: ds9 &"
        )

    _log(f"Building in-memory coadd MEF for DS9 "
         f"({len(dm_dict)} tile(s), sip_degree={sip_degree})")

    data_hdulist = fits.HDUList([fits.PrimaryHDU()])
    # Cache raw dq arrays keyed by tile index so we can render one mask
    # layer per selected flag after dispatch (same pattern as to_ds9).
    dq_cache: list = []  # list of (tile_index, dq_array, header_copy)
    n_data = 0

    for i, (filename, dm) in enumerate(dm_dict.items()):
        if dm is None:
            _log(f"  tile {i} ({filename}): no data, skipping")
            continue

        data = np.asarray(dm.data[...]).astype(np.float32)
        hdr  = _build_coadd_header(dm, sip_degree)
        stem = os.path.basename(filename).replace('.asdf', '')
        extname = f'TILE{i:02d}'

        data_hdulist.append(
            fits.ImageHDU(data=data, header=hdr.copy(), name=extname)
        )
        n_data += 1

        if dq_overlay:
            try:
                dq_cache.append((i, np.asarray(dm.dq[...]), hdr.copy()))
            except (AttributeError, KeyError):
                pass

        _log(f"  tile {i} ({stem}): added to mosaic "
             f"({data.shape[0]}x{data.shape[1]})")

    if n_data == 0:
        raise RuntimeError("No coadd data streamed; nothing to load into DS9.")

    data_buf = io.BytesIO()
    data_hdulist.writeto(data_buf)
    data_bytes = data_buf.getvalue()

    _log(f"Piping {len(data_bytes)/1e6:.0f} MB coadd MEF into DS9 as WCS mosaic")
    if ds9_frame is not None:
        d.set(f'frame {ds9_frame}')
    else:
        d.set('frame delete all')
        d.set('frame new')
    d.set('fits mosaicimage wcs', data_bytes)

    if not dq_flags:
        d.set('cmap viridis')
        d.set('scale mode 99.5')

    # --- DQ overlay(s) — multi-layer via repeated `fits mask mosaicimage wcs`.
    n_dq = 0
    dq_layers_loaded = []
    if dq_overlay and dq_cache:
        if dq_flags:
            layers = list(dq_flags)
        else:
            layers = [('ANY_DQ', None, 'red')]

        # DO_NOT_USE last → painted on top; other layers stay at 50% transparent.
        layers = [l for l in layers if l[0] != 'DO_NOT_USE'] + \
                 [l for l in layers if l[0] == 'DO_NOT_USE']

        for li, (name, bit, color) in enumerate(layers):
            mask_hdulist = fits.HDUList([fits.PrimaryHDU()])
            per_layer_pix = 0
            for tile_i, dq, hdr in dq_cache:
                if bit is None:
                    mask = (dq != 0).astype(np.uint8)
                else:
                    mask = ((dq & bit) != 0).astype(np.uint8)
                per_layer_pix += int(mask.sum())
                mhdr = hdr.copy()
                mhdr['BUNIT']   = 'flag'
                mhdr['CONTENT'] = ('DQ_MASK', f'{name} (bit={bit})')
                mask_hdulist.append(
                    fits.ImageHDU(data=mask, header=mhdr, name=f'DQ{tile_i:02d}')
                )

            mbuf = io.BytesIO()
            mask_hdulist.writeto(mbuf)
            mbytes = mbuf.getvalue()

            transparency = 0 if name == 'DO_NOT_USE' else 50
            _log(f"Piping DQ layer {name} ({color}, transp={transparency}, "
                 f"{per_layer_pix:,} pixels) into DS9 as mask overlay")
            if li == 0:
                d.set('mask clear')
            d.set(f'mask color {color}')
            d.set(f'mask transparency {transparency}')
            d.set('mask mark nonzero')
            d.set('fits mask mosaicimage wcs', mbytes)
            n_dq += 1
            dq_layers_loaded.append(f"{name}={color}")

    d.set('zoom to fit')

    extras = []
    if n_dq:
        extras.append(f"DQ overlay [{', '.join(dq_layers_loaded)}]")
    extras_str = f" + {' + '.join(extras)}" if extras else ""
    _log(f"Loaded {n_data} coadd tile(s) into DS9{extras_str}")

    return d


# ---------------------------------------------------------------------------
# Optional pyds9 — only needed for to_ds9()
# ---------------------------------------------------------------------------

try:
    import pyds9
except ImportError:  # pragma: no cover
    pyds9 = None


# ---------------------------------------------------------------------------
# Shared header builder
# ---------------------------------------------------------------------------

# meta path (dot-separated) → (FITS keyword, comment)
_META_KEYWORDS = [
    ('exposure.start_time',              'DATE-BEG', 'Exposure start (UTC)'),
    ('exposure.end_time',                'DATE-END', 'Exposure end (UTC)'),
    ('exposure.effective_exposure_time', 'EXPTIME',  'Effective exposure time [s]'),
    ('instrument.detector',              'DETECTOR', 'Detector name'),
    ('instrument.optical_element',       'FILTER',   'Optical element / filter'),
    # Photometry calibration — kept on disk so roman-phot can rerun on a
    # stacked FITS without re-querying MAST for the per-SCA zero point.
    ('photometry.conversion_megajanskys', 'PHOTMJSR', 'DN/s -> MJy/sr conversion'),
    ('photometry.pixel_area',             'PIXAR_SR', 'Nominal pixel area [sr]'),
]


def _build_sca_header(dm, exposure: Exposure, scanum: int, sip_degree: int) -> fits.Header:
    """Return a FITS header for one SCA — SIP WCS + standard Roman keywords.

    Header is written such that both the plain ImageHDU (disk mode) and the
    mosaic-tile ImageHDU (DS9 mode) can use it verbatim; low-level keywords
    (SIMPLE/BITPIX/NAXIS*) are set by astropy from the data at HDU build time.
    """
    return _sca_header_from_sip(dm, exposure, scanum, None, sip_degree)


def _sca_header_from_sip(dm, exposure: Exposure, scanum: int, sip_hdr,
                         sip_degree: int) -> fits.Header:
    """`_build_sca_header`, reusing a SIP header computed at stream time
    (`get_sip_wcs`) when there is one instead of fitting it again."""
    if sip_hdr is not None:
        hdr = fits.Header(sip_hdr)
    else:
        wcs = dm.meta.wcs
        hdr = wcs.to_fits_sip(bounding_box=wcs.bounding_box, degree=sip_degree)

    hdr['EXTNAME'] = f'SCA{scanum:02d}'
    hdr['VISITID'] = (exposure.visit_id, 'Roman visit ID')
    hdr['EXPNUM']  = (exposure.exposure, 'Exposure number within visit')
    hdr['SCANUM']  = (scanum, 'SCA number (1-18)')
    # V1 pointing from MAST, so tools reading the FITS later (roman-color
    # --stack-dir titles) can show the same RA/DEC and pitch/roll as the
    # streamed products.
    for key, val, comment in (
            ('RA_V1', getattr(exposure, 'ra_v1', None), 'V1 (telescope) axis RA [deg]'),
            ('DEC_V1', getattr(exposure, 'dec_v1', None), 'V1 (telescope) axis Dec [deg]'),
            ('PA_V3', getattr(exposure, 'pa_v3', None), 'V3 position angle E of N [deg]')):
        if val is not None and np.isfinite(float(val)):
            hdr[key] = (float(val), comment)

    for src, dest, comment in _META_KEYWORDS:
        try:
            val = dm.meta
            for attr in src.split('.'):
                val = getattr(val, attr)
            hdr[dest] = (str(val), comment)
        except AttributeError:
            pass

    return hdr


def _open_dm(af):
    """Convert an AsdfFile → roman_datamodels DataModel. Passthrough if already one."""
    if hasattr(af, 'meta') and hasattr(af, 'data'):
        return af
    return rdm.open(af)


# ---------------------------------------------------------------------------
# to_fits_files — one SCA per FITS file on disk
# ---------------------------------------------------------------------------

def to_fits_files(
    af_dict: dict,
    exposure: Exposure,
    *,
    out_dir: Optional[str] = None,
    compress: bool = False,
    sip_degree: int = 4,
    overwrite: bool = True,
    extra_header=None,
) -> str:
    """Write each streamed SCA to its own FITS file, one per SCA.

    Parameters
    ----------
    af_dict : dict[int, AsdfFile]
        The `{sca: AsdfFile}` mapping returned by `DataResults.stream()` /
        `stream_exposure()`.
    exposure : Exposure
        The exposure these SCAs come from (used for header keywords + the
        default output directory name).
    out_dir : str, optional
        Where to write. Defaults to ``wfi_fits_{visit_id}_exp{NN}/`` in cwd.
    compress : bool
        If True, write RICE_1 tile-compressed ``.fits.fz`` files (~3–4× smaller
        for background-limited data). Default False.
    sip_degree : int
        SIP polynomial degree for the gwcs → FITS approximation. Default 4.
    overwrite : bool
        If True, overwrite existing files. Default True.
    extra_header : list of (keyword, value, comment), optional
        Cards added to every SCA header (the --stack member list).

    Returns
    -------
    str
        The output directory path.
    """
    if out_dir is None:
        out_dir = (f'wfi_fits_{exposure.visit_id}_exp{exposure.exposure:02d}')
    os.makedirs(out_dir, exist_ok=True)
    ext = 'fits.fz' if compress else 'fits'

    _log(f"Writing FITS files → {out_dir}/  (compress={compress}, sip_degree={sip_degree})")

    written = 0
    for scanum in sorted(af_dict):
        af = af_dict[scanum]
        if af is None:
            _log(f"  SCA {scanum:02d}: no data, skipping")
            continue

        dm = _open_dm(af)
        data = np.asarray(dm.data[...]).astype(np.float32)
        hdr = _build_sca_header(dm, exposure, scanum, sip_degree)
        for key, val, comment in extra_header or ():
            hdr[key] = (val, comment)

        if compress:
            comp = fits.CompImageHDU(
                data=data, header=hdr,
                compression_type='RICE_1', tile_shape=(256, 256),
            )
            hdul = fits.HDUList([fits.PrimaryHDU(), comp])
        else:
            hdul = fits.HDUList([fits.PrimaryHDU(data=data, header=hdr)])

        out_path = os.path.join(out_dir, f'sca_{scanum:02d}.{ext}')
        _write_hdulist(hdul, out_path, overwrite=overwrite)
        size_mb = os.path.getsize(out_path) / 1e6
        _log(f"  SCA {scanum:02d}: wrote {out_path}  "
             f"({data.shape[0]}x{data.shape[1]}, {size_mb:.0f} MB)")
        written += 1

    _log(f"Wrote {written} FITS file(s) in {out_dir}/")
    _log(f"  Open in DS9:  ds9 -mosaic {out_dir}/sca_*.{ext}")
    return out_dir


# ---------------------------------------------------------------------------
# L4 catalog (cat_sca) download + DS9 region synthesis
# ---------------------------------------------------------------------------

# `read_product` only handles .fits / .asdf; parquet has to go through
# `download_file`, which writes to disk. We cache into a per-run temp dir
# and clean up after the DS9 handoff.
def _catalog_filename(exposure: Exposure, scanum: int) -> str:
    """Build the expected `_cat.parquet` filename for one SCA of an exposure.

    Roman filenames follow the fixed pattern
    ``r{visit_id}_{exp:04d}_wfi{sca:02d}_{filter}_cat.parquet``. `filter`
    is the exposure's optical_element lowercased.
    """
    filt = (exposure.optical_element or 'unk').lower()
    return (f"r{exposure.visit_id}_{exposure.exposure:04d}_"
            f"wfi{scanum:02d}_{filt}_cat.parquet")


def download_catalogs(
    exposure: Exposure,
    missions,
    *,
    scas=None,
    out_dir: Optional[str] = None,
    max_workers: int = 8,
) -> dict:
    """Download L4 per-SCA catalogs for `exposure`. Returns {sca: path or None}.

    Not every SCA has a catalog on MAST — the L4 pipeline may skip an SCA
    if the calibrated image failed or lacked detections. `download_file`
    returns ``status='ERROR'`` with a 404 message in that case; we swallow
    those and return None for that SCA so callers can attempt the whole
    set unconditionally.

    Parameters
    ----------
    out_dir : str, optional
        Where to drop the parquet files. Default: a fresh tempdir (caller
        can shutil.rmtree it — the paths returned point inside it).
    max_workers : int
        Concurrent downloads. Matches the streaming pool; each catalog
        is a small (~50-200 kB) HTTP GET so parallelism helps latency
        but hits diminishing returns fast.
    """
    from concurrent.futures import ThreadPoolExecutor, as_completed
    import tempfile

    if out_dir is None:
        out_dir = tempfile.mkdtemp(prefix='roman_cat_')
    os.makedirs(out_dir, exist_ok=True)

    if scas is None:
        wanted = list(exposure.scas)
    else:
        wanted = [s for s in exposure.scas if s in set(int(x) for x in scas)]

    def _fetch(sca):
        fname = _catalog_filename(exposure, sca)
        # download_file writes {out_dir}/{fname}. It returns (status, msg, url);
        # status is 'COMPLETE' on success, 'ERROR' on 404 / anything else.
        try:
            status, msg, _ = missions.download_file(
                fname, local_path=out_dir, cache=True, verbose=False,
            )
        except Exception as e:
            _log(f"  SCA {sca:02d}: catalog download crashed: "
                 f"{type(e).__name__}: {e}")
            return sca, None
        if status != 'COMPLETE':
            return sca, None
        return sca, os.path.join(out_dir, fname)

    workers = max(1, min(max_workers, len(wanted)))
    paths: dict = {}
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures = [pool.submit(_fetch, s) for s in wanted]
        for fut in as_completed(futures):
            sca, path = fut.result()
            paths[sca] = path

    have = sum(1 for p in paths.values() if p is not None)
    _log(f"L4 catalogs: {have}/{len(wanted)} SCAs have a cat_sca on MAST")
    return {s: paths[s] for s in sorted(paths)}


# Columns we pull off each catalog parquet to build the region file. Kept
# tight — pyarrow reads only these, so parquets stay cheap to load. Adding
# a column here also automatically makes it available for label formatting.
_REGION_COLUMNS = (
    'label',              # per-SCA integer source ID (unique inside one SCA)
    'ra', 'dec',          # sky coords for the region circle
    'warning_flags',      # 0 = clean; drop non-zero unless --catalog-include-flagged
    'kron_abmag',         # total mag — the number a user usually wants to see
    'kron_abmag_err',     # its uncertainty
    'is_extended',        # star (False) vs. galaxy-like (True); drives color
)


def _format_label(mode: str, sca: int, label, mag, mag_err) -> str:
    """Produce the DS9 `text={...}` payload for one source.

    `mode` mirrors --catalog-label:
        'none' → no text (returns '')
        'id'   → 'SCA01.42'
        'mag'  → '19.34'
        'full' → 'SCA01.42  m=19.34±0.02'
    Missing / NaN values render as '?' rather than 'nan' so a glance at DS9
    tells you what was in the catalog vs. what was blanked.
    """
    if mode == 'none':
        return ''
    sid = f"SCA{sca:02d}.{int(label)}" if label is not None else f"SCA{sca:02d}"
    if mode == 'id':
        return sid
    m = f"{mag:.2f}" if mag is not None and np.isfinite(mag) else '?'
    if mode == 'mag':
        return m
    e = f"{mag_err:.2f}" if mag_err is not None and np.isfinite(mag_err) else '?'
    return f"{sid}  m={m}±{e}"


# One region file (fk5 coordinates) covers the whole mosaic — DS9 evaluates
# each region against the currently displayed WCS, so we don't need per-SCA
# region files.
def _build_region_text(
    catalog_paths: dict,
    *,
    radius_arcsec: float = 0.4,
    color: str = 'green',
    extended_color: Optional[str] = 'yellow',
    width: int = 1,
    max_per_sca: Optional[int] = None,
    include_flagged: bool = False,
    label_mode: str = 'full',
) -> str:
    """Assemble a DS9 region string from a set of per-SCA catalog parquets.

    One `circle` per detected source, in fk5 sky coordinates. The mosaic
    WCS handles the projection, so a single region block works across all
    SCA tiles.

    Each region carries per-source metadata as DS9 comment properties so
    clicking a circle in DS9 shows the source ID / magnitude:
        text={SCA01.42  m=19.34±0.02}   — label shown next to the circle
        tag={SCA01} tag={extended}      — grouping tags (toggle per-SCA / per-class)

    Parameters
    ----------
    color : str
        Default region color; also used for stars (is_extended=False).
    extended_color : str, optional
        Color for `is_extended=True` sources. Set None to disable and use
        `color` for everything.
    max_per_sca : int, optional
        Cap on regions per SCA — keeps DS9 responsive for very rich fields.
        None (default) draws every source.
    include_flagged : bool
        By default we drop sources with a non-zero warning_flags value
        (saturation, edge, contamination, ...). Flip to True to show
        everything.
    label_mode : {'none', 'id', 'mag', 'full'}
        What to write into each region's DS9 label. 'none' = no text
        (fastest to render), 'id' = 'SCA01.42', 'mag' = '19.34',
        'full' = 'SCA01.42  m=19.34±0.02'. Default 'id'.
    """
    import pyarrow.parquet as pq

    lines = ['# DS9 region file — roman-mast-tools L4 sources',
             'global color=%s width=%d font="helvetica 10 normal"' % (color, width),
             'fk5']

    total = 0
    for scanum in sorted(catalog_paths):
        path = catalog_paths[scanum]
        if path is None:
            continue
        try:
            tbl = pq.read_table(path, columns=list(_REGION_COLUMNS))
        except Exception as e:
            _log(f"  SCA {scanum:02d}: could not read catalog {path}: "
                 f"{type(e).__name__}: {e}")
            continue

        # to_numpy() on nullable columns returns object arrays; that's fine
        # here — we only index element-wise, no vectorized arithmetic.
        labels    = tbl.column('label').to_numpy()
        ras       = tbl.column('ra').to_numpy()
        decs      = tbl.column('dec').to_numpy()
        flags     = tbl.column('warning_flags').to_numpy()
        mags      = tbl.column('kron_abmag').to_numpy()
        mag_errs  = tbl.column('kron_abmag_err').to_numpy()
        extended  = tbl.column('is_extended').to_numpy()

        # Drop rows with masked / non-finite sky coords — the L4 pipeline
        # can emit sources whose centroid failed to converge.
        good = np.isfinite(ras.astype(float)) & np.isfinite(decs.astype(float))
        if not include_flagged:
            good &= (flags == 0)

        idx = np.where(good)[0]
        if max_per_sca is not None and len(idx) > max_per_sca:
            idx = idx[:max_per_sca]

        for i in idx:
            props = [f'tag={{SCA{scanum:02d}}}']

            # extended → different color + a class tag so users can toggle
            # 'show galaxies only' via DS9's region-group filter.
            is_ext = bool(extended[i]) if extended[i] is not None else False
            if is_ext:
                props.append('tag={extended}')
                if extended_color:
                    props.append(f'color={extended_color}')
            else:
                props.append('tag={point}')

            text = _format_label(label_mode, scanum, labels[i], mags[i], mag_errs[i])
            if text:
                # DS9 text is single-braced; escape any stray '}' just in case.
                safe = text.replace('}', ')')
                props.append(f'text={{{safe}}}')

            lines.append(
                f'circle({ras[i]:.7f},{decs[i]:.7f},{radius_arcsec:.2f}") # '
                + ' '.join(props)
            )
        total += len(idx)

    _log(f"L4 catalog overlay: built {total} source regions "
         f"(label_mode={label_mode})")
    return '\n'.join(lines) + '\n'


# ---------------------------------------------------------------------------
# to_ds9 — pipe an in-memory MEF via XPA
# ---------------------------------------------------------------------------

def to_ds9(
    af_dict: dict,
    exposure: Exposure,
    *,
    sip_degree: int = 4,
    dq_overlay: bool = True,
    dq_flags: Optional[list] = None,
    catalog_paths: Optional[dict] = None,
    catalog_radius_arcsec: float = 0.4,
    catalog_color: str = 'green',
    catalog_extended_color: Optional[str] = 'yellow',
    catalog_include_flagged: bool = False,
    catalog_label_mode: str = 'full',
    catalog_show_labels: bool = False,
    ds9_target: Optional[str] = None,
    ds9_frame: Optional[int] = None,
):
    """Stream every SCA into a single DS9 WCS mosaic frame via XPA.

    Nothing hits the local disk. Two in-memory MEFs are built (one for the
    science data, one for a per-pixel bad-pixel mask) and shipped to DS9 with
    ``fits mosaicimage wcs`` — the same command DS9 uses for on-disk mosaics,
    just fed from a byte buffer.

    Parameters
    ----------
    af_dict, exposure
        As in `to_fits_files`.
    sip_degree : int
        SIP polynomial degree for the gwcs → FITS approximation. Default 4.
    dq_overlay : bool
        If True (default), send a DQ mask overlay on top of the data frame.
        By default every pixel with any DQ bit set (dq != 0) is highlighted
        in red. Use dq_flags to render specific bits as separate layers.
        Silently skipped for products without a DQ array.
    catalog_paths : dict, optional
        ``{sca: path_to_cat_sca.parquet or None}`` — typically what
        `download_catalogs()` returns. When provided, DS9 draws one circle
        per source in fk5 coordinates on top of the mosaic. None values
        (SCAs with no catalog on MAST) are silently skipped.
    catalog_radius_arcsec : float
        Circle radius for source overlays. Default 0.4" — big enough to
        spot in a wide zoom, small enough not to obscure the source itself.
    catalog_color : str
        DS9 color name for point-like sources (default 'green').
    catalog_extended_color : str, optional
        Color for sources flagged is_extended=True. Default 'yellow' — gives
        a stars vs. galaxies split at a glance. None disables the split and
        uses `catalog_color` for everything.
    catalog_include_flagged : bool
        If False (default), sources with non-zero `warning_flags` are dropped.
    catalog_label_mode : {'none', 'id', 'mag', 'full'}
        DS9 label attached to each region. 'full' → 'SCA01.42  m=19.34±0.02'
        (default), 'id' → 'SCA01.42', 'mag' → '19.34', 'none' → no label
        (fastest for very rich fields).
    catalog_show_labels : bool
        If False (default), send `regions showtext no` to DS9 after loading —
        labels stay in the region metadata (visible when you click a source,
        and preserved in the saved .reg file) but don't paint on the image.
        Flip to True for always-on labels.
    ds9_target : str, optional
        Name of an existing DS9 XPA target. If None, connects to the default
        DS9 instance (starting one if pyds9 does that on your setup).
    ds9_frame : int, optional
        DS9 frame number to load into. If provided, selects (creating if needed)
        that frame without touching other frames — useful for blinking between
        exposures loaded in successive calls. If None (default), deletes all
        frames and creates a fresh one.

    Returns
    -------
    pyds9.DS9
        The DS9 instance, with the exposure loaded and zoomed-to-fit.
    """
    if pyds9 is None:
        raise ImportError(
            "pyds9 is required for to_ds9. Install with `pip install pyds9` "
            "(and make sure DS9 itself is running: `ds9 &`)."
        )

    try:
        d = pyds9.DS9(target=ds9_target) if ds9_target else pyds9.DS9()
    except Exception as e:
        raise RuntimeError(
            f"Failed to connect to DS9: {e}\n"
            f"Make sure DS9 is running: ds9 &"
        )

    _log(f"Building in-memory MEFs for DS9 (visit={exposure.visit_id} "
         f"exp={exposure.exposure}, sip_degree={sip_degree})")

    data_hdulist = fits.HDUList([fits.PrimaryHDU()])

    # Cache per-SCA (dq array, header) so we can build one mask MEF per
    # selected DQ flag after the science mosaic is dispatched.
    dq_cache: dict = {}

    n_data = 0

    for scanum in sorted(af_dict):
        af = af_dict[scanum]
        if af is None:
            _log(f"  SCA {scanum:02d}: no data, skipping")
            continue

        dm = _open_dm(af)
        data = np.asarray(dm.data[...]).astype(np.float32)
        hdr  = _build_sca_header(dm, exposure, scanum, sip_degree)

        data_hdulist.append(
            fits.ImageHDU(data=data, header=hdr.copy(), name=f'SCA{scanum:02d}')
        )
        n_data += 1

        if dq_overlay:
            try:
                dq_cache[scanum] = (np.asarray(dm.dq[...]), hdr.copy())
            except AttributeError:
                pass  # L1 uncal has no DQ layer yet — fine.

        _log(f"  SCA {scanum:02d}: added to mosaic ({data.shape[0]}x{data.shape[1]})")

    if n_data == 0:
        raise RuntimeError("No SCA data streamed; nothing to load into DS9.")

    # --- Science mosaic ---------------------------------------------------
    data_buf = io.BytesIO()
    data_hdulist.writeto(data_buf)
    data_bytes = data_buf.getvalue()

    _log(f"Piping {len(data_bytes)/1e6:.0f} MB data MEF into DS9 as WCS mosaic")
    if ds9_frame is not None:
        d.set(f'frame {ds9_frame}')
    else:
        d.set('frame delete all')
        d.set('frame new')
    d.set('fits mosaicimage wcs', data_bytes)

    if not dq_flags:
        d.set('cmap viridis')
        d.set('scale mode 99.5')

    # --- DQ overlay(s) ----------------------------------------------------
    # Two modes:
    #   • dq_flags = [(name, bit, color), ...]  → one mask layer per flag,
    #     each with its own color. `mask clear` runs before the first layer;
    #     subsequent `fits mask mosaicimage wcs` calls stack additional
    #     overlays on top rather than replacing.
    #   • dq_flags None → single-layer default: DO_NOT_USE (or all bits
    #     red.
    n_dq = 0
    dq_layers_loaded = []
    if dq_overlay and dq_cache:
        if dq_flags:
            layers = list(dq_flags)  # already (name, bit, color) tuples
        else:
            layers = [('ANY_DQ', None, 'red')]  # bit=None ⇒ dq != 0

        # DS9 stacks masks in load order — the LAST mask loaded paints on
        # top. Reorder so DO_NOT_USE is loaded last (visually on top with
        # 0% transparency, fully occluding lower layers where it sets a
        # pixel). Other layers stay at 50% so the science image shows through.
        layers = [l for l in layers if l[0] != 'DO_NOT_USE'] + \
                 [l for l in layers if l[0] == 'DO_NOT_USE']

        for i, (name, bit, color) in enumerate(layers):
            mask_hdulist = fits.HDUList([fits.PrimaryHDU()])
            per_layer_pix = 0
            for scanum in sorted(dq_cache):
                dq, hdr = dq_cache[scanum]
                if bit is None:
                    mask = (dq != 0).astype(np.uint8)
                else:
                    mask = ((dq & bit) != 0).astype(np.uint8)
                per_layer_pix += int(mask.sum())
                mhdr = hdr.copy()
                mhdr['BUNIT']   = 'flag'
                mhdr['CONTENT'] = ('DQ_MASK', f'{name} (bit={bit})')
                mask_hdulist.append(
                    fits.ImageHDU(data=mask, header=mhdr, name=f'DQ{scanum:02d}')
                )

            mbuf = io.BytesIO()
            mask_hdulist.writeto(mbuf)
            mbytes = mbuf.getvalue()

            transparency = 0 if name == 'DO_NOT_USE' else 50
            _log(f"Piping DQ layer {name} ({color}, transp={transparency}, "
                 f"{per_layer_pix:,} pixels) into DS9 as mask overlay")
            if i == 0:
                d.set('mask clear')
            d.set(f'mask color {color}')
            d.set(f'mask transparency {transparency}')
            d.set('mask mark nonzero')
            d.set('fits mask mosaicimage wcs', mbytes)
            n_dq += 1
            dq_layers_loaded.append(f"{name}={color}")

    # --- L4 catalog source overlay ---------------------------------------
    # DS9 evaluates fk5 regions against the mosaic's WCS, so one region
    # block spans every SCA. `regions` via XPA takes the region text on
    # stdin — same as loading a .reg file.
    n_cat = 0
    if catalog_paths:
        region_text = _build_region_text(
            catalog_paths,
            radius_arcsec=catalog_radius_arcsec,
            color=catalog_color,
            extended_color=catalog_extended_color,
            include_flagged=catalog_include_flagged,
            label_mode=catalog_label_mode,
        )
        # Count SCAs with any usable catalog — for the log line below.
        n_cat = sum(1 for p in catalog_paths.values() if p is not None)
        try:
            # 'regions -format ds9' reads a full region file; we send it
            # by pipe (the second positional arg to pyds9.DS9.set).
            d.set('regions -format ds9', region_text)
            # Hide the text=… labels by default so 900+ mag readouts don't
            # obscure the image. The labels stay in the region metadata,
            # so clicking a source pops them in DS9's region-info dialog.
            if not catalog_show_labels:
                d.set('regions showtext no')
        except Exception as e:
            _log(f"WARNING: could not load catalog regions into DS9: "
                 f"{type(e).__name__}: {e}")
            n_cat = 0

    d.set('zoom to fit')

    extras = []
    if n_dq:
        extras.append(f"DQ overlay [{', '.join(dq_layers_loaded)}]")
    if n_cat:
        extras.append(f"L4 catalog ({n_cat} SCAs)")
    extras_str = f" + {' + '.join(extras)}" if extras else ""
    _log(f"Loaded {n_data} SCAs into DS9{extras_str}  "
         f"(visit {exposure.visit_id} / exposure {exposure.exposure})")

    return d

# # ---------------------------------------------------------------------------
# # to_imviz — load every SCA into an in-notebook Jdaviz/Imviz viewer
# # ---------------------------------------------------------------------------

# def to_imviz(
#     dm_dict: dict,
#     exposure: Exposure,
#     *,
#     sip_degree: int = 4,
#     dq_overlay: bool = True,
#     catalog_paths: Optional[dict] = None,
#     catalog_radius_arcsec: float = 0.4,
#     catalog_include_flagged: bool = False,
#     catalog_marker_color: str = 'green',
#     catalog_extended_marker_color: Optional[str] = 'yellow',
#     wcs_link: bool = True,
#     imviz=None,
# ):
#     """Load every SCA of one exposure into an Imviz viewer.

#     Mirrors `to_ds9` but targets Jdaviz/Imviz so it runs headless — the
#     viewer is an ipywidget that renders in a Jupyter cell (works great
#     inside VS Code's Remote-SSH notebook UI; no X server needed).

#     Parameters
#     ----------
#     dm_dict : dict[int, DataModel]
#         The `{sca: DataModel}` produced by `stream_materialized`.
#     exposure : Exposure
#         Originating exposure (used for header keywords + logging).
#     sip_degree : int
#         SIP degree for the gwcs → FITS WCS approximation (default 4,
#         same default as to_ds9 / to_fits_files).
#     dq_overlay : bool
#         If True, load each SCA's DQ mask as a companion data layer so
#         you can blink between science and DQ or set DQ as a boolean
#         mask via the Plot Options plugin.
#     catalog_paths : dict[int, str], optional
#         `{sca: parquet_path}` from `download_catalogs()`. If given,
#         catalog sources are pushed as Imviz markers, colored by
#         is_extended just like the DS9 regions.
#     wcs_link : bool
#         If True (default), link all loaded layers by WCS so pan/zoom
#         is synchronized across SCAs. Set False for pixel-linked mode.
#     imviz : jdaviz.Imviz, optional
#         Reuse an existing Imviz instance (e.g., to layer a second
#         exposure on top). If None, a fresh one is created.

#     Returns
#     -------
#     jdaviz.Imviz
#         The Imviz instance. Call ``.show()`` in a notebook cell to display.
#     """
#     from jdaviz import Imviz
#     from astropy.nddata import NDData
#     from astropy.wcs import WCS

#     if imviz is None:
#         imviz = Imviz()

#     tag = f"v{exposure.visit_id}_exp{exposure.exposure:02d}"
#     n_data = n_dq = 0

#     for scanum in sorted(dm_dict):
#         dm = dm_dict[scanum]
#         if dm is None:
#             _log(f"  SCA {scanum:02d}: no data, skipping")
#             continue

#         # Same SIP header the FITS/DS9 sinks use → identical WCS.
#         hdr = _build_sca_header(dm, exposure, scanum, sip_degree)
#         wcs = WCS(hdr, relax=True)

#         # Science layer
#         sci = NDData(
#             data=np.asarray(dm.data[...]).astype(np.float32),
#             wcs=wcs,
#             meta=dict(hdr),
#         )
#         sci_label = f"{tag}_SCA{scanum:02d}"
#         imviz.load_data(sci, data_label=sci_label)
#         n_data += 1

#         # DQ layer (optional). Boolean-cast so the Plot Options plugin
#         # treats non-zero DQ bits as "bad" for masking overlays.
#         if dq_overlay:
#             dq = getattr(dm, 'dq', None)
#             if dq is not None:
#                 dq_arr = np.asarray(dq[...]).astype(np.uint32)
#                 dq_nd = NDData(data=dq_arr, wcs=wcs)
#                 imviz.load_data(dq_nd, data_label=f"{sci_label}_DQ")
#                 n_dq += 1

#     # Link everything by WCS so pan/zoom across SCAs is coherent — same
#     # spirit as DS9's 'mosaic wcs'. Newer jdaviz uses the Orientation
#     # plugin; older versions expose link_data(). Try both.
#     if wcs_link and n_data > 1:
#         try:
#             orient = imviz.plugins['Orientation']
#             orient.link_type = 'WCS'
#         except (KeyError, AttributeError):
#             try:
#                 imviz.link_data(link_type='wcs', wcs_fallback_scheme='pixels')
#             except Exception as e:
#                 _log(f"WCS linking failed ({e}); falling back to pixel linking")

#     # Catalog markers (optional).
#     n_cat = 0
#     if catalog_paths:
#         n_cat = _push_catalog_markers_to_imviz(
#             imviz, catalog_paths,
#             radius_arcsec=catalog_radius_arcsec,
#             include_flagged=catalog_include_flagged,
#             point_color=catalog_marker_color,
#             extended_color=catalog_extended_marker_color,
#         )

#     extras = []
#     if n_dq:
#         extras.append(f"DQ overlay ({n_dq} SCAs)")
#     if n_cat:
#         extras.append(f"L4 catalog ({n_cat} sources)")
#     extras_str = f" + {' + '.join(extras)}" if extras else ""
#     _log(f"Loaded {n_data} SCAs into Imviz{extras_str}  "
#          f"(visit {exposure.visit_id} / exposure {exposure.exposure})")
#     _log("Call `.show()` on the returned Imviz to render in a notebook cell.")

#     return imviz


# def _push_catalog_markers_to_imviz(
#     imviz, catalog_paths, *,
#     radius_arcsec, include_flagged, point_color, extended_color,
# ):
#     """Push L4 cat_sca parquet sources as Imviz markers.

#     Reuses the same column set + flag policy as the DS9 region builder
#     so users see the same catalog under both viewers.
#     """
#     import pyarrow.parquet as pq
#     from astropy.table import Table
#     import astropy.units as u

#     viewer = imviz.default_viewer

#     total = 0
#     for scanum, path in sorted(catalog_paths.items()):
#         if not path:
#             continue
#         tbl = pq.read_table(path, columns=list(_REGION_COLUMNS)).to_pandas()
#         if not include_flagged:
#             tbl = tbl[tbl['warning_flags'] == 0]
#         if len(tbl) == 0:
#             continue

#         # Split point vs. extended so we can color them differently, matching
#         # to_ds9's --catalog-extended-color behavior.
#         is_ext = tbl['is_extended'].astype(bool).values
#         groups = [('point', ~is_ext, point_color)]
#         if extended_color:
#             groups.append(('extended', is_ext, extended_color))
#         else:
#             groups[0] = ('all', np.ones(len(tbl), dtype=bool), point_color)

#         for kind, mask, color in groups:
#             sub = tbl[mask]
#             if len(sub) == 0:
#                 continue
#             markers = Table({
#                 'sky_centroid': _skycoords(sub['ra'].values, sub['dec'].values),
#                 'label': [f"SCA{scanum:02d}.{lbl}" for lbl in sub['label']],
#                 'kron_abmag': sub['kron_abmag'].values,
#             })
#             table_name = f"cat_SCA{scanum:02d}_{kind}"
#             # Newer jdaviz: viewer.marker = {...}; then load_catalog / add_markers.
#             viewer.marker = {'color': color, 'alpha': 0.8,
#                              'markersize': max(3, radius_arcsec * 10),
#                              'fill': False}
#             viewer.add_markers(markers, use_skycoord=True,
#                                marker_name=table_name)
#             total += len(sub)

#     _log(f"Imviz catalog overlay: pushed {total} source markers")
#     return total


# def _skycoords(ra, dec):
#     from astropy.coordinates import SkyCoord
#     import astropy.units as u
#     return SkyCoord(ra=ra, dec=dec, unit=(u.deg, u.deg))


# ---------------------------------------------------------------------------
# to_imviz — load every SCA into an in-notebook Jdaviz/Imviz viewer
#
# Targets jdaviz >= 5.0 (uses `App(configuration='imviz')` and the Orientation
# plugin's `align_by` attribute). For older jdaviz, pin your env or use an
# earlier version of this file.
# ---------------------------------------------------------------------------

def to_imviz(
    dm_dict: dict,
    exposure: Exposure,
    *,
    sip_degree: int = 4,
    dq_overlay: bool = True,
    catalog_paths: Optional[dict] = None,
    catalog_radius_arcsec: float = 0.4,
    catalog_include_flagged: bool = False,
    catalog_marker_color: str = 'green',
    catalog_extended_marker_color: Optional[str] = 'yellow',
    wcs_link: bool = True,
    app=None,
):
    """Load every SCA of one exposure into a jdaviz Imviz-configured App.

    Mirrors `to_ds9` but targets Jdaviz so it runs headless — the viewer is
    an ipywidget that renders in a Jupyter cell (works great inside VS
    Code's Remote-SSH notebook UI; no X server needed).

    Parameters
    ----------
    dm_dict : dict[int, DataModel]
        The `{sca: DataModel}` produced by `stream_materialized`.
    exposure : Exposure
        Originating exposure (used for data labels + logging).
    sip_degree : int
        SIP degree for the gwcs → FITS WCS approximation (default 4).
    dq_overlay : bool
        If True, load each SCA's DQ mask as a companion data layer.
    catalog_paths : dict[int, str], optional
        `{sca: parquet_path}` from `download_catalogs()`. Sources are
        pushed as Imviz markers, colored by is_extended.
    catalog_radius_arcsec : float
        Marker radius in arcsec (default 0.4, matches to_ds9).
    catalog_include_flagged : bool
        If True, keep sources with non-zero warning_flags. Default drops them.
    catalog_marker_color, catalog_extended_marker_color : str
        Marker colors for point-like / extended sources. Set the extended
        color to None to draw everything in `catalog_marker_color`.
    wcs_link : bool
        If True (default), align all layers by WCS so pan/zoom is
        synchronized across SCAs. Set False for pixel-aligned mode.
    app : jdaviz.App, optional
        Reuse an existing Imviz-configured App (e.g., to layer a second
        exposure on top). If None, a fresh one is created.

    Returns
    -------
    jdaviz.App
        The Imviz-configured App. Call `.show()` in a notebook cell.
    """
    from jdaviz import App
    from astropy.nddata import NDData
    from astropy.wcs import WCS

    if app is None:
        try:
            app = App()                              # jdaviz 5.x deconfigged
        except TypeError:
            # In case a future version reintroduces required kwargs, or you're
            # briefly on a version that still expects them.
            app = App(configuration='imviz')

    tag = f"v{exposure.visit_id}_exp{exposure.exposure:02d}"
    n_data = n_dq = 0

    for scanum in sorted(dm_dict):
        dm = dm_dict[scanum]
        if dm is None:
            _log(f"  SCA {scanum:02d}: no data, skipping")
            continue

        # Same SIP header the FITS / DS9 sinks use → identical WCS.
        hdr = _build_sca_header(dm, exposure, scanum, sip_degree)
        wcs = WCS(hdr, relax=True)

        # Science layer
        sci = NDData(
            data=np.asarray(dm.data[...]).astype(np.float32),
            wcs=wcs,
            meta=dict(hdr),
        )
        sci_label = f"{tag}_SCA{scanum:02d}"
        app.load(sci, data_label=sci_label)
        n_data += 1

        # DQ layer (optional). Loaded as its own data entry so users can
        # blink between SCI and DQ, or use Plot Options to mask by DQ.
        if dq_overlay:
            dq = getattr(dm, 'dq', None)
            if dq is not None:
                dq_arr = np.asarray(dq[...]).astype(np.uint32)
                app.load(NDData(data=dq_arr, wcs=wcs),
                         data_label=f"{sci_label}_DQ")
                n_dq += 1

    # Align all layers by WCS so pan/zoom across SCAs is coherent — same
    # spirit as DS9's 'mosaic wcs'.
    if wcs_link and n_data > 1:
        try:
            app.plugins['Orientation'].align_by = 'WCS'
        except (KeyError, ValueError) as e:
            _log(f"WCS alignment failed ({e}); layers remain pixel-aligned.")

    # Catalog markers (optional).
    n_cat = 0
    if catalog_paths:
        n_cat = _push_catalog_markers_to_imviz(
            app, catalog_paths,
            radius_arcsec=catalog_radius_arcsec,
            include_flagged=catalog_include_flagged,
            point_color=catalog_marker_color,
            extended_color=catalog_extended_marker_color,
        )

    extras = []
    if n_dq:
        extras.append(f"DQ overlay ({n_dq} SCAs)")
    if n_cat:
        extras.append(f"L4 catalog ({n_cat} sources)")
    extras_str = f" + {' + '.join(extras)}" if extras else ""
    _log(f"Loaded {n_data} SCAs into Imviz{extras_str}  "
         f"(visit {exposure.visit_id} / exposure {exposure.exposure})")
    _log("Call `.show()` on the returned App to render in a notebook cell.")

    return app


def _push_catalog_markers_to_imviz(
    app, catalog_paths, *,
    radius_arcsec, include_flagged, point_color, extended_color,
):
    """Push L4 cat_sca parquet sources as Imviz markers.

    Uses the same column set + flag policy as the DS9 region builder
    (via _REGION_COLUMNS) so users see the same catalog under both viewers.
    """
    import pyarrow.parquet as pq
    from astropy.table import Table
    from astropy.coordinates import SkyCoord
    import astropy.units as u

    # jdaviz 5.x App: viewers is a dict-like keyed by viewer id.
    viewer = next(iter(app.viewers.values()))

    total = 0
    for scanum, path in sorted(catalog_paths.items()):
        if not path:
            continue

        tbl = pq.read_table(path, columns=list(_REGION_COLUMNS)).to_pandas()
        if not include_flagged:
            tbl = tbl[tbl['warning_flags'] == 0]
        if len(tbl) == 0:
            continue

        # Split point vs. extended so we can color them differently, matching
        # to_ds9's --catalog-extended-color behavior.
        is_ext = tbl['is_extended'].astype(bool).values
        if extended_color:
            groups = [('point',    ~is_ext, point_color),
                      ('extended',  is_ext, extended_color)]
        else:
            groups = [('all', np.ones(len(tbl), dtype=bool), point_color)]

        for kind, mask, color in groups:
            sub = tbl[mask]
            if len(sub) == 0:
                continue
            sky = SkyCoord(ra=sub['ra'].values * u.deg,
                           dec=sub['dec'].values * u.deg)
            markers = Table({
                'sky_centroid': sky,
                'label': [f"SCA{scanum:02d}.{lbl}" for lbl in sub['label']],
                'kron_abmag': sub['kron_abmag'].values,
            })
            viewer.marker = {
                'color': color,
                'alpha': 0.8,
                'markersize': max(3, radius_arcsec * 10),
                'fill': False,
            }
            viewer.add_markers(
                markers,
                use_skycoord=True,
                skycoord_colname='sky_centroid',
                marker_name=f"cat_SCA{scanum:02d}_{kind}",
            )            
            total += len(sub)

    _log(f"Imviz catalog overlay: pushed {total} source markers")
    return total

# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def _resolve_exposure_keys(res, spec):
    """Turn --exposures spec (int / 'a,b' / 'a-b' / 'all') into 1-based
    indices into res.exposures.

    The spec values are **filename exposure numbers** — the 4-digit
    ``_NNNN_`` field in Roman filenames — NOT positions in the returned
    list. So `--exposures 2` selects every exposure whose filename shows
    `_0002_`, regardless of where it lands in the sorted list.

    Returns the 1-based res.exposures indices for downstream consumers
    that still key on list position. Raises ValueError if any requested
    number has no matching exposure.
    """
    from roman_mast import parse_int_spec

    if spec is None or str(spec).strip().lower() in ('', 'all', '*'):
        return list(range(1, res.n_exposures + 1))

    wanted = set(parse_int_spec(spec))
    indices = []
    matched = set()
    for i, exp in enumerate(res.exposures, start=1):
        if int(exp.exposure) in wanted:
            indices.append(i)
            matched.add(int(exp.exposure))
    missing = wanted - matched
    if missing:
        avail = sorted({int(e.exposure) for e in res.exposures})
        raise ValueError(
            f"No exposures with filename number(s) {sorted(missing)}; "
            f"available: {avail}"
        )
    return indices


def _phot_output_root(quiet=False):
    """Resolve the same `output_root` roman-phot uses, so stacks land in
    the same `<root>/<program>/exposures/<label>/` tree as per-exposure
    photometry outputs. Falls back to cwd if config.ini is missing or
    unwritable, matching roman-phot's own fallback."""
    try:
        from roman_phot import load_config
    except Exception as e:
        _log(f"could not import roman_phot.load_config ({e}); "
             f"stack output root defaulting to cwd")
        return os.getcwd()
    return load_config(quiet=quiet)


# --group-by keys. Map user-facing names (what they type) → Exposure attr.
_GROUP_BY_FIELDS = {
    'program': 'program',
    'execution_plan': 'execution_plan',
    'pass': 'pass_',       # 'pass' is a Python keyword; attr has trailing _
    'segment': 'segment',
    'observation': 'observation',
    'visit': 'visit',
    'visit_id': 'visit_id',
    'exposure': 'exposure',
    'optical_element': 'optical_element',
    'filter': 'optical_element',   # alias
    'detector': 'detector',
}


def _group_exposures(exps, group_by, *, dither_radius=600.0,
                     dither_max_roll=1.0):
    """Partition exposures by a tuple of fields. Returns [(label, [exps]), ...]
    preserving the input order of first appearance per group.

    The pseudo-field ``dither`` finds dither groups automatically: it adds
    program and filter to the key, then splits each partition into pointings
    within `dither_radius` arcsec (and `dither_max_roll` deg of PA_V3) of the
    group's first exposure (`roman_stack.group_dithers`). Labels gain a
    ``_ditherNN`` suffix.
    """
    if not group_by:
        return [('all', list(exps))]
    group_by = list(group_by)
    dither = 'dither' in group_by
    if dither:
        group_by = [k for k in group_by if k != 'dither']
        if 'program' not in group_by:
            group_by.insert(0, 'program')
        if not {'filter', 'optical_element'} & set(group_by):
            group_by.append('filter')
    attrs = []
    for key in group_by:
        if key not in _GROUP_BY_FIELDS:
            raise ValueError(
                f"unknown --group-by field {key!r}; valid: "
                f"{sorted(_GROUP_BY_FIELDS)}"
            )
        attrs.append((key, _GROUP_BY_FIELDS[key]))

    groups: dict = {}
    for exp in exps:
        key = tuple(getattr(exp, attr) for _, attr in attrs)
        groups.setdefault(key, []).append(exp)

    def fmt_val(name, val):
        if val is None:
            return f'{name}_na'
        if name in ('observation', 'visit', 'exposure', 'pass', 'segment',
                    'execution_plan', 'program'):
            return f'{name}{int(val):03d}' if name != 'program' else f'prog{int(val):05d}'
        return f'{name}_{val}'

    out = []
    for key, members in groups.items():
        label = '_'.join(fmt_val(name, v) for (name, _attr), v in zip(attrs, key))
        if not dither:
            out.append((label, members))
            continue
        from roman_stack import group_dithers
        for k, sub in enumerate(group_dithers(members, dither_radius,
                                              dither_max_roll), start=1):
            out.append((f'{label}_dither{k:02d}', sub))
    return out


def _dither_kwargs(args) -> dict:
    """--dither-radius / --dither-max-roll → _group_exposures kwargs."""
    roll = getattr(args, 'dither_max_roll', 1.0)
    return dict(dither_radius=getattr(args, 'dither_radius', 600.0),
                dither_max_roll=None if roll is None or roll < 0 else roll)


def _select_groups(groups, spec):
    """Number groups 1..N (the order --list shows) and keep those in `spec`
    ('1', '2-4', None = all). Returns [(number, label, members), ...];
    numbers stay those of the full grouping. Unknown numbers raise
    ValueError."""
    from roman_mast import parse_int_spec
    numbered = [(k, label, members)
                for k, (label, members) in enumerate(groups, start=1)
                if members]     # 'all' is empty when nothing matched
    keep = parse_int_spec(spec)
    if keep is None:
        return numbered
    bad = sorted(set(keep) - set(range(1, len(groups) + 1)))
    if bad:
        raise ValueError(f"--groups {spec}: no group {bad} (there are "
                         f"{len(groups)}; see --list)")
    return [g for g in numbered if g[0] in keep]


def write_groups_json(path, tool, numbered, *, group_by, scas=None,
                      names=None, extra=None):
    """--groups-json: the groups --list shows, as JSON (roman-group-batch
    plans one SLURM array task per group from it). `names` maps a group
    number to its output folder name."""
    import json
    names = names or {}
    out = []
    for k, label, members in numbered:
        first = members[0]
        out.append(dict(
            number=k, label=label, out_name=names.get(k),
            program=(int(first.program) if first.program is not None
                     else None),
            filters=sorted({m.optical_element or '?' for m in members}),
            n_exposures=len(members),
            n_sca_files=sum(len([s for s in m.scas
                                 if scas is None or s in scas])
                            for m in members),
            members=[dict(visit_id=m.visit_id, exposure=int(m.exposure),
                          optical_element=m.optical_element,
                          start=(str(m.exposure_start_time)
                                 if m.exposure_start_time is not None
                                 else None))
                     for m in members],
            **(extra or {}).get(k, {})))
    d = os.path.dirname(os.path.abspath(path))
    os.makedirs(d, exist_ok=True)
    tmp = path + '.tmp'
    with open(tmp, 'w') as f:
        json.dump(dict(tool=tool, group_by=group_by, groups=out), f, indent=1)
    os.replace(tmp, path)
    _log(f"wrote {len(out)} group(s) → {path}")


def _stack_label(first, label, n, group_by) -> str:
    """Folder name of one --stack group."""
    if group_by:
        return f'v{first.visit_id}_{label}_stack{n:02d}'
    return f'v{first.visit_id}_stack{n:02d}'


def _stack_reprojects(args, members) -> bool:
    """Whether --stack reprojects this group (see --stack-reproject)."""
    mode = getattr(args, 'stack_reproject', 'auto')
    if getattr(args, 'stack_oversample', 1) > 1:
        return True
    if mode == 'auto':
        from roman_stack import needs_reprojection
        return needs_reprojection(members)
    return mode == 'always'


def _check_group_homogeneity(members, label, *, allow_mixed_filter,
                             reproject=False):
    """Error on mixed filters (unless allowed); warn on boresight drift
    (unless the group is being reprojected, where drift is expected)."""
    filters = {m.optical_element for m in members}
    if len(filters) > 1:
        msg = (f"group {label!r} spans multiple optical_elements "
               f"({sorted(f or 'None' for f in filters)})")
        if not allow_mixed_filter:
            raise ValueError(
                msg + '; pass --allow-mixed-filter to stack anyway'
            )
        _log(f"WARNING: {msg} — stacking anyway (--allow-mixed-filter)")

    coords = [(m.ra_v1, m.dec_v1) for m in members
              if m.ra_v1 is not None and m.dec_v1 is not None]
    if len(coords) >= 2 and not reproject:
        ras = [c[0] for c in coords]
        decs = [c[1] for c in coords]
        # ~1 arcsec in degrees; dithers are usually larger (several arcsec).
        # Anything above this is worth surfacing — stacking without
        # reprojection assumes near-identical pointing.
        tol_deg = 1.0 / 3600.0
        if max(ras) - min(ras) > tol_deg or max(decs) - min(decs) > tol_deg:
            dra = (max(ras) - min(ras)) * 3600.0
            ddec = (max(decs) - min(decs)) * 3600.0
            _log(f"WARNING: group {label!r} boresight spans "
                 f"ΔRA={dra:.1f}\" ΔDec={ddec:.1f}\" "
                 f"(same-SCA stack assumes matched pointing; proceeding — "
                 f"--stack-reproject always resamples instead)")


def _run_coadd(args, res, selection):
    """--coadd output: per-tile FITS, or one stitched image per visit coadd
    (FITS + PNG, PNG only, or DS9)."""
    if not selection:
        print("No coadd tiles match — nothing to stream. "
              "Check --list for groups and skycell names.")
        return
    files = {g.label: [fn for t in tiles for fn in t.filenames
                       if fn.endswith('_coadd.asdf')]
             for g, tiles in selection}
    n_files = sum(len(v) for v in files.values())
    if n_files == 0:
        print("Only catalog / segmentation files selected (--kinds); "
              "roman-fits displays the _coadd.asdf images. "
              "Add 'coadd' to --kinds.")
        return
    if n_files > args.max_tiles:
        raise SystemExit(
            f"{n_files} coadd tiles selected (limit --max-tiles "
            f"{args.max_tiles}). Narrow with --groups / --skycells / --near, "
            f"or raise --max-tiles.")

    # Each tile stream holds 100-300 MB while it decodes; 8 at once (the
    # per-SCA default) does not fit next to a stitched canvas in ~4 GB.
    workers = max(1, min(args.workers, 4))
    if args.to == 'ds9' and len(selection) > 1:
        _log(f"--to ds9 shows one visit coadd per run; using the first of "
             f"{len(selection)} ({selection[0][0].label}). Pick others with "
             f"--groups.")
        selection = selection[:1]

    root = os.path.join(args.out_dir or '.', 'coadd')
    for g, tiles in selection:
        fns = files[g.label]
        if not fns:
            continue
        out_dir = os.path.join(root, g.label)
        _log(f"{g.label}: {len(fns)} of {g.n_tiles} tile(s)")
        if args.to == 'fits':
            # A few tiles at a time: each is 100 MB per array in memory.
            for i in range(0, len(fns), workers):
                dm_dict = stream_coadd(fns[i:i + workers], res.missions,
                                       max_workers=workers)
                try:
                    to_fits_files_coadd(dm_dict, out_dir=out_dir,
                                        compress=args.compress,
                                        sip_degree=args.sip_degree)
                finally:
                    close_streams(dm_dict)
            continue

        sel_tiles = [t for t in tiles
                     if any(fn.endswith('_coadd.asdf') for fn in t.filenames)]
        b = (coadd_auto_bin(sel_tiles) if str(args.bin).lower() == 'auto'
             else int(args.bin))
        # Check memory before downloading anything (stitch re-checks with
        # the exact canvas once the tiles are in).
        w, h = coadd_extent_px(sel_tiles)
        est_gb = (len(fns) * (_SKYCELL_NPIX / b) ** 2 * 4
                  + (w / b) * (h / b) * 5) / 1e9
        if est_gb > _COADD_MAX_GB:
            _log(f"{g.label}: {len(fns)} tiles at --bin {b} would need "
                 f"~{est_gb:.1f} GB (limit {_COADD_MAX_GB:g}); try --bin "
                 f"{coadd_auto_bin(sel_tiles)} or fewer tiles. Skipping.")
            continue
        try:
            image, wcs, info = stitch_coadd_tiles(
                fns, res.missions, bin=b, max_workers=workers)
        except (ValueError, RuntimeError) as e:
            _log(f"{g.label}: {e}")
            continue
        stem = os.path.join(out_dir, f"{g.label}_bin{b}")
        if args.to == 'mosaic':
            write_mosaic_fits(stem + '.fits', image, wcs,
                              extra=coadd_mosaic_header(info),
                              compress=args.compress)
        if args.to in ('mosaic', 'png'):
            write_coadd_png(image, wcs, stem + '.png',
                            title=coadd_title(g, info, sel_tiles))
        if args.to == 'ds9':
            coadd_to_ds9(image, wcs, ds9_target=args.ds9_target,
                         ds9_frame=args.ds9_frame)
        del image


@roman_cmdlog.logged('roman-fits')
def _cli():
    import argparse
    import warnings
    warnings.filterwarnings('ignore')

    from roman_mast import (
        add_list_data_args, list_data_from_args, print_summary,
    )

    p = argparse.ArgumentParser(
        description="Stream Roman WFI SCAs into FITS files or DS9 (WCS mosaic).",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""\
Selection works in two steps: the standard --program / --pass / --detector /
--visit-id filters find the exposure(s), then --exposures picks which of
those to output. --list first, then re-run without --list.

Every run drops one folder per exposure under --out-dir (default cwd):

    <out-dir>/v{visit_id}_exp{NN}/
        metadata_{visit_id}_exp{NN}.csv    (unless --no-metadata)
        catalog/                            (ds9 mode, unless --no-catalog)
            r..._wfi{NN}_..._cat.parquet    (one per SCA that has a catalog)
            catalog_{visit_id}_exp{NN}.reg  (DS9 regions from all catalogs)
        sca_{NN}.fits                       (fits mode)

Examples:
  # See what's available (no output yet)
  roman-fits --visit-id 0106201001001005001 --list

  # Two SCAs of exposure 1 as FITS under /tmp/wfi/v0106201001001005001_exp01/
  roman-fits --visit-id 0106201001001005001 --exposures 1 --scas 1,10 --out-dir /tmp/wfi

  # All 18 SCAs, RICE compressed
  roman-fits --visit-id 0106201001001005001 --exposures 1 --compress --out-dir /tmp/wfi

  # Both exposures of the visit: one v..._expNN/ folder each
  roman-fits --visit-id 0106201001001005001 --exposures 1-2 --out-dir /tmp/wfi

  # Co-add the two repeats SCA by SCA (same pointing)
  roman-fits --visit-id 0106201001001005001 --exposures 1-2 --stack --out-dir /tmp/wfi

  # Stream to DS9 (needs `ds9 &` running and pyds9 installed); catalog
  # parquets + .reg land in <cwd>/v..._exp01/catalog/
  roman-fits --visit-id 0106201001001005001 --exposures 1 --to ds9

  # Only some SCAs
  python roman_fits.py --program 1039 --execution-plan 2 --pass 4 --observation 7 --sca-only \\
      --exposures 1 --scas 1-6 --to fits

L3 visit coadds (--coadd): MAST cuts each visit + filter into ~100 skycell
tiles (5000x5000 px at 0.055"/px, MJy/sr). --list shows one row per visit +
filter; --groups / --skycells / --near pick tiles. --to mosaic|png|ds9
stitch the tiles into one image (exact, no resampling; --bin auto keeps it
under 8192 px). --to fits writes one FITS per tile, as on MAST.

    <out-dir>/coadd/r{program}_p_v{visit}_{filter}/
        r..._{skycell}_{filter}_coadd.fits        (--to fits)
        r..._{filter}_bin{N}.fits / .png          (--to mosaic; png only: --to png)

  # What L3 coadds exist for program 1043 pass 1?
  python roman_fits.py --program 1043 --pass 1 --coadd --list

  # Whole visit coadd of group 1 as a quick-look PNG + stitched FITS
  python roman_fits.py --program 1043 --pass 1 --coadd --groups 1 --to mosaic

  # Full resolution around one position (tiles covering a 2' radius)
  python roman_fits.py --program 1043 --pass 1 --coadd --groups 1 \\
      --near 294.30 46.10 --radius 2 --bin 1 --to mosaic
""",
    )

    add_list_data_args(p)

    p.add_argument('--exposures', default=None,
                   help="Additional exposure filter, by **filename number** "
                        "(the 4-digit '_NNNN_' field). Accepts ranges: "
                        "'1', '1,3,5', '1-4', or 'all'. If omitted, every "
                        "exposure the query returns is used — combine with "
                        "--exposure N (singular) to pin one via the MAST "
                        "server-side filter. Errors if a requested number "
                        "isn't in the query result.")
    p.add_argument('--scas', default=None,
                   help="Restrict to a subset of SCAs, e.g. '4' or '1-6' or "
                        "'1,3,5'. Default: every SCA the exposure has.")
    p.add_argument('--to', choices=['fits', 'ds9', 'mosaic', 'png'],
                   default='fits',
                   help="Output mode. 'fits' writes per-SCA FITS files; "
                        "'ds9' streams into a running DS9 as a WCS mosaic. "
                        "With --coadd: 'fits' = one FITS per skycell tile, "
                        "'mosaic' = the selected tiles stitched into one FITS "
                        "+ quick-look PNG per visit coadd, 'png' = the PNG "
                        "only, 'ds9' = the stitched image in DS9. "
                        "Default: fits.")
    p.add_argument('--out-dir', default=None,
                   help="Root directory for all per-exposure exports. Each "
                        "exposure gets a subfolder v{visit_id}_exp{NN}/ under "
                        "this root, containing the metadata CSV, the catalog/ "
                        "subfolder (ds9 mode), and — in fits mode — the per-SCA "
                        "FITS files. Default: cwd.")
    p.add_argument('--compress', action='store_true',
                   help='RICE_1 tile-compressed .fits.fz (fits mode only)')
    p.add_argument('--sip-degree', type=int, default=4,
                   help='SIP polynomial degree for gwcs → FITS (default 4)')
    p.add_argument('--no-dq-overlay', action='store_true',
                   help='Skip the DQ (bad-pixel) mask overlay in ds9 mode')
    p.add_argument('--dq-flags', default=None,
                   help=("Render multiple DQ bit masks as separate colored layers "
                         "in DS9. Examples: 'default' (DO_NOT_USE=red, "
                         "SATURATED=orange, JUMP_DET=green, GW_AFFECTED_DATA=cyan, HOT=magenta); "
                         "'DO_NOT_USE,SATURATED' (default palette colors); "
                         "'DO_NOT_USE:red,HOT:magenta' (explicit colors). "
                         "Valid flag names: "
                         "DO_NOT_USE(bit 0), SATURATED(1), JUMP_DET(2), DROPOUT(3), "
                         "GW_AFFECTED_DATA(4), PERSISTENCE(5), AD_FLOOR(6), OUTLIER(7), "
                         "UNRELIABLE_ERROR(8), NON_SCIENCE(9), DEAD(10), HOT(11), "
                         "WARM(12), LOW_QE(13), TELEGRAPH(15), NONLINEAR(16), "
                         "BAD_REF_PIXEL(17), NO_FLAT_FIELD(18), NO_GAIN_VALUE(19), "
                         "NO_LIN_CORR(20), NO_SAT_CHECK(21), UNRELIABLE_BIAS(22), "
                         "UNRELIABLE_DARK(23), UNRELIABLE_SLOPE(24), UNRELIABLE_FLAT(25), "
                         "UNRELIABLE_RESET(28), OTHER_BAD_PIXEL(30), REFERENCE_PIXEL(31)."))
    p.add_argument('--no-catalog', action='store_true',
                   help='Skip the L4 per-SCA catalog (cat_sca) source overlay '
                        'in ds9 mode. By default, if a catalog exists on MAST '
                        "for each SCA it's downloaded and drawn as regions.")
    p.add_argument('--catalog-radius', type=float, default=0.4,
                   help='DS9 region radius (arcsec) for catalog sources '
                        '(default 0.4)')
    p.add_argument('--catalog-color', default='green',
                   help='DS9 color for point-like catalog sources '
                        '(is_extended=False). Default green.')
    p.add_argument('--catalog-extended-color', default='yellow',
                   help='DS9 color for extended catalog sources '
                        '(is_extended=True). Set to "same" to use '
                        '--catalog-color for everything. Default yellow.')
    p.add_argument('--catalog-label', choices=['none', 'id', 'mag', 'full'],
                   default='full',
                   help="What to store in each region's text= field. 'none' = "
                        "empty, 'id' = SCA{NN}.{label}, 'mag' = Kron AB mag, "
                        "'full' = 'SCA{NN}.{label}  m={mag}±{err}' (default). "
                        "By default DS9 renders these only when a region is "
                        "selected — use --catalog-show-labels for always-on.")
    p.add_argument('--catalog-show-labels', action='store_true',
                   help='Always render region labels in DS9. Default: labels '
                        'stay in region metadata but hidden until a source '
                        'is clicked (via "regions showtext no").')
    p.add_argument('--catalog-include-flagged', action='store_true',
                   help='Include sources with non-zero warning_flags. Default '
                        'drops them (saturation / edge / contamination).')
    p.add_argument('--catalog-dir', default=None,
                   help='Override the per-exposure catalog folder location. '
                        'Default: <exposure folder>/catalog/. One file per '
                        'SCA (native MAST parquet), plus the combined .reg '
                        'file DS9 loads.')
    p.add_argument('--ds9-target', default=None,
                   help='DS9 XPA target name (ds9 mode). Default: first DS9 found.')
    p.add_argument('--ds9-frame', type=int, default=None,
                   help='DS9 frame number to load into (ds9 mode). Selects or '
                        'creates that frame without touching others — run once '
                        'per frame to set up a blink sequence. Default: delete '
                        'all frames and create a new one.')
    p.add_argument('--workers', type=int, default=8,
                   help='Concurrent SCA streams (default 8). Set to 1 for '
                        'the old sequential path.')
    p.add_argument('--no-metadata', action='store_true',
                   help='Skip the per-exposure metadata CSV (written by default '
                        'alongside FITS/DS9 output, since we already streamed '
                        'the data).')
    p.add_argument('--metadata-dir', default=None,
                   help='Override the per-exposure metadata CSV location. '
                        'Default: <exposure folder>/. CSVs are dropped into '
                        'this directory directly (no per-exposure subfolder).')
    p.add_argument('--list', action='store_true',
                   help='Just list the matching exposures and exit without '
                        'streaming anything.')
    p.add_argument('--max-rows', type=int, default=50,
                   help='Max exposures to show in the summary (default 50)')
    p.add_argument('--coadd', action='store_true',
                   help='Stream coadd mosaic tiles (product_type=p_visit_coadd) '
                        'instead of per-SCA exposures. Implies --kinds coadd '
                        'if --kinds is not already set.')
    p.add_argument('--groups', default=None,
                   help="--coadd: which visit coadds (visit + filter) to use, "
                        "by the '#' column of --list: '1', '1,3', '2-5'. "
                        "--stack: which --group-by groups to stack, by the "
                        "number `--stack --list` shows. "
                        "Default: every group the query returns.")
    p.add_argument('--groups-json', default=None, metavar='PATH',
                   help="--stack --list: also write the groups and their "
                        "members to PATH as JSON (what roman-group-batch "
                        "plans its SLURM array from).")
    p.add_argument('--skycells', default=None,
                   help="--coadd: keep only these skycell tiles, comma-"
                        "separated names or patterns, e.g. "
                        "'292p46x55y68' or '292p46x5*'.")
    p.add_argument('--near', nargs=2, type=float, metavar=('RA', 'DEC'),
                   default=None,
                   help="--coadd: keep only tiles covering this position "
                        "(degrees), or within --radius of it.")
    p.add_argument('--radius', type=float, default=0.0,
                   help="--coadd: radius in arcmin for --near (default 0: "
                        "just the tile(s) containing the position).")
    p.add_argument('--bin', default='auto',
                   help="--coadd --to mosaic/png/ds9: block-average factor "
                        "(1 = native 0.055\"/px). 'auto' (default) keeps the "
                        "stitched image under 8192 px on its long side.")
    p.add_argument('--max-tiles', type=int, default=200,
                   help="--coadd: refuse to stream more than this many tiles "
                        "in one run (default 200; one visit coadd is ~100 "
                        "tiles of ~33 MB each).")
    p.add_argument('--stack', action='store_true',
                   help='Co-add the selected exposures into one per-SCA FITS '
                        'set. Exposures at the same pointing are added pixel '
                        'by pixel (same SCA); dithered ones are reprojected '
                        'onto the first exposure\'s SCA grids (see '
                        '--stack-reproject). Streams one exposure at a time, '
                        'so peak RAM is independent of the number of '
                        'exposures. Feed the output dir to '
                        '`roman-phot --stack-dir`.')
    p.add_argument('--stack-weight', choices=['ivar', 'uniform'], default='ivar',
                   help="Weighting for --stack. 'ivar' (default) = inverse "
                        "variance from the err array (reprojected "
                        "stacks: one weight per input SCA, 1 / median err² "
                        "over clean pixels, so a star's own Poisson noise "
                        "doesn't pull its interpolated peak down). 'uniform' "
                        "= plain mean. Both drop bad-pixel DQ bits (DO_NOT_USE, "
                        "DEAD, HOT, WARM, missing calibration) and use "
                        "JUMP_DET pixels only where no exposure without the "
                        "flag covers the spot (bright star cores); other bits "
                        "(GW_AFFECTED_DATA, PERSISTENCE, …) are kept.")
    p.add_argument('--group-by', metavar='FIELDS',
                   help='Comma-separated field(s) to partition the matched '
                        'exposures into independent stack groups. Each group '
                        'produces its own output directory. Valid fields: '
                        'program, execution_plan, pass, segment, observation, '
                        'visit, visit_id, exposure, optical_element (alias: '
                        'filter), detector, and dither: same program + '
                        'filter, boresight within --dither-radius of the '
                        'group\'s first exposure (finds dither patterns '
                        'automatically; combine with other fields, e.g. '
                        '`observation,dither`). Example: `--exposure 1 '
                        '--group-by observation` → one stack per observation '
                        'of exposure 1. No effect without --stack.')
    p.add_argument('--allow-mixed-filter', action='store_true',
                   help='Permit a --stack group whose members span different '
                        'optical_elements. By default this is an error '
                        '(stacking across filters is almost always a mistake).')
    p.add_argument('--no-stack-interpolate', action='store_true',
                   help='Skip Gaussian-kernel interpolation over same-SCA '
                        'stack pixels that no exposure could fill (a bad DQ '
                        'bit, e.g. DO_NOT_USE, DEAD, HOT or WARM, in every '
                        'exposure); leave them as NaN instead. Other DQ bits '
                        '(GW_AFFECTED_DATA, PERSISTENCE, …) count as good '
                        'pixels and JUMP_DET only loses to unflagged '
                        'exposures, so these are isolated pixels.')
    p.add_argument('--stack-reproject', choices=['auto', 'always', 'never'],
                   default='auto',
                   help="How --stack combines a group. 'auto' (default): "
                        "reproject when the MAST pointings (boresight + PA_V3) "
                        "say some member lands > 0.5 px from the first "
                        "exposure anywhere in the field, else the same-SCA "
                        "stack. 'always' / 'never' force one or the other. "
                        "Reprojected stacks are on the first exposure's SCA "
                        "grids (native 0.11\" pixels) and carry ERR, DQ and "
                        "NEXP (exposures per pixel) extensions. FITS output "
                        "only.")
    p.add_argument('--stack-pad', type=int, default=0, metavar='PX',
                   help='Reprojected stacks: grow each output SCA by PX pixels '
                        'on every side so gap-filling dithers fill the chip '
                        'gaps. Neighbouring padded SCAs overlap, so sources '
                        'near a gap appear in both. roman-phot --stack-dir '
                        'still writes catalogs for padded SCAs, but its '
                        'background maps assume the 4088-px detector grid and '
                        'fail. Default 0 (the reference SCA footprint only).')
    p.add_argument('--no-stack-register', action='store_true',
                   help='Reprojected stacks: trust the WCS. By default each '
                        'input SCA is cross-correlated against the reference '
                        'exposure in 1024-px tiles after resampling, an '
                        'affine correction is fitted and applied, and the '
                        'result is re-measured; inputs still off by > 0.5 px '
                        'are left out. Everything goes to '
                        'stack_alignment.csv.')
    p.add_argument('--stack-destripe', action='store_true',
                   help='Subtract each input SCA\'s row stripes (offsets '
                        'common to a whole detector row, left by 1/f read '
                        'noise and a fixed row pattern) before stacking. '
                        'Measured per row from the clipped sky of the 32 '
                        'readout channels, high-passed along y, so sky '
                        'gradients and extended light stay; rows where the '
                        'channels disagree (crowded fields) are left mostly '
                        'alone. Off by default.')
    p.add_argument('--stack-destripe-window', type=int, default=None,
                   metavar='ROWS',
                   help='--stack-destripe: running-median length along y '
                        '(rows, default 513). Structure slower than this '
                        'is kept as sky.')
    from roman_clean import add_clean_args
    add_clean_args(p)
    p.add_argument('--stack-dumo', action='store_true',
                   help='Stack (and drizzle) data + dumo, the uniform-weight '
                        'ramp fit, instead of data: each input SCA gets its '
                        'L2 dumo added on its own detector grid before '
                        'resampling, JUMP_DET pixels as roman-phot\'s *_dumo '
                        'columns (roman_dumo, --dumo-jumps clip). Header '
                        'STKDUMO. Off by default.')
    p.add_argument('--stack-max-shift', type=float, default=50.0, metavar='PX',
                   help='Largest registration correction (px) accepted; '
                        'inputs needing more are left out. Default 50.')
    p.add_argument('--stack-oversample', type=int, default=1, metavar='N',
                   help='Also drizzle the stack onto a finer grid: every '
                        'native 0.11" pixel split into N x N (2 = 0.055"/px). '
                        'Needs exposures dithered by fractions of a pixel; '
                        'the phase plot and drizzle_inputs.csv show which '
                        'sub-pixel positions were sampled. Written to '
                        'drizzle_xN/ next to the native stack (which is '
                        'still made, so roman-phot --stack-dir works). '
                        'Forces the reprojected stack. Default 1 (off).')
    p.add_argument('--stack-pixfrac', type=float, default=0.7, metavar='F',
                   help='--stack-oversample: drizzle drop size as a fraction '
                        'of the input pixel (default 0.7). Smaller is '
                        'sharper but noisier and leaves holes when the '
                        'dithers miss sub-pixel positions.')
    p.add_argument('--stack-box', type=int, nargs=4, default=None,
                   metavar=('X0', 'X1', 'Y0', 'Y1'),
                   help='--stack-oversample: drizzle only this box of the '
                        'reference SCA (pixels, end-exclusive), e.g. '
                        '1532 2556 1532 2556 for the central 1024 px. The '
                        'whole SCA at N=2 is 8176 px square (a 1 GB FITS '
                        'file and ~6 GB of scratch per SCA).')
    p.add_argument('--dither-radius', type=float, default=600.0,
                   metavar='ARCSEC',
                   help='--group-by dither: largest boresight offset from a '
                        'group\'s first exposure (default 600" = 10\'; WFI '
                        'mosaic tiles step by ≥ 0.4°).')
    p.add_argument('--dither-max-roll', type=float, default=1.0, metavar='DEG',
                   help='--group-by dither: largest PA_V3 difference from the '
                        'group\'s first exposure (default 1°). Use a negative '
                        'value for no limit.')

    args = p.parse_args()
    if args.clean and not args.stack:
        p.error('--clean works on stacks here (--stack); roman-clean apply cleans single SCAs')

    # Parse --dq-flags into (name, bit, color) tuples up front so any bad
    # flag name errors before we hit the network.
    dq_flags_parsed = None
    if getattr(args, 'dq_flags', None):
        try:
            dq_flags_parsed = _parse_dq_flags_spec(args.dq_flags)
        except ValueError as e:
            p.error(str(e))

    if getattr(args, 'l2_dir', None) and (
            getattr(args, 'coadd', False) or getattr(args, 'kinds', None)):
        p.error('--l2-dir reads per-SCA _cal.asdf files only: drop --coadd / --kinds')

    # Propagate --coadd into the kinds/product-type before the MAST query.
    if getattr(args, 'coadd', False) and not getattr(args, 'kinds', None):
        args.kinds = 'coadd'
        args.sca_only = False

    # If --kinds specifies only coadd-family kinds, auto-route through the
    # coadd flow — --coadd flag is optional in that case.
    from roman_mast import _resolve_kinds, is_coadd_only
    kinds_arg = getattr(args, 'kinds', None)
    if kinds_arg:
        raw = str(kinds_arg).strip()
        kinds_list = raw if raw.lower() in ('all', '*') else [
            k.strip() for k in raw.split(',') if k.strip()
        ]
        try:
            _resolved = _resolve_kinds(kinds_list, None)
            if is_coadd_only(_resolved):
                args.coadd = True
                args.sca_only = False
        except ValueError:
            pass

    if args.groups_json and not (args.list and args.stack):
        p.error('--groups-json goes with --stack --list')
    if args.to in ('mosaic', 'png') and not getattr(args, 'coadd', False):
        p.error(f"--to {args.to} is for L3 coadds; add --coadd "
                f"(per-SCA exposures: use roman-color --gray for a PNG)")
    bin_arg = str(args.bin).strip().lower()
    if bin_arg != 'auto' and not (bin_arg.isdigit() and int(bin_arg) >= 1):
        p.error(f"--bin must be 'auto' or a positive integer, got {args.bin!r}")

    res = list_data_from_args(args)

    coadd_sel = None
    if getattr(args, 'coadd', False):
        from roman_mast import parse_int_spec
        skycells = ([x.strip() for x in args.skycells.split(',') if x.strip()]
                    if args.skycells else None)
        try:
            coadd_sel = select_coadd_tiles(
                res.coadd_groups, indices=parse_int_spec(args.groups),
                skycells=skycells, near=args.near,
                radius_arcmin=args.radius)
        except ValueError as e:
            p.error(str(e))

    if args.list:
        print_summary(res, max_rows=args.max_rows)
        if coadd_sel is not None and (args.groups or args.skycells or args.near):
            from roman_mast import print_coadd_tiles
            n = sum(len(t) for _, t in coadd_sel)
            print(f"\n  Selected: {n} tile(s) in {len(coadd_sel)} group(s)")
            for g, tiles in coadd_sel:
                print(f"\n  {g.label}  ({len(tiles)} of {g.n_tiles} tiles)")
                print_coadd_tiles(tiles, max_rows=args.max_rows)
        # When --stack is also set, show what each stack will combine so the
        # user can sanity-check the grouping before actually streaming.
        if getattr(args, 'stack', False):
            try:
                indices = _resolve_exposure_keys(res, args.exposures)
            except ValueError as e:
                print(f"\n[--stack preview] cannot resolve --exposures: {e}")
                return
            all_exps = [res.select(i) for i in indices]
            group_by = None
            if getattr(args, 'group_by', None):
                group_by = [s.strip() for s in args.group_by.split(',') if s.strip()]
            try:
                groups = _select_groups(
                    _group_exposures(all_exps, group_by,
                                     **_dither_kwargs(args)),
                    args.groups)
            except ValueError as e:
                print(f"\n[--stack preview] {e}")
                if args.groups_json:
                    raise SystemExit(1)
                return
            from roman_stack import max_shift_px, pointing_offset
            gb_desc = (f" by {','.join(group_by)}" if group_by else "")
            print(f"\n--stack preview: {len(all_exps)} exposure(s) → "
                  f"{len(groups)} group(s){gb_desc}")
            methods = {}
            for k, label, members in groups:
                filters = sorted({(m.optical_element or '?') for m in members})
                methods[k] = ('reproject' if _stack_reprojects(args, members)
                              else 'same-SCA')
                print(f"  {k}. {label}: {len(members)} exposure(s) "
                      f"[{','.join(filters)}] → {methods[k]}")
                for m in members:
                    off = pointing_offset(m, members[0])
                    shift = max_shift_px(m, members[0])
                    where = ('pointing unknown' if off is None else
                             f'dx={off[0]:+8.2f}" dy={off[1]:+8.2f}" '
                             f'dPA={off[3]:+.3f}° (≤{shift:.1f} px)')
                    print(f"    - visit_id={m.visit_id} exp={m.exposure:04d} "
                          f"{m.optical_element or '?'}  {where}")
            if args.groups_json:
                from roman_mast import parse_int_spec
                write_groups_json(
                    args.groups_json, 'roman-fits', groups,
                    group_by=group_by, scas=parse_int_spec(args.scas),
                    names={k: _stack_label(m[0], label, len(m), group_by)
                           for k, label, m in groups},
                    extra={k: dict(method=v) for k, v in methods.items()})
        return

    # --coadd: L3 skycell tiles, one visit coadd (visit + filter) at a time.
    if getattr(args, 'coadd', False):
        _run_coadd(args, res, coadd_sel)
        return

    if res.n_exposures == 0:
        print_summary(res, max_rows=args.max_rows)
        print("\nNo exposures match — nothing to output.")
        return

    indices = _resolve_exposure_keys(res, args.exposures)
    scas = None
    if args.scas is not None:
        from roman_mast import parse_int_spec
        scas = parse_int_spec(args.scas)

    # --stack: co-add the selected exposures same-SCA. If --group-by is given,
    # partition them first and emit one stack per group.
    if getattr(args, 'stack', False):
        all_exps = [res.select(i) for i in indices]
        group_by = None
        if getattr(args, 'group_by', None):
            group_by = [s.strip() for s in args.group_by.split(',') if s.strip()]
        try:
            groups = _select_groups(
                _group_exposures(all_exps, group_by, **_dither_kwargs(args)),
                args.groups)
        except ValueError as e:
            p.error(str(e))
        # When --out-dir is given, honor it verbatim (flat: one dir per group
        # directly under it). Otherwise mirror roman-phot's layout:
        #   <output_root>/<program>/exposures/<stack_label>/
        # so `roman-phot --stack-dir` and downstream merge tools see stacks
        # the same way they see per-exposure outputs.
        if args.out_dir:
            root = args.out_dir
            use_program_layout = False
        else:
            root = _phot_output_root(quiet=False)
            use_program_layout = True

        if args.to == 'ds9' and len(groups) > 1:
            raise SystemExit(
                '[roman_fits] ERROR: --group-by with multiple groups is not '
                'supported for --to ds9 (would need N DS9 frames); use '
                '--to fits.'
            )

        _log(f"--stack: {len(all_exps)} exposure(s) → {len(groups)} group(s)"
             + (f" by {','.join(group_by)}" if group_by else ""))

        reproject = {label: _stack_reprojects(args, exps)
                     for _k, label, exps in groups}
        from roman_destripe import destripe_kwargs
        destripe = destripe_kwargs(args.stack_destripe,
                                   args.stack_destripe_window)
        from roman_clean import cleaner_from_args
        clean = cleaner_from_args(args)
        if args.to == 'ds9' and any(reproject.values()):
            raise SystemExit(
                '[roman_fits] ERROR: reprojected stacks are FITS-only; use '
                '--to fits (or --stack-reproject never).'
            )

        for _k, label, exps in groups:
            if len(exps) < 2:
                _log(f"WARNING: group {label!r} has only {len(exps)} exposure(s); "
                     "proceeding (stack of 1 is just a pass-through).")
            _check_group_homogeneity(
                exps, label, allow_mixed_filter=args.allow_mixed_filter,
                reproject=reproject[label],
            )
            first = exps[0]
            # Dir name: visit prefix + group tag (when grouping) + stackNN.
            stack_label = _stack_label(first, label, len(exps), group_by)
            if args.stack_dumo:
                stack_label += '_dumo'   # never overwrite the data stack
            if use_program_layout:
                program = (f'{first.program:05d}' if first.program is not None
                           else first.visit_id[:5])
                exp_dir = os.path.join(root, program, 'exposures', stack_label)
            else:
                exp_dir = os.path.join(root, stack_label)
            os.makedirs(exp_dir, exist_ok=True)
            _log(f"  group {label!r}: {len(exps)} exposure(s) → {exp_dir}"
                 f" ({'reprojected' if reproject[label] else 'same-SCA'})")

            if reproject[label]:
                from roman_stack import stack_exposures_reproject
                stack_exposures_reproject(
                    exps, res.missions, out_dir=exp_dir, scas=scas,
                    pad=args.stack_pad, weight=args.stack_weight,
                    register=not args.no_stack_register,
                    max_shift_reg=args.stack_max_shift,
                    max_workers=min(args.workers, 3),
                    compress=args.compress, sip_degree=args.sip_degree,
                    destripe=destripe,
                    oversample=args.stack_oversample,
                    pixfrac=args.stack_pixfrac, box=args.stack_box,
                    dumo=(dict(jumps='clip') if args.stack_dumo else None),
                    clean=clean,
                )
                if clean is not None:
                    clean.write_csv(exp_dir)
                continue
            if args.stack_dumo:
                raise SystemExit('[roman_fits] ERROR: --stack-dumo needs a reprojected '
                                 'stack (--stack-reproject always)')

            stacked = stack_exposures_same_sca(
                exps, res.missions, scas=scas,
                max_workers=args.workers, weight=args.stack_weight,
                interpolate=not args.no_stack_interpolate,
                destripe=destripe, clean=clean,
            )
            if clean is not None:
                clean.write_csv(exp_dir)
            try:
                if args.to == 'fits':
                    # Same member cards as a reprojected stack, so
                    # readers (roman-color titles) know what went in.
                    members = [('NCOMBINE', len(exps), 'Exposures in the stack'),
                               ('STKMETH', 'same-sca', 'roman-fits --stack method'),
                               ('STKWGHT', args.stack_weight, 'Stack weighting'),
                               ('STKDSTRP', (destripe or {}).get('window', 0),
                                'Row destripe window (rows); 0 = off')]
                    members += [(f'STK{j:03d}', f'{e.visit_id}_{e.exposure:04d}', '')
                                for j, e in enumerate(exps[:999], start=1)]
                    to_fits_files(
                        stacked, first,
                        out_dir=exp_dir,
                        compress=args.compress,
                        sip_degree=args.sip_degree,
                        extra_header=members,
                    )
                else:  # ds9 (only reachable when len(groups) == 1)
                    to_ds9(
                        stacked, first,
                        sip_degree=args.sip_degree,
                        dq_overlay=not args.no_dq_overlay,
                        dq_flags=dq_flags_parsed,
                        ds9_target=args.ds9_target,
                        ds9_frame=args.ds9_frame,
                    )
            finally:
                close_streams(stacked)
        return

    write_metadata = not args.no_metadata
    _log(f"Dispatching {len(indices)} exposure(s) → {args.to}"
         + (" (+ metadata CSV)" if write_metadata else ""))

    if write_metadata:
        # Import lazily so a missing roman_metadata (or its deps) doesn't
        # kill FITS/DS9 output for users who don't want the CSV anyway.
        from roman_metadata import write_metadata_csv

    for idx in indices:
        exp = res.select(idx)

        # One folder per exposure holds every export for that exposure. Layout:
        #   <exp_dir>/
        #       metadata_{visit}_exp{NN}.csv     (unless --no-metadata)
        #       catalog/                          (ds9 mode, unless --no-catalog)
        #           r..._wfi{NN}_..._cat.parquet
        #           catalog_{visit}_exp{NN}.reg
        #       sca_{NN}.fits                     (fits mode)
        # --out-dir sets the root; each exposure gets its own v..._exp.. folder
        # under it. --metadata-dir / --catalog-dir override the sink location
        # if a user wants to route them elsewhere (they don't get the per-
        # exposure subfolder in that case — the escape hatch is meant to be
        # simple).
        root = args.out_dir or '.'
        exp_dir = os.path.join(
            root, f'v{exp.visit_id}_exp{exp.exposure:02d}',
        )
        os.makedirs(exp_dir, exist_ok=True)

        # `out_dir` is the argument to `to_fits_files` — for fits mode it's
        # exp_dir directly (SCAs land at the top of the exposure folder).
        out_dir = exp_dir if args.to == 'fits' else None

        # Where to write the metadata CSV.
        if write_metadata:
            meta_dir = args.metadata_dir if args.metadata_dir is not None else exp_dir
            os.makedirs(meta_dir, exist_ok=True)
            meta_path = os.path.join(
                meta_dir,
                f'metadata_{exp.visit_id}_exp{exp.exposure:02d}.csv',
            )

        # One stream feeds every sink. `stream_materialized` reads each SCA's
        # data arrays into memory as soon as it's opened, so sinks running
        # tens of seconds later never re-hit the 60 s pre-signed S3 URL.
        dm_dict = stream_materialized(
            exp, res.missions, scas=scas, max_workers=args.workers,
        )
        try:
            if write_metadata:
                try:
                    write_metadata_csv(dm_dict, exp, output=meta_path)
                except Exception as e:
                    _log(f"WARNING: metadata CSV failed for exp "
                         f"{exp.visit_id}/{exp.exposure:02d}: {e}")

            if args.to == 'fits':
                to_fits_files(
                    dm_dict, exp,
                    out_dir=out_dir,
                    compress=args.compress,
                    sip_degree=args.sip_degree,
                )
            else:  # ds9
                # Download L4 catalogs (parquet — can't stream, has to hit
                # disk). Skipped whole-cloth when --no-catalog is set so we
                # don't pay for the HTTP GETs users don't want. Otherwise
                # we save them into --catalog-dir (default cwd) — same
                # spirit as the metadata CSV: we're already fetching, so
                # keep the file for offline reuse.
                catalog_paths = None
                if not args.no_catalog:
                    cat_dir = (args.catalog_dir if args.catalog_dir is not None
                               else os.path.join(exp_dir, 'catalog'))
                    os.makedirs(cat_dir, exist_ok=True)
                    catalog_paths = download_catalogs(
                        exp, res.missions, scas=scas,
                        out_dir=cat_dir, max_workers=args.workers,
                    )
                    # Drop the assembled DS9 region file alongside so users
                    # can reload it without re-running the whole pipeline.
                # 'same' → single-color mode (opt out of the point/extended split).
                ext_color = (None if args.catalog_extended_color == 'same'
                             else args.catalog_extended_color)
                if any(p is not None for p in catalog_paths.values()):
                    reg_path = os.path.join(
                        cat_dir,
                        f'catalog_{exp.visit_id}_exp{exp.exposure:02d}.reg',
                    )
                    try:
                        reg_text = _build_region_text(
                            catalog_paths,
                            radius_arcsec=args.catalog_radius,
                            color=args.catalog_color,
                            extended_color=ext_color,
                            include_flagged=args.catalog_include_flagged,
                            label_mode=args.catalog_label,
                        )
                        with open(reg_path, 'w') as fh:
                            fh.write(reg_text)
                        _log(f"Wrote DS9 region file → {reg_path}")
                    except Exception as e:
                        _log(f"WARNING: could not write region file "
                             f"{reg_path}: {type(e).__name__}: {e}")
                to_ds9(
                    dm_dict, exp,
                    sip_degree=args.sip_degree,
                    dq_overlay=not args.no_dq_overlay,
                    dq_flags=dq_flags_parsed,
                    catalog_paths=catalog_paths,
                    catalog_radius_arcsec=args.catalog_radius,
                    catalog_color=args.catalog_color,
                    catalog_extended_color=ext_color,
                    catalog_include_flagged=args.catalog_include_flagged,
                    catalog_label_mode=args.catalog_label,
                    catalog_show_labels=args.catalog_show_labels,
                    ds9_target=args.ds9_target,
                    ds9_frame=args.ds9_frame,
                )
        finally:
            close_streams(dm_dict)


main = _cli

if __name__ == '__main__':
    _cli()
