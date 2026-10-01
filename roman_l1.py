"""L1 → L2 for Roman WFI: run romancal's exposure pipeline on a streamed ramp.

MAST has no L2 (`_cal`) file for some exposures — darks (`WFI_IM_DARK`) are
archived as L1 `_uncal` ramps only. `calibrate()` takes one streamed L1
ScienceRawModel and runs `romancal.pipeline.ExposurePipeline` on it in
memory, returning the L2 ImageModel (rate image in DN/s, plus dq/err and a
gwcs from assign_wcs). Everything downstream (FITS, DS9, stacks, PNGs)
consumes it like a `_cal` file.

The pipeline picks its own steps for the exposure type, exactly as the
Roman SDP would: dq_init, saturation, refpix, dark_decay, wfi18_transient,
linearity, rampfit, dark_current, assign_wcs, photom; flat_field only for
WFI_IMAGE. `source_catalog` and `tweakreg` are always skipped here (they
make the L2 catalog and absolute astrometry, which these tools don't use).
`skip` drops more, e.g. ``('dark_current',)`` keeps the dark signal in a
dark instead of subtracting the reference dark.

Reference files come from CRDS. Unless already set, `CRDS_SERVER_URL`
defaults to the public Roman server and `CRDS_PATH` to ``~/crds_cache``.
The first run on a detector downloads ~2.1 GB of reference files for it.

Memory grows with the number of resultants: a 6-resultant ramp peaked at
~3.5 GB with refpix skipped; a 9-resultant one needed more than 4 GB, and
refpix adds more. So `slot()` lets only one SCA through at a time.
"""

from __future__ import annotations

import logging
import os
import threading
import time
import warnings

from roman_mast import _log

CRDS_SERVER_DEFAULT = 'https://roman-crds.stsci.edu'
CRDS_PATH_DEFAULT = os.path.join('~', 'crds_cache')

# Steps that build the L2 source catalog and align it to Gaia. Not needed
# for images, and the pipeline already skips them for non-WFI_IMAGE types.
ALWAYS_SKIP = ('source_catalog', 'tweakreg')

# stpipe/romancal log every step at INFO, several lines each. Keep warnings.
_QUIET_LOGGERS = ('stpipe', 'romancal', 'stcal', 'CRDS', 'crds')

# One SCA in the pipeline at a time (memory, see module docstring).
_SLOT = threading.Semaphore(1)


def slot():
    """Context manager: hold it while streaming + calibrating one SCA."""
    return _SLOT


def _setup_crds():
    """Default the CRDS env vars (must happen before crds is imported)."""
    os.environ.setdefault('CRDS_SERVER_URL', CRDS_SERVER_DEFAULT)
    os.environ.setdefault('CRDS_PATH', os.path.expanduser(CRDS_PATH_DEFAULT))


def _pipeline():
    """Import romancal's ExposurePipeline, with a clear error if missing."""
    _setup_crds()
    try:
        from romancal.pipeline import ExposurePipeline
    except ImportError as e:
        raise ImportError(
            "L1 → L2 needs romancal (pip install romancal). "
            f"Import failed: {e}"
        ) from e
    for name in _QUIET_LOGGERS:
        logging.getLogger(name).setLevel(logging.WARNING)
    # exposure_pipeline.py pins its own logger to DEBUG at import time.
    logging.getLogger('romancal.pipeline.exposure_pipeline').setLevel(
        logging.WARNING)
    return ExposurePipeline


def step_names() -> list:
    """Step names `skip` accepts (romancal's ExposurePipeline aliases)."""
    return list(_pipeline().step_defs)


def parse_skip(spec) -> tuple:
    """'dark_current,refpix' → ('dark_current', 'refpix'); validates names.

    Imports romancal even for an empty spec, so a missing install fails
    before anything is streamed.
    """
    valid = step_names()
    names = tuple(s.strip() for s in str(spec or '').split(',') if s.strip())
    bad = [n for n in names if n not in valid]
    if bad:
        raise ValueError(f"Unknown romancal step(s) {bad}. Valid: {valid}")
    return names


def is_l1(dm) -> bool:
    """True for an L1 ramp (ScienceRawModel), i.e. something to calibrate."""
    from roman_datamodels import datamodels as rdd
    return isinstance(dm, rdd.ScienceRawModel)


def calibrate(dm, *, skip=(), label: str = '', timings=None):
    """Run the exposure pipeline on one L1 model; return the L2 ImageModel.

    Non-L1 models are returned unchanged. The input's arrays must already
    be in memory (the 60 s MAST URL is long gone by the later steps).
    """
    if not is_l1(dm):
        return dm
    ExposurePipeline = _pipeline()
    skips = tuple(dict.fromkeys((*ALWAYS_SKIP, *skip)))
    exp_type = str(dm.meta.exposure.type)
    t0 = time.perf_counter()
    # configure_log=False: stpipe would otherwise reset these loggers to INFO.
    # The ramp fitter warns once per chunk on NaN/overflow pixels (hundreds
    # of lines); asdf warns that CRDS files were written by older packages.
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        warnings.filterwarnings('ignore', module='asdf')
        result = ExposurePipeline.call(
            dm, steps={name: {'skip': True} for name in skips},
            configure_log=False)
    model = result[0] if isinstance(result, tuple) else result
    dt = time.perf_counter() - t0
    if timings is not None:
        timings['calibrate'] = dt
    extra = [s for s in skips if s not in ALWAYS_SKIP]
    _log(f"{label + ': ' if label else ''}L1 → L2 ({exp_type}) in {dt:.0f}s"
         + (f", skipped {','.join(extra)}" if extra else ''))
    return model
