"""Roman MAST tools — clean foundation for streaming Roman WFI data.

This module is the starting point for the rewritten roman-mast-tools stack.
Every future tool (streaming, plotting, export, ...) should build on the
primitives here rather than re-implementing them.

Public surface
--------------
    connect(token=None)          → authenticated MastMissions session
    list_data(**filters)         → search MAST, return DataResults
    print_summary(res)           → human-readable dump of a DataResults
    stream_exposure(exp, ...)    → stream every SCA of one exposure into memory
    DataResults                  → dataclass with results / products / filenames
                                    / exposures  (grouped per (visit_id, exp))
                                    + .select(key) / .stream(key) helpers
                                    + .to_fits(key, ...) / .to_ds9(key, ...)
                                      one-liners (see roman_fits.py)
    Exposure                     → one exposure: visit_id, exp #, filter, SCAs,
                                    filenames — the natural display unit

Every filter argument is optional. Omitting a filter means "return whatever
MAST has for that field" — passing no filters at all returns every Roman
product MAST knows about (be prepared for it to be large / slow).

Filter reference
----------------
    program         : int             — APT program ID (e.g. 1062)
    execution_plan  : int             — execution plan within the program (e.g. 1)
    pass_           : int             — pass within the execution plan (e.g. 1)
    segment         : int             — segment within the pass
    observation     : int             — observation within the segment
    visit           : int             — visit within the observation
    detector        : str | int       — 'WFI04' / 'wfi04' / 4  → 'WFI04'
    visit_id        : str             — full ID or wildcard, e.g. '01062010010010*'
    exposure        : int             — matches last 4 digits of observation_id
    optical_element : str             — e.g. 'F062', 'F129'
    exposure_type   : str             — e.g. 'WFI_IMAGE', 'WFI_DARK'
    product_type    : str             — 'l2' (raw per-SCA exposures) or
                                        'p_visit_coadd' (mosaic tiles). Set
                                        via sca_only=True as a shortcut.
    sca_only        : bool            — shortcut for product_type='l2'; drops
                                        mosaic tiles from the results.
    data_level      : 1 | 2 | 'gw' | None
                                        1 → _uncal, 2 → _cal, 'gw' → _gw,
                                        None → no product-suffix filter (returns
                                        every product kind: cal, uncal, cat,
                                        wcs, segm, ...)

Example
-------
    >>> from roman_mast import list_data, print_summary
    >>> res = list_data(program=1062, pass_=1, observation=5, detector='WFI04')
    >>> print_summary(res)
    >>> [str(f) for f in res.filenames][:2]
    ['r0106201001001005001_0001_wfi04_f158_cal.asdf', 'r0106201001001005001_0002_wfi04_f158_cal.asdf']
"""

# Null keyring so headless envs don't hit DBus/SecretService.
import keyring
import keyring.backends.null
keyring.set_keyring(keyring.backends.null.Keyring())

import fnmatch
import os
import re
import sys
import time
import warnings
from contextlib import contextmanager
from dataclasses import dataclass, field
from typing import Any, Optional

from astroquery.mast import MastMissions, Conf
from requests.adapters import HTTPAdapter as _HTTPAdapter

import roman_cmdlog


# ---------------------------------------------------------------------------
# Diagnostics
# ---------------------------------------------------------------------------

# Toggle at runtime with roman_mast.VERBOSE = False (or --quiet on the CLI).
VERBOSE = True

# Temporary: MAST OPS is cleared before launch; point to the I&T instance instead.
# Set this to 'https://mastint.stsci.edu' (or pass --server on the CLI) while
# the production archive is unavailable.  Reset to None when OPS is live again.
MAST_SERVER = None #'https://mastint.stsci.edu'

def _log(msg):
    if VERBOSE:
        print(f"[roman_mast] {msg}", file=sys.stderr, flush=True)


@contextmanager
def _timed(label):
    """Context manager: log start/end + elapsed for a MAST call."""
    _log(f"{label} ...")
    t0 = time.monotonic()
    try:
        yield
    finally:
        _log(f"{label} done in {time.monotonic() - t0:.1f}s")


# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------

# Columns requested from MAST. Matches the notebook plus a couple extras
# (visit_id, observation_id) that downstream tools need for grouping.
DEFAULT_COLUMNS = [
    'fileSetName',
    'program', 'execution_plan', 'pass', 'segment',
    'visit', 'observation', 'observation_id', 'visit_id',
    'optical_element', 'exposure_type', 'instrument_name', 'detector',
    'productLevel', 'product_type',
    'exposure_time', 'exposure_start_time', 'exposure_end_time',
    'ra', 'dec',  # per-exposure boresight (degrees, ICRS)
    'ra_v1', 'dec_v1',  # V1 (telescope) axis pointing (degrees, ICRS)
    'pa_v3',            # position angle of V3 axis E of N (degrees)
    'investigator_name', 'program_title',  # proposal metadata
    'ma_table_name',    # multi-accumulation table, e.g. IM_135_8; DEFOCUS_* = defocused
]

# Every Roman WFI product kind we know how to build a filename for. A "kind"
# is one row in this registry; the key is the short name callers use.
#
#   suffix        — appended to fileSetName (e.g. '_cal' → 'r..._cal.asdf')
#   ext           — file extension including the dot
#   product_type  — which MAST `product_type` row family produces this file.
#                   `l2` = per-SCA exposures; `p_visit_coadd` = mosaic tiles.
#                   Kinds only get synthesized for rows of the matching family,
#                   so we never invent a `_cal.asdf` for a coadd row.
#   description   — one-line human summary for --list-kinds and help text.
PRODUCT_KINDS = {
    # --- per-SCA products (product_type='l2') ---
    'uncal': {'suffix': '_uncal', 'ext': '.asdf',    'product_type': 'l2',
              'description': 'L1 uncalibrated ramp'},
    'cal':   {'suffix': '_cal',   'ext': '.asdf',    'product_type': 'l2',
              'description': 'L2 calibrated rate image'},
    'wcs':   {'suffix': '_wcs',   'ext': '.asdf',    'product_type': 'l2',
              'description': 'L2 WCS solution'},
    'gw':    {'suffix': '_gw',    'ext': '.asdf',    'product_type': 'l2',
              'description': 'Guide-window data'},
    # --- L4 per-SCA overlays (still produced by product_type='l2') ---
    'segm_sca': {'suffix': '_segm', 'ext': '.asdf',    'product_type': 'l2',
                 'description': 'L4 segmentation map (per-SCA)'},
    'cat_sca':  {'suffix': '_cat',  'ext': '.parquet', 'product_type': 'l2',
                 'description': 'L4 source catalog (per-SCA)'},
    # --- Mosaic / coadd products (product_type='p_visit_coadd') ---
    'coadd': {'suffix': '_coadd', 'ext': '.asdf',    'product_type': 'p_visit_coadd',
              'description': 'L3 visit-coadd mosaic tile'},
    'segm':  {'suffix': '_segm',  'ext': '.asdf',    'product_type': 'p_visit_coadd',
              'description': 'L4 segmentation map (coadd)'},
    'cat':   {'suffix': '_cat',   'ext': '.parquet', 'product_type': 'p_visit_coadd',
              'description': 'L4 source catalog (coadd)'},
}

# Backward-compat shortcut: the old data_level=1/2/'gw' → one PRODUCT_KINDS key.
DATA_LEVEL_KIND = {1: 'uncal', 2: 'cal', 'gw': 'gw'}

# Legacy exports — a few callers still reference these; keep for compatibility.
DATA_LEVEL_SUFFIX = {lvl: PRODUCT_KINDS[k]['suffix']
                     for lvl, k in DATA_LEVEL_KIND.items()}
DATA_LEVEL_FILE = {lvl: (PRODUCT_KINDS[k]['suffix'], PRODUCT_KINDS[k]['ext'])
                   for lvl, k in DATA_LEVEL_KIND.items()}


def _resolve_kinds(kinds, data_level):
    """Normalize the (kinds, data_level) arguments into a list of kind names.

    Precedence:
      * kinds='all'  → every kind in PRODUCT_KINDS
      * kinds set    → validated list of names from PRODUCT_KINDS
      * data_level ∈ {1, 2, 'gw'}  → the single legacy kind
      * data_level=None + kinds=None  → all kinds (i.e. every product)
    """
    if kinds is not None:
        if isinstance(kinds, str):
            if kinds.lower() in ('all', '*'):
                return list(PRODUCT_KINDS)
            kinds = [kinds]
        kinds = list(kinds)
        bad = [k for k in kinds if k not in PRODUCT_KINDS]
        if bad:
            raise ValueError(
                f"Unknown product kind(s) {bad}. "
                f"Valid kinds: {sorted(PRODUCT_KINDS)}"
            )
        return kinds

    if data_level is None:
        return list(PRODUCT_KINDS)

    if data_level in DATA_LEVEL_KIND:
        return [DATA_LEVEL_KIND[data_level]]

    raise ValueError(
        f"data_level must be one of {list(DATA_LEVEL_KIND)} or None "
        f"(got {data_level!r}). Use the `kinds` argument for other products "
        f"({sorted(PRODUCT_KINDS)})."
    )


def _kinds_product_types(kind_names):
    """Return the set of `product_type` families spanned by these kinds.

    e.g. ['coadd', 'segm'] → {'p_visit_coadd'};  ['cal', 'coadd'] → both.
    """
    return {PRODUCT_KINDS[k]['product_type'] for k in kind_names}


def is_coadd_only(kind_names):
    """True if every kind in the list is a coadd/mosaic-family kind."""
    return _kinds_product_types(kind_names) == {'p_visit_coadd'}


# ---------------------------------------------------------------------------
# Auth
# ---------------------------------------------------------------------------

def get_token(token_file='mast_api_token.txt'):
    """Return a MAST token from $MAST_API_TOKEN or *token_file* (or None)."""
    token = os.getenv('MAST_API_TOKEN')
    if token:
        return token.strip() or None
    try:
        with open(token_file) as f:
            return f.read().strip() or None
    except FileNotFoundError:
        return None


def connect(token=None, server=None):
    """Return an authenticated MastMissions session for mission='roman'.

    Parameters
    ----------
    server : str, optional
        Override the MAST server URL, e.g. ``'https://mastint.stsci.edu'`` for
        the I&T instance.  Falls back to the module-level ``MAST_SERVER`` variable,
        then to the astroquery default (production).
    """
    if token is None:
        token = get_token()
    if not token:
        raise RuntimeError(
            "MAST token not found. Set MAST_API_TOKEN or place your token in "
            "mast_api_token.txt (see https://auth.mast.stsci.edu/info)."
        )
    srv = server or MAST_SERVER
    if srv:
        Conf.server = srv
        _log(f"Using MAST server: {srv}")
    missions = MastMissions(mission='roman')
    if srv:
        missions._service_api_connection.MISSIONS_URL = srv + '/search/'
        # TEMPORARY (remove when MAST OPS is live): the I&T auth server redirects
        # whoami → http://auth.mastint.stsci.edu (port 80), which is unreachable
        # from outside STScI.  Mount an adapter that silently upgrades those
        # redirects to HTTPS.  To undo: delete this entire `if srv:` block and
        # the _HttpsUpgradeAdapter class below.
        missions._auth_obj.session.mount(
            'http://auth.mastint.stsci.edu', _HttpsUpgradeAdapter()
        )
    missions.login(token=token)
    return missions


class _HttpsUpgradeAdapter(_HTTPAdapter):
    # TEMPORARY — see comment in connect() above.
    def send(self, request, **kwargs):
        request.url = request.url.replace('http://', 'https://', 1)
        return super().send(request, **kwargs)


# ---------------------------------------------------------------------------
# Filter normalization
# ---------------------------------------------------------------------------

def _norm_detector(det):
    """Accept 'WFI04' / 'wfi04' / 4 / '4' → 'WFI04'."""
    if det is None or det == '':
        return None
    s = str(det).strip().upper()
    if s.startswith('WFI'):
        return s
    return f'WFI{int(s):02d}'


def _norm_exposure(exp):
    """Accept int or str → MAST wildcard '*NNNN' on observation_id."""
    if exp is None or exp == '':
        return None
    return f'*{int(exp):04d}'


# kwarg → (MAST field name, normalizer). None normalizer means passthrough.
# The visit_id-component fields (execution_plan / pass / segment / observation /
# visit) all narrow server-side — MAST decodes the visit_id itself. `pass_` and
# `execution_plan` have trailing/embedded underscores because Python.
_FILTER_MAP = {
    'program':              ('program',              None),
    'execution_plan':       ('execution_plan',       None),
    'pass_':                ('pass',                 None),
    'segment':              ('segment',              None),
    'observation':          ('observation',          None),
    'visit':                ('visit',                None),
    'detector':             ('detector',             _norm_detector),
    'visit_id':             ('visit_id',             None),
    'exposure':             ('observation_id',       _norm_exposure),
    'optical_element':      ('optical_element',      None),
    'exposure_type':        ('exposure_type',        None),
    'product_type':         ('product_type',         None),
    'exposure_start_time':  ('exposure_start_time',  None),
}


def _build_search(**kwargs):
    """Turn kwargs into a MAST search dict, dropping None/blank values."""
    out = {}
    for key, val in kwargs.items():
        if val is None or val == '':
            continue
        if key not in _FILTER_MAP:
            raise TypeError(f"Unknown filter: {key!r}")
        mast_key, norm = _FILTER_MAP[key]
        out[mast_key] = norm(val) if norm else val
    return out


# ---------------------------------------------------------------------------
# Results container
# ---------------------------------------------------------------------------

# fileSetName is r{19-digit visit_id}_{4-digit exp}_wfi{SCA}_{filter}
_FILESET_RE = re.compile(
    r'r(?P<visit_id>\d{19})_(?P<exposure>\d{4})_wfi(?P<sca>\d{2})_(?P<filter>\w+)'
)

# Coadd fileSetName is r{PROGRAM:05}_p_v{VISIT14}_{SKYCELL}_{FILTER}
# where VISIT14 = the 19-digit visit_id minus the leading 5-digit program.
# Skycell block is e.g. `082m68x28y45` (projection cell + tile x/y).
_COADD_FILESET_RE = re.compile(
    r'r(?P<program>\d{5})_p_v(?P<visit14>\d{14})_(?P<skycell>[^_]+)_(?P<filter>\w+)'
)



def _visit_excluded(vid, patterns):
    """True if visit_id `vid` matches one of the comma-separated wildcards in `patterns`."""
    import fnmatch
    return bool(vid) and any(fnmatch.fnmatch(vid, p.strip().lstrip('r'))
                             for p in str(patterns).split(',') if p.strip())


def _parse_plans(text):
    """'3' -> 3, '3,5' -> (3, 5). A single plan stays an int, so one-plan callers are unchanged."""
    try:
        plans = tuple(sorted({int(p) for p in str(text).split(',') if p.strip()}))
    except ValueError:
        raise ValueError(f'execution plans must be integers: {text!r}')
    if not plans:
        raise ValueError(f'no execution plan in {text!r}')
    return plans[0] if len(plans) == 1 else plans


def _row_visit_id(row):
    """visit_id of a MAST row; coadd rows leave it empty, so rebuild it from fileSetName."""
    vid = str(row['visit_id']) if 'visit_id' in row.colnames else ''
    if vid.isdigit() and len(vid) == 19:
        return vid
    m = _COADD_FILESET_RE.match(str(row['fileSetName'])) if 'fileSetName' in row.colnames else None
    return m.group('program') + m.group('visit14') if m else vid


def _row_plan(row):
    """Execution plan of a MAST row (None if its visit_id can't be read)."""
    try:
        return parse_visit_id(_row_visit_id(row))['execution_plan']
    except ValueError:
        return None


# Roman visit_id = PPPPPCCAAASSSOOOVVV (19 digits)
#   PPPPP program (5)   CC execution plan (2)   AAA pass (3)
#   SSS segment (3)     OOO observation (3)     VVV visit (3)
_VISIT_ID_RE = re.compile(
    r'^(?P<program>\d{5})(?P<execution_plan>\d{2})(?P<pass_>\d{3})'
    r'(?P<segment>\d{3})(?P<observation>\d{3})(?P<visit>\d{3})$'
)


def parse_visit_id(visit_id):
    """Split a 19-digit Roman visit_id into its six numeric components.

    Returns a dict: program, execution_plan, pass, segment, observation, visit
    (all ints). Raises ValueError on a malformed input.
    """
    m = _VISIT_ID_RE.match(str(visit_id))
    if not m:
        raise ValueError(
            f"visit_id {visit_id!r} is not 19 digits (PPPPPCCAAASSSOOOVVV)"
        )
    d = m.groupdict()
    # 'pass' is a Python keyword — normalize to 'pass' in the returned dict
    # (callers can `d['pass']`), but the regex uses 'pass_'.
    d['pass'] = d.pop('pass_')
    return {k: int(v) for k, v in d.items()}


@dataclass
class Exposure:
    """One Roman exposure — the unit you want to display / iterate over.

    An exposure has up to 18 SCAs (WFI01–WFI18). All SCAs of one exposure
    share visit_id + exposure_number + filter + start time.

    The `visit_id` is decoded into its six numeric fields (program,
    execution_plan, pass, segment, observation, visit) per the Roman
    convention PPPPPCCAAASSSOOOVVV — populated in __post_init__.
    """
    visit_id: str
    exposure: int                       # 1-based exposure number in the visit
    optical_element: Optional[str]      # e.g. 'F062'
    exposure_start_time: Any = None
    exposure_end_time: Any = None
    exposure_time: Any = None
    ra: Optional[float] = None          # boresight RA (deg, ICRS)
    dec: Optional[float] = None         # boresight Dec (deg, ICRS)
    ra_v1: Optional[float] = None       # V1 (telescope) axis RA (deg, ICRS)
    dec_v1: Optional[float] = None      # V1 (telescope) axis Dec (deg, ICRS)
    pa_v3: Optional[float] = None       # V3 position angle E of N (deg)
    pitch: Optional[float] = None       # sun_angle − 90° (deg); filled by compute_pitch_roll
    roll: Optional[float] = None        # off-normal roll (deg); filled by compute_pitch_roll
    yaw: Optional[float] = None         # yaw about the Sun line (deg); filled by compute_pitch_roll
    scas: list = field(default_factory=list)         # sorted list of SCA ints
    filenames: list = field(default_factory=list)    # filenames for this exposure

    # visit_id components — decoded once from the 19-digit visit_id.
    program: Optional[int]        = None
    execution_plan: Optional[int] = None
    pass_: Optional[int]          = None   # trailing underscore: `pass` is reserved
    segment: Optional[int]        = None
    observation: Optional[int]    = None
    visit: Optional[int]          = None

    # Proposal-level metadata (populated in _group_exposures if MAST returns
    # the columns; None otherwise).
    pi: Optional[str] = None            # Principal Investigator, e.g. "Doe, Jane"
    program_title: Optional[str] = None # Free-form program title
    ma_table_name: Optional[str] = None # MA table, e.g. 'IM_135_8' (regular imaging) or 'DEFOCUS_*'

    def __post_init__(self):
        try:
            parts = parse_visit_id(self.visit_id)
        except ValueError:
            return   # non-standard visit_id → leave the fields as None
        self.program        = parts['program']
        self.execution_plan = parts['execution_plan']
        self.pass_          = parts['pass']
        self.segment        = parts['segment']
        self.observation    = parts['observation']
        self.visit          = parts['visit']

    @property
    def key(self):
        return (self.visit_id, self.exposure)

    @property
    def n_scas(self):
        return len(self.scas)

    @property
    def missing_scas(self):
        return [s for s in range(1, 19) if s not in self.scas]


@dataclass
class CoaddTile:
    """One L3 skycell tile: a fixed 5000x5000 patch of the Roman sky grid.

    Neighbouring skycells of one projection cell share a pixel grid (they
    overlap by 200 px), so tiles of one visit can be pasted together
    without reprojection — see `roman_fits.stitch_coadd_tiles`.
    """
    fileset: str                        # r01043_p_v01001001001001_292p46x55y68_f062
    skycell: str                        # 292p46x55y68 (projection cell + tile x/y)
    ra: Optional[float] = None          # tile centre (deg, ICRS)
    dec: Optional[float] = None
    filenames: list = field(default_factory=list)   # one per requested kind


@dataclass
class CoaddGroup:
    """One L3 visit coadd: every skycell tile MAST made for one visit in one
    filter. The coadd counterpart of `Exposure` (the display unit).

    MAST leaves `visit_id` empty on coadd rows; the visit is in the
    fileSetName as 14 digits (the visit_id minus its 5-digit program).
    """
    program: int
    visit14: str                        # CCAAASSSOOOVVV
    optical_element: Optional[str]
    exposure_start_time: Any = None     # first input exposure (MAST row)
    exposure_time: Any = None
    tiles: list = field(default_factory=list)       # CoaddTile, by skycell

    execution_plan: Optional[int] = None
    pass_: Optional[int]          = None
    segment: Optional[int]        = None
    observation: Optional[int]    = None
    visit: Optional[int]          = None

    def __post_init__(self):
        try:
            parts = parse_visit_id(self.visit_id)
        except ValueError:
            return
        self.execution_plan = parts['execution_plan']
        self.pass_          = parts['pass']
        self.segment        = parts['segment']
        self.observation    = parts['observation']
        self.visit          = parts['visit']

    @property
    def visit_id(self):
        return f'{int(self.program):05d}{self.visit14}'

    @property
    def label(self):
        """Filename stem MAST uses for this group, minus the skycell."""
        return (f'r{int(self.program):05d}_p_v{self.visit14}_'
                f'{str(self.optical_element or "").lower()}')

    @property
    def n_tiles(self):
        return len(self.tiles)

    @property
    def filenames(self):
        return [fn for t in self.tiles for fn in t.filenames]

    @property
    def ra(self):
        return _mean_radec(self.tiles)[0]

    @property
    def dec(self):
        return _mean_radec(self.tiles)[1]


def _mean_radec(items):
    """Unit-vector mean (ra, dec) in degrees of objects with .ra/.dec —
    safe across RA=0. (None, None) when nothing has coordinates."""
    import numpy as _np
    pts = [(i.ra, i.dec) for i in items if i.ra is not None and i.dec is not None]
    if not pts:
        return None, None
    ra, dec = _np.radians(_np.array(pts, dtype=float)).T
    v = _np.array([_np.cos(dec) * _np.cos(ra), _np.cos(dec) * _np.sin(ra),
                   _np.sin(dec)]).sum(axis=1)
    return (float(_np.degrees(_np.arctan2(v[1], v[0])) % 360.0),
            float(_np.degrees(_np.arctan2(v[2], _np.hypot(v[0], v[1])))))


@dataclass
class DataResults:
    """Everything a downstream tool needs after a MAST list query.

    Carries the raw search results, the unique product list, the
    suffix-filtered subset, and the still-authenticated MastMissions session
    so callers can immediately stream, retrieve, or drill deeper without
    re-authenticating.
    """
    search: dict                    # criteria actually sent to MAST
    data_level: Any                 # 1, 2, 'gw', or None
    results: Any                    # astropy Table from query_criteria
    products: Any                   # unique product list (None if empty)
    filtered: Any                   # suffix-filtered products (or products if data_level=None)
    missions: Any = field(repr=False)   # authenticated MastMissions
    kind_names: Any = field(default=None)  # resolved list of kinds (e.g. ['coadd'])
    _exposures_cache: Any = field(default=None, repr=False)
    _coadd_cache: Any = field(default=None, repr=False)

    @property
    def n_results(self):
        return len(self.results) if self.results is not None else 0

    @property
    def n_products(self):
        return len(self.filtered) if self.filtered is not None else 0

    @property
    def filenames(self):
        if self.filtered is None or len(self.filtered) == 0:
            return []
        return list(self.filtered['filename'])

    @property
    def exposures(self):
        """List of `Exposure` objects, one per unique (visit_id, exposure_number).

        Built from the metadata `results` table, so each Exposure knows which
        SCAs / filenames belong to it and carries timing metadata for display.
        Mosaic / coadd rows (no per-SCA structure) are skipped.
        """
        if self._exposures_cache is None:
            # Pass filtered only when it comes from MAST's authoritative
            # product list (enumerate_products=True); the fast-path synthetic
            # list assumes all files exist so we don't filter against it.
            authoritative = self.filtered if self.products is not None else None
            self._exposures_cache = _group_exposures(
                self.results, self.data_level, filtered=authoritative,
            )
        return self._exposures_cache

    @property
    def n_exposures(self):
        return len(self.exposures)

    @property
    def coadd_groups(self):
        """List of `CoaddGroup`, one per (program, visit, filter) among the
        L3 mosaic rows (product_type='p_visit_coadd'). Empty for per-SCA
        searches."""
        if self._coadd_cache is None:
            self._coadd_cache = _group_coadds(self.results, self.filenames)
        return self._coadd_cache

    @property
    def n_coadd_groups(self):
        return len(self.coadd_groups)

    def select(self, key):
        """Return one `Exposure` by index, (visit_id, exp), or Exposure passthrough.

        Accepted keys:
            int              — 1-based index into `res.exposures` (as printed)
            (visit_id, exp)  — tuple of the visit_id string + exposure int
            Exposure         — returned unchanged
        """
        return _select_exposure(self.exposures, key)

    def stream(self, key, *, scas=None, show_progress=True):
        """Stream every SCA of one exposure into memory. See `stream_exposure`."""
        exp = self.select(key)
        return stream_exposure(
            exp, missions=self.missions, scas=scas, show_progress=show_progress,
        )

    def to_fits(self, key, *, out_dir=None, compress=False, sip_degree=4,
                scas=None, overwrite=True, show_progress=True):
        """Stream one exposure and write per-SCA FITS files. Returns the out_dir.

        Convenience wrapper: streams via `stream_exposure`, hands the result
        to `roman_fits.to_fits_files`, then closes the AsdfFiles. Keep the
        streamed buffers around by calling `.stream()` + `to_fits_files()`
        yourself.
        """
        from roman_fits import to_fits_files

        exp = self.select(key)
        af_dict = self.stream(exp, scas=scas, show_progress=show_progress)
        try:
            return to_fits_files(
                af_dict, exp, out_dir=out_dir, compress=compress,
                sip_degree=sip_degree, overwrite=overwrite,
            )
        finally:
            close_streams(af_dict)

    def to_ds9(self, key, *, sip_degree=4, dq_overlay=True,
               with_catalog=True, catalog_radius_arcsec=0.4,
               catalog_color='green', catalog_extended_color='yellow',
               catalog_include_flagged=False, catalog_label_mode='full',
               catalog_show_labels=False,
               ds9_target=None, scas=None, show_progress=True):
        """Stream one exposure and pipe it into DS9 as a WCS mosaic.

        If ``with_catalog=True`` (default), the L4 per-SCA source catalog
        (``cat_sca``) is downloaded for each SCA that has one on MAST and
        drawn as fk5 circle regions on top of the mosaic. Silently skipped
        for SCAs without a catalog.

        Returns the pyds9.DS9 handle so callers can send further XPA commands.
        """
        from roman_fits import to_ds9, download_catalogs

        exp = self.select(key)
        af_dict = self.stream(exp, scas=scas, show_progress=show_progress)
        try:
            catalog_paths = None
            if with_catalog:
                catalog_paths = download_catalogs(
                    exp, self.missions, scas=scas,
                )
            return to_ds9(
                af_dict, exp, sip_degree=sip_degree,
                dq_overlay=dq_overlay,
                catalog_paths=catalog_paths,
                catalog_radius_arcsec=catalog_radius_arcsec,
                catalog_color=catalog_color,
                catalog_extended_color=catalog_extended_color,
                catalog_include_flagged=catalog_include_flagged,
                catalog_label_mode=catalog_label_mode,
                catalog_show_labels=catalog_show_labels,
                ds9_target=ds9_target,
            )
        finally:
            close_streams(af_dict)


def _group_exposures(results, data_level, filtered=None):
    """Group a metadata results Table into a list of Exposure objects.

    When ``filtered`` is provided (a Table with a 'filename' column from
    MAST's authoritative product list), only SCAs whose synthesized filename
    appears in that set are included. This drops exposures that have metadata
    rows but no actual files (e.g. not yet processed).
    """
    if results is None or len(results) == 0:
        return []

    suffix, ext = DATA_LEVEL_FILE.get(data_level, ('_cal', '.asdf'))
    # Build allowlist from the authoritative filtered set when available. An
    # empty authoritative list means no files yet, not "allow everything".
    allowed = None
    if filtered is not None:
        allowed = set(filtered['filename']) if len(filtered) > 0 else set()

    def _get(row, col, default=None):
        if col not in results.colnames:
            return default
        val = row[col]
        # astropy MaskedColumn: unmasked → return, masked → default
        try:
            if getattr(val, 'mask', False):
                return default
        except Exception:
            pass
        return val

    exposures: dict = {}
    for row in results:
        fsn = _get(row, 'fileSetName')
        if not fsn:
            continue
        m = _FILESET_RE.match(str(fsn))
        if not m:
            # Not a per-SCA row (e.g. mosaic tile) — skip.
            continue

        visit_id = m.group('visit_id')
        exp_num  = int(m.group('exposure'))
        sca      = int(m.group('sca'))
        key = (visit_id, exp_num)
        filename = f'{fsn}{suffix}{ext}'

        # When we have an authoritative file list, skip SCAs not in it.
        if allowed is not None and filename not in allowed:
            continue

        if key not in exposures:
            def _as_float(v):
                try:
                    return float(v) if v is not None and v != '' else None
                except (TypeError, ValueError):
                    return None
            exposures[key] = Exposure(
                visit_id=visit_id,
                exposure=exp_num,
                optical_element=_get(row, 'optical_element'),
                exposure_start_time=_get(row, 'exposure_start_time'),
                exposure_end_time=_get(row, 'exposure_end_time'),
                exposure_time=_get(row, 'exposure_time'),
                ra=_as_float(_get(row, 'ra')),
                dec=_as_float(_get(row, 'dec')),
                ra_v1=_as_float(_get(row, 'ra_v1')),
                dec_v1=_as_float(_get(row, 'dec_v1')),
                pa_v3=_as_float(_get(row, 'pa_v3')),
                # Proposal metadata from MAST
                pi=_get(row, 'investigator_name'),
                program_title=_get(row, 'program_title'),
                ma_table_name=_str_or_none(_get(row, 'ma_table_name')),
            )
        exp = exposures[key]
        if sca not in exp.scas:
            exp.scas.append(sca)
            exp.scas.sort()
            exp.filenames.append(filename)

    return sorted(exposures.values(), key=lambda e: (e.visit_id, e.exposure))


def _str_or_none(v):
    return None if v is None or str(v).strip() in ('', '--', 'None', 'nan') else str(v).strip()


def _ma_table_ok(name, patterns):
    """Client-side --ma-table filter. `patterns`: comma-separated, case-insensitive globs
    (e.g. 'IM_*'); a leading '!' drops matches instead ('!DEFOCUS*'). A row with no MA
    table is dropped by a positive pattern and kept by a '!' one."""
    name = (name or '').upper()
    pats = [q.strip().upper() for q in str(patterns).split(',') if q.strip()]
    pos = [q for q in pats if not q.startswith('!')]
    neg = [q[1:] for q in pats if q.startswith('!')]
    if any(fnmatch.fnmatch(name, q) for q in neg):
        return False
    return not pos or any(fnmatch.fnmatch(name, q) for q in pos)


def _group_coadds(results, filenames):
    """Group L3 mosaic rows into `CoaddGroup`s (one per visit + filter).

    `filenames` is the kind-filtered product list (`DataResults.filenames`);
    each tile keeps the files whose name starts with its fileSetName, so a
    `--kinds coadd,cat` search carries both per tile. Rows with no matching
    file (e.g. `--kinds cal` on a mixed search) are dropped.
    """
    if results is None or len(results) == 0 or 'fileSetName' not in results.colnames:
        return []

    by_fileset: dict = {}
    for fn in filenames or []:
        if _COADD_FILENAME_RE.match(str(fn)):
            by_fileset.setdefault(str(fn).rsplit('_', 1)[0], []).append(str(fn))

    def _get(row, col):
        if col not in results.colnames:
            return None
        val = row[col]
        return None if getattr(val, 'mask', False) else val

    def _as_float(v):
        try:
            return float(v) if v is not None and v != '' else None
        except (TypeError, ValueError):
            return None

    groups: dict = {}
    for row in results:
        fsn = str(_get(row, 'fileSetName') or '')
        m = _COADD_FILESET_RE.match(fsn)
        if not m or fsn not in by_fileset:
            continue
        key = (int(m.group('program')), m.group('visit14'),
               m.group('filter').upper())
        if key not in groups:
            groups[key] = CoaddGroup(
                program=key[0], visit14=key[1],
                optical_element=_get(row, 'optical_element') or key[2],
                exposure_start_time=_get(row, 'exposure_start_time'),
                exposure_time=_get(row, 'exposure_time'),
            )
        groups[key].tiles.append(CoaddTile(
            fileset=fsn, skycell=m.group('skycell'),
            ra=_as_float(_get(row, 'ra')), dec=_as_float(_get(row, 'dec')),
            filenames=by_fileset[fsn],
        ))

    out = [groups[k] for k in sorted(groups)]
    for g in out:
        g.tiles.sort(key=lambda t: t.skycell)
    return out


# ---------------------------------------------------------------------------
# Selecting + streaming an exposure
# ---------------------------------------------------------------------------

def _select_exposure(exposures, key):
    """Resolve `key` into a single Exposure from `exposures`.

    Accepts an int (1-based, matching print_summary numbering), a
    (visit_id, exposure) tuple, or an Exposure passthrough.
    """
    if isinstance(key, Exposure):
        return key

    if isinstance(key, int):
        if key < 1 or key > len(exposures):
            raise IndexError(
                f"Exposure index {key} out of range 1..{len(exposures)}"
            )
        return exposures[key - 1]

    if isinstance(key, tuple) and len(key) == 2:
        visit_id, exp_num = str(key[0]), int(key[1])
        for exp in exposures:
            if exp.visit_id == visit_id and exp.exposure == exp_num:
                return exp
        raise KeyError(
            f"No exposure with visit_id={visit_id!r}, exposure={exp_num}"
        )

    raise TypeError(
        f"Unsupported exposure key {key!r}. Expected int (1-based index), "
        "(visit_id, exposure) tuple, or Exposure."
    )


def stream_exposure(exposure, missions, *, scas=None, show_progress=True):
    """Stream every SCA of `exposure` from MAST into memory.

    Nothing hits the local disk. Uses `MastMissions.read_product` under the
    hood (which is astroquery's authenticated streaming reader).

    Parameters
    ----------
    exposure : Exposure
        The exposure to stream. Use `DataResults.select()` to obtain one, or
        pass `DataResults.stream(key)` and skip this function directly.
    missions : MastMissions
        Authenticated session (typically `res.missions`).
    scas : iterable of int, optional
        Restrict to a subset of SCAs. Default None → every SCA the exposure has.
    show_progress : bool
        Show a tqdm bar over the SCAs.

    Returns
    -------
    dict[int, AsdfFile]
        Mapping SCA integer → open AsdfFile. Call `close_streams()` on the
        result when done, or use `rdm.open(af)` on each entry to get a
        Roman datamodel.
    """
    try:
        from tqdm.auto import tqdm
    except ImportError:  # pragma: no cover
        def tqdm(iterable, **_):    # type: ignore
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

    _log(f"Streaming exposure visit_id={exposure.visit_id} "
         f"exp={exposure.exposure} ({len(pairs)} SCA files)")

    asdf_files = {}
    iterator = tqdm(pairs, desc="Streaming SCAs", disable=not show_progress)
    try:
        for sca, filename in iterator:
            try:
                asdf_files[sca] = missions.read_product(filename)
            except Exception as e:
                _log(f"ERROR streaming SCA {sca:02d} ({filename}): {e}")
                asdf_files[sca] = None
    except KeyboardInterrupt:
        _log(f"Interrupted after {len(asdf_files)} SCAs; closing partial files")
        close_streams(asdf_files)
        raise

    return asdf_files


def close_streams(asdf_files):
    """Close every AsdfFile in a dict returned by `stream_exposure`."""
    for af in asdf_files.values():
        if af is not None and hasattr(af, 'close'):
            try:
                af.close()
            except Exception:
                pass


# ---------------------------------------------------------------------------
# Pitch / roll computation
# ---------------------------------------------------------------------------

ATTITUDE_BACKENDS = ('builtin', 'opup')


def _opup_pitch_roll(ra_v1, dec_v1, pa_v3, t_str):
    """(pitch, roll) with roman-opup-tools' RomanPointing (optional package),
    the recipe roman_attitude.pitch_roll ports."""
    from astropy.coordinates import SkyCoord
    from astropy import units as u
    from roman_opup_tools.roman_attitude import RomanPointing
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        p = RomanPointing(observation_date=t_str)
        p.set_target(SkyCoord(ra=ra_v1 * u.deg, dec=dec_v1 * u.deg, frame='icrs'), roll=0.0)
        pa_nominal = p.get_position_angle().value % 360
        return p.get_pitch_angle().value, -((pa_v3 - pa_nominal + 180) % 360 - 180)


def compute_pitch_roll(exp: 'Exposure', backend=None) -> tuple:
    """Compute sun-relative pitch and off-normal roll for an exposure.

    Requires ``ra_v1``, ``dec_v1``, ``pa_v3``, and ``exposure_start_time``
    to be set on *exp*.  Also populates ``exp.pitch``, ``exp.roll`` and
    ``exp.yaw`` in-place and returns ``(pitch_deg, roll_deg)``; ``(None,
    None)`` when a field is missing.

    Pitch = sun_angle − 90° (zero = boresight perpendicular to Sun).
    Roll  = off-normal rotation about the boresight (Roman OPUP sign convention).

    `backend`: 'builtin' (default; `roman_attitude`, ported from
    roman-opup-tools, no extra package) or 'opup' (roman-opup-tools'
    RomanPointing, which must be installed). Default: $ROMAN_ATTITUDE_BACKEND,
    else 'builtin'. Both take the Sun from JPL Horizons as seen from Roman.
    """
    backend = (backend or os.environ.get('ROMAN_ATTITUDE_BACKEND') or 'builtin').lower()
    if backend not in ATTITUDE_BACKENDS:
        raise ValueError(f"attitude backend {backend!r}: use one of {ATTITUDE_BACKENDS}")
    if exp.ra_v1 is None or exp.dec_v1 is None or exp.pa_v3 is None:
        return None, None
    t_str = str(exp.exposure_start_time) if exp.exposure_start_time else None
    if t_str is None:
        return None, None
    ra, dec, pa = float(exp.ra_v1), float(exp.dec_v1), float(exp.pa_v3)
    if backend == 'opup':
        pitch_deg, roll_deg = _opup_pitch_roll(ra, dec, pa, t_str)
        yaw_deg = None
    else:
        import roman_attitude
        pitch_deg, roll_deg, yaw_deg = roman_attitude.pitch_roll_yaw(ra, dec, pa, t_str)
    exp.pitch = pitch_deg
    exp.roll  = roll_deg
    try:
        exp.yaw = yaw_deg
    except AttributeError:                       # a frozen/slotted stand-in
        pass
    return pitch_deg, roll_deg


# ---------------------------------------------------------------------------
# Main entrypoint
# ---------------------------------------------------------------------------

def _parse_cutoff(days=None, start_date=None):
    """Return a timezone-aware UTC datetime cutoff from either *days* or *start_date*."""
    import datetime as _dt
    if days is not None:
        return _dt.datetime.now(_dt.timezone.utc) - _dt.timedelta(days=float(days))
    if isinstance(start_date, _dt.datetime):
        dt = start_date
        return dt if dt.tzinfo else dt.replace(tzinfo=_dt.timezone.utc)
    s = str(start_date).strip()
    if len(s) == 10:
        return _dt.datetime.strptime(s, '%Y-%m-%d').replace(tzinfo=_dt.timezone.utc)
    dt = _dt.datetime.fromisoformat(s)
    return dt if dt.tzinfo else dt.replace(tzinfo=_dt.timezone.utc)


def _filter_by_date(results, *, days=None, start_date=None):
    """Return a row-filtered copy of *results* keeping only rows on or after cutoff.

    Rows with a missing/unparseable ``exposure_start_time`` are kept, not dropped.
    """
    import datetime as _dt

    cutoff = _parse_cutoff(days=days, start_date=start_date)
    _log(f"Applying start-date filter: exposure_start_time >= "
         f"{cutoff.strftime('%Y-%m-%dT%H:%M:%S')} UTC")

    if 'exposure_start_time' not in results.colnames:
        _log("WARNING: exposure_start_time column not present — date filter skipped")
        return results

    keep = []
    for i, row in enumerate(results):
        val = row['exposure_start_time']
        # astropy MaskedColumn: masked cells → keep (don't silently drop)
        try:
            if getattr(val, 'mask', False):
                keep.append(i)
                continue
        except Exception:
            pass
        t = str(val).strip() if val is not None else ''
        if not t or t in ('--', 'None', ''):
            keep.append(i)
            continue
        try:
            row_dt = _dt.datetime.fromisoformat(t.rstrip('Z'))
            if row_dt.tzinfo is None:
                row_dt = row_dt.replace(tzinfo=_dt.timezone.utc)
            if row_dt >= cutoff:
                keep.append(i)
        except ValueError:
            keep.append(i)   # unparseable — keep rather than silently drop

    _log(f"Date filter: kept {len(keep)} of {len(results)} rows")
    return results[keep]


# MAST caps a single query_criteria response at 5000 rows. When we hit the cap
# we don't know which rows were dropped, so silently truncating is dangerous.
# _query_criteria_paginated recursively splits the search on the next available
# visit_id component (program → pass → segment → observation → visit) whenever a subquery
# comes back at the cap, and vstacks the pieces.
_MAST_ROW_CAP = 5000

# Order matters: split on the coarsest component the user hasn't already pinned.
# 'program' first: an all-program search (roman-phot-batch --days N) split on
# pass mixes programs, and the deeper splits ended in an InvalidQueryError
# from MAST (watch cycles 41322, 41326).
_SPLIT_KEYS = ('program', 'pass', 'segment', 'observation', 'visit')
_SPLIT_EMPTY_RUN = 3


def _split_values(table, key):
    """Distinct integer values of `key` in a MAST result (empty if the column is missing)."""
    if key not in table.colnames:
        return []
    out = set()
    for v in table[key]:
        if v is None or str(v) in ('', '--'):
            continue
        try:
            out.add(int(v))
        except (TypeError, ValueError):
            pass
    return sorted(out)


_VISIT_KEY_ORDER = ('program', 'execution_plan', 'pass', 'segment', 'observation', 'visit')


def _ordered_search(search):
    """MAST's search is order-sensitive (2026-11-10, program 1006): the same
    filters give 'invalid input' or the right rows depending on the order of
    the conditions (e.g. pass, segment, detector fails; detector, pass,
    segment works). Every tested combination worked with the other fields
    first, then program and the visit_id fields coarse to fine."""
    rest = {k: v for k, v in search.items() if k not in _VISIT_KEY_ORDER}
    rest.update((k, search[k]) for k in _VISIT_KEY_ORDER if k in search)
    return rest


_QUERY_RETRIES = 4          # attempts per query_criteria call
_QUERY_RETRY_WAIT = 20.0    # seconds, doubled after each failure


def _client_time_cut(table, cond):
    """Apply a MAST-style 'exposure_start_time' condition ('>= T', '< T', ...) client-side.

    MAST times are ISO strings ('2026-11-05T09:29:58.1100000'), so string order
    is time order.
    """
    import numpy as np
    if len(table) == 0:
        # An empty column comes back as float64 and would crash the string
        # comparison below (watch cycles 43908-44103, 2026-11-10/11).
        return table
    cond = str(cond).strip()
    for op in ('>=', '<=', '>', '<', '='):
        if cond.startswith(op):
            t = cond[len(op):].strip().replace(' ', 'T')
            break
    else:
        op, t = '=', cond.replace(' ', 'T')
    raw = np.asarray(table['exposure_start_time'])
    try:        # MJD floats, possibly as an object/masked column (watch 41801)
        num = raw.astype(float) if raw.dtype.kind not in 'US' else None
    except (TypeError, ValueError):
        num = None
    if num is not None:
        raw = num
        # Some MAST responses give the time as MJD floats (watch cycles 41353-41576
        # crashed comparing them with the ISO string): compare in MJD instead.
        from astropy.time import Time
        col = raw.astype(float)
        t = Time(t, format='isot', scale='utc').mjd if 'T' in t else Time(t).mjd
        if op == '=':
            op = '>='     # a date prefix: same day or later, cut at the next day
            col = np.where(col < t + 1, col, -np.inf)
    else:
        col = np.array([str(v) for v in table['exposure_start_time']])
    keep = {'>=': lambda: col >= t, '<=': lambda: col <= t, '>': lambda: col > t,
            '<': lambda: col < t, '=': lambda: np.char.startswith(col, t)}[op]()
    return table[keep]


_PRODUCT_LIST_TIMEOUT = 300.0   # seconds of silence on a socket before giving up


def _product_list_retry(missions, results, chunk=200):
    """missions.get_unique_product_list with a read timeout, in chunks, each retried alone.

    astroquery sends this POST without a timeout, so a stalled MAST connection
    hangs forever: watch cycles 44104, 44239, 44724 and 44884 (2026-11-11/12) sat
    on an open connection using no CPU until SLURM killed them. requests ignores
    socket.setdefaulttimeout when given timeout=None (tested), so the session gets
    an adapter that fills in a timeout. A stalled chunk is retried on its own
    (waits 20/40/80 s, then half the rows), so earlier chunks are kept.
    """
    import time
    import numpy as _np
    from astropy.table import vstack
    if getattr(getattr(missions, '_service_api_connection', None), '_session', None) is None:
        return missions.get_unique_product_list(results)    # LocalMissions etc.: no network
    _session_default_timeout(missions, _PRODUCT_LIST_TIMEOUT)

    def fetch(rows, depth=0):
        wait = _QUERY_RETRY_WAIT
        for attempt in range(1, _QUERY_RETRIES + 1):
            try:
                return missions.get_unique_product_list(rows, batch_size=len(rows))
            except Exception as e:      # read timeouts, connection resets, 5xx
                if attempt == _QUERY_RETRIES:
                    if len(rows) > 20:      # last resort: smaller pieces
                        h = len(rows) // 2
                        return vstack([fetch(rows[:h], depth + 1), fetch(rows[h:], depth + 1)])
                    raise
                _log(f"get_unique_product_list failed on {len(rows)} rows "
                     f"({type(e).__name__}), attempt {attempt}/{_QUERY_RETRIES}; "
                     f"retrying in {wait:.0f}s")
                time.sleep(wait)
                wait *= 2

    n = len(results)
    if n <= chunk:
        return fetch(results)
    parts = []
    for i in range(0, n, chunk):
        parts.append(fetch(results[i:i + chunk]))
        if (i // chunk) % 5 == 4:
            _log(f"get_unique_product_list: {min(i + chunk, n)}/{n} rows")
    out = vstack(parts, metadata_conflicts='silent')
    _, first = _np.unique(_np.asarray(out['filename']), return_index=True)
    return out[_np.sort(first)]


def _session_default_timeout(missions, seconds):
    """Mount adapters on the MAST requests session that use `seconds` when no timeout is given."""
    import requests
    session = getattr(getattr(missions, '_service_api_connection', None), '_session', None)
    if session is None:
        return

    class _TimeoutAdapter(requests.adapters.HTTPAdapter):
        def send(self, request, **kw):
            if kw.get('timeout') is None:
                kw['timeout'] = seconds
            return super().send(request, **kw)

    for prefix in ('https://', 'http://'):
        if type(session.adapters.get(prefix)).__name__ != '_TimeoutAdapter':
            session.mount(prefix, _TimeoutAdapter())


def _query_criteria_retry(missions, **kwargs):
    """missions.query_criteria, robust to MAST's InvalidQueryError on valid searches.

    MAST rejects some searches that combine product_type + optical_element
    '!= DARK' + exposure_start_time (any two are fine), intermittently: the
    narrow 1055 pass/segment/observation searches of the watch cycles
    (41322, 41326, tests 41335/41336, 2026-11-05). When a search with a time
    condition is rejected, it is run without it and the time cut applied to
    the rows here. Other failures are retried with a growing wait.
    """
    import time
    _session_default_timeout(missions, _PRODUCT_LIST_TIMEOUT)   # astroquery sends no timeout
    wait = _QUERY_RETRY_WAIT
    for attempt in range(1, _QUERY_RETRIES + 1):
        try:
            return missions.query_criteria(**kwargs)
        except Exception as e:      # astroquery's InvalidQueryError, timeouts, 5xx
            if type(e).__name__ == 'InvalidQueryError' and 'exposure_start_time' in kwargs:
                cond = kwargs['exposure_start_time']
                sub = {k: v for k, v in kwargs.items() if k != 'exposure_start_time'}
                cols = list(sub.get('select_cols') or [])
                if cols and 'exposure_start_time' not in cols:
                    sub['select_cols'] = cols + ['exposure_start_time']
                _log(f"query_criteria rejected (InvalidQueryError); running it without "
                     f"exposure_start_time {cond!r} and cutting on time here")
                try:
                    return _client_time_cut(missions.query_criteria(**sub), cond)
                except Exception as e2:
                    e = e2
            if attempt == _QUERY_RETRIES:
                raise e
            resp = getattr(e, 'response', None)
            code = f' {resp.status_code}' if getattr(resp, 'status_code', None) else ''
            _log(f"query_criteria failed ({type(e).__name__}{code}), attempt {attempt}/"
                 f"{_QUERY_RETRIES}; retrying in {wait:.0f}s")
            time.sleep(wait)
            wait *= 2


def _query_criteria_paginated(missions, search, *, select_cols, _depth=0):
    """Run query_criteria; if it hits the 5000-row cap, split and recurse.

    The visit_id component fields all narrow server-side, so we split on
    whichever coarse field the caller hasn't already pinned. Each subquery
    returns <= 5000 rows or is split again.
    """
    from astropy.table import vstack

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        try:
            results = _query_criteria_retry(missions, **_ordered_search(search),
                                            select_cols=select_cols)
        except Exception as e:      # astroquery errors vary
            if 'detector' in search:
                raise
            _log(f"query failed ({type(e).__name__}); search {search}; "
                 f"splitting it on detector (depth {_depth})")
            pieces = [
                _query_criteria_paginated(
                    missions, dict(search, detector=f'WFI{n:02d}'),
                    select_cols=select_cols, _depth=_depth + 1)
                for n in range(1, 19)
            ]
            pieces = [t for t in pieces if len(t) > 0]
            if not pieces:
                return _query_criteria_retry(
                    missions, **_ordered_search(dict(search, detector='WFI01')),
                    select_cols=select_cols)[:0]
            return vstack(pieces, join_type='outer', metadata_conflicts='silent')
        capped = (
            len(results) >= _MAST_ROW_CAP
            or any('MaxResultsWarning' in type(w.category).__name__
                   or 'Maximum results' in str(w.message)
                   for w in caught)
        )

    if not capped:
        return results

    split_key = next((k for k in _SPLIT_KEYS if k not in search), None)
    if split_key is None:
        _log(f"WARNING: query capped at {_MAST_ROW_CAP} rows and no further "
             f"split axis available; results are truncated. Search: {search}")
        return results

    _log(f"query hit {_MAST_ROW_CAP}-row cap; splitting on {split_key!r} "
         f"(depth {_depth})")

    # The capped result is only the first 5000 rows, so its split-key values
    # can miss whole observations (1055: obs 3-7 seen, 8-13 dropped). Add the
    # values from a probe pinned to one detector (1/18 of the rows), then keep
    # querying past the highest value until _SPLIT_EMPTY_RUN in a row are empty.
    values = set(_split_values(results, split_key))
    if 'detector' not in search:
        try:
            probe = _query_criteria_retry(
                missions, **_ordered_search(dict(search, detector='WFI01')),
                select_cols=[split_key])
            values |= set(_split_values(probe, split_key))
        except Exception as e:      # astroquery errors vary
            _log(f"split probe on {split_key!r} failed ({e!r}); using the capped rows only")
    if not values and split_key == 'program':
        _log("WARNING: no program values found to split on; results are truncated. "
             f"Search: {search}")
        return results
    if not values:
        # pass/segment/observation/visit are all 3-digit fields in the visit_id.
        values = set(range(1, 1000))

    pieces = []

    def run(v):
        sub_search = dict(search)
        sub_search[split_key] = v
        sub = _query_criteria_paginated(
            missions, sub_search, select_cols=select_cols, _depth=_depth + 1,
        )
        if len(sub) > 0:
            pieces.append(sub)
        return len(sub)

    for v in sorted(values):
        run(v)
    # Program numbers are sparse: no scan past the highest one.
    v, empty = max(values), (_SPLIT_EMPTY_RUN if split_key == 'program' else 0)
    while empty < _SPLIT_EMPTY_RUN and v < 999:
        v += 1
        if run(v):
            _log(f"split on {split_key!r}: {v} found beyond the probed values")
            empty = 0
        else:
            empty += 1

    if not pieces:
        return results  # nothing came back from splits — return the capped set

    merged = vstack(pieces, join_type='outer', metadata_conflicts='silent')
    _log(f"merged {len(pieces)} sub-queries on {split_key!r} → "
         f"{len(merged)} rows (depth {_depth})")
    return merged


_PROBE_DETECTORS = ('WFI01', 'WFI10')


def _program_excluded(program, patterns):
    """True if `patterns` (--exclude-visit-id) drops every visit of `program` (e.g. '01006*')."""
    pre = f'{int(program):05d}'
    return any(p.strip().lstrip('r') in (pre + '*', pre + '?' * 14)
               for p in str(patterns or '').split(',') if p.strip())


def _query_program_first(missions, search, select_cols, exclude_visit_id=None):
    """Time-window search as: which programs have data? then one search per program.

    A wide window search hits the 5000-row cap, and the capped first query is
    the slow part (watch 45125: 186 s; one program, all columns: 10 s). A probe
    on two SCAs with one column finds the programs (~20 s each), and each
    program on its own stays under the cap. A program whose new files are on
    neither probe SCA is found on a later cycle, once they arrive.
    """
    from astropy.table import vstack
    import collections
    per_sca = collections.Counter()      # rows per program on the busiest probe SCA
    for det in _PROBE_DETECTORS:
        probe = _query_criteria_retry(missions, **search, detector=det, select_cols=['program'])
        c = collections.Counter(int(v) for v in probe['program']
                                if str(v) not in ('', '--')) if 'program' in probe.colnames \
            else collections.Counter()
        for k, v in c.items():
            per_sca[k] = max(per_sca[k], v)
    programs = sorted(per_sca)
    skip = [p for p in programs if _program_excluded(p, exclude_visit_id)]
    _log(f"program-first search: programs {programs} in the window"
         + (f"; skipping {skip} (--exclude-visit-id)" if skip else ''))
    # MAST's cost is ~15-35 s per search almost whatever its size, and
    # searches overlap well: run them 6 at a time (4 programs: 54 s vs ~100 s).
    from concurrent.futures import ThreadPoolExecutor
    tasks = []      # (program, detector or None)
    for p in programs:
        if p in skip:
            continue
        if per_sca[p] * 18 > 0.8 * _MAST_ROW_CAP:
            # too big for one search: one per SCA (a capped search costs
            # minutes and then splits into many narrow ones)
            tasks += [(p, f'WFI{d:02d}') for d in range(1, 19)]
        else:
            tasks.append((p, None))

    def run(task):
        p, det = task
        sub_search = {**search, 'program': p}
        if det:
            sub_search['detector'] = det
        return _query_criteria_paginated(missions, sub_search, select_cols=select_cols)

    with ThreadPoolExecutor(max_workers=6) as pool:
        subs = list(pool.map(run, tasks))
    pieces, sub = [], None
    for p in programs:
        got = [t for (q, _), t in zip(tasks, subs) if q == p]
        if not got:
            continue
        n_det = sum(1 for (q, d) in tasks if q == p and d)
        rows = sum(len(t) for t in got)
        _log(f"program {p}: {rows} rows" + (f" ({n_det} per-SCA searches)" if n_det else ''))
        sub = got[-1]
        pieces += [t for t in got if len(t)]
    if pieces:
        return vstack(pieces, join_type='outer', metadata_conflicts='silent')
    if sub is not None:
        return sub
    return _query_criteria_retry(missions, **search, detector=_PROBE_DETECTORS[0],
                                 select_cols=select_cols)[:0]


def list_data(
    *,
    program=None,
    execution_plan=None,
    pass_=None,
    segment=None,
    observation=None,
    visit=None,
    detector=None,
    visit_id=None,
    exposure=None,
    optical_element=None,
    exposure_type=None,
    product_type=None,
    sca_only=False,
    data_level=2,
    kinds=None,
    columns=None,
    missions=None,
    token=None,
    server=None,
    enumerate_products=False,
    days=None,
    start_date=None,
    l2_dir=None,
    exclude_visit_id=None,
    plans=None,
    ma_table=None,
):
    """Query MAST for Roman WFI data matching the given filters.

    All filters are optional; anything left as None matches everything MAST
    returns for that field. See the module docstring for the full reference.

    Parameters
    ----------
    program, pass_, detector, visit_id, exposure, optical_element, exposure_type
        Filter criteria (see module docstring).
    product_type : 'l2' | 'p_visit_coadd' | None
        Server-side filter on which row family MAST returns. Left unset,
        both per-SCA (`l2`) and mosaic-tile (`p_visit_coadd`) rows come back.
    sca_only : bool
        Shortcut for product_type='l2'.
    data_level : 1 | 2 | 'gw' | None
        BACKWARDS-COMPAT shortcut for `kinds`. 1 → ['uncal'], 2 → ['cal'],
        'gw' → ['gw'], None → all kinds. Ignored if `kinds` is set.
    kinds : str | list of str | 'all', optional
        Which product kinds (files per fileSetName row) to synthesize. See
        `PRODUCT_KINDS` for the full menu — 'uncal', 'cal', 'wcs', 'gw',
        'segm_sca', 'cat_sca' (per-SCA rows) plus 'coadd', 'segm', 'cat'
        (mosaic rows). Kinds are family-aware: 'cal' only expands per-SCA
        rows, 'coadd' only expands mosaic rows — so mixing them in one call
        is safe. Overrides `data_level` if both are given.
    columns : list of str, optional
        Columns to request from MAST. Defaults to DEFAULT_COLUMNS.
    missions : MastMissions, optional
        Pre-authenticated session to reuse. If None, connect() is called.
    token : str, optional
        Explicit MAST token override; only consulted when missions is None.
    server : str, optional
        Override the MAST server URL (e.g. ``'https://mastint.stsci.edu'``).
        Only consulted when missions is None; also accepts the module-level
        ``MAST_SERVER`` default.  Temporary until MAST OPS is repopulated.
    enumerate_products : bool
        If False (default, FAST), skip the second MAST round-trip and derive
        filenames locally from the `fileSetName` column via Roman's naming
        convention. If True, use MAST's authoritative product-list endpoint
        (get_unique_product_list + filter_products) — this is a second server
        round-trip that can take a very long time on wide searches. In this
        mode the `kinds` list becomes an OR-filter of file_suffix values.
    days : int | float, optional
        Keep only exposures whose ``exposure_start_time`` falls within the
        last *days* days from now (UTC).  Applied client-side after
        ``query_criteria`` returns.  Mutually exclusive with ``start_date``.
    start_date : str | datetime, optional
        Keep only exposures on or after this UTC date/time.  Accepts ISO-8601
        strings (``'2025-01-15'``, ``'2025-01-15T12:00:00'``) or a
        ``datetime`` object.  Applied client-side.  Mutually exclusive with
        ``days``.
    l2_dir : str | list of str, optional
        Use local L2 `_cal.asdf` files instead of MAST (folders searched
        recursively, `cal_files.txt` lists or files; e.g. roman-l1-batch's
        `<root>/<program>/l2`). The filters are applied to the local files;
        see `list_local`.
    exclude_visit_id : str, optional
        Comma-separated visit_id wildcards to drop, client-side.
    ma_table : str, optional
        Keep only exposures whose MA table name matches these comma-separated
        globs, e.g. 'IM_*' (regular imaging); a leading '!' drops matches
        ('!DEFOCUS*'). Client-side, on the `ma_table_name` column.

    Returns
    -------
    DataResults
    """
    # Several execution plans (tuple from --execution-plan 3,5): MAST can only
    # filter on one, so query the program and keep the plans client-side.
    plans = None
    if isinstance(execution_plan, tuple):
        plans, execution_plan = execution_plan, None

    if l2_dir is not None:
        if kinds is not None or data_level not in (2, None):
            raise ValueError('local L2 files (l2_dir) are _cal only: '
                             'drop --kinds / --data-level')
        return list_local(
            l2_dir, program=program, execution_plan=execution_plan,
            pass_=pass_, segment=segment, observation=observation,
            visit=visit, detector=detector, visit_id=visit_id,
            exposure=exposure, optical_element=optical_element,
            exposure_type=exposure_type, days=days, start_date=start_date,
            exclude_visit_id=exclude_visit_id, plans=plans, ma_table=ma_table)

    if missions is None:
        with _timed("Authenticating with MAST"):
            missions = connect(token=token, server=server)

    if days is not None and start_date is not None:
        raise ValueError("Specify at most one of 'days' and 'start_date'")

    if sca_only:
        if product_type not in (None, 'l2'):
            raise ValueError(
                f"sca_only=True conflicts with product_type={product_type!r}"
            )
        product_type = 'l2'

    kind_names = _resolve_kinds(kinds, data_level)
    # product_type='any': no product_type filter at all, not even the automatic
    # one below (some products, e.g. program 1024 pass 27 L1, have rows without it).
    no_pin = product_type == 'any'
    if no_pin:
        product_type = None

    # MAST does not honor `visit_id` as a server-side filter for coadd rows
    # (their visit_id column is empty/masked). If the user asks for coadd
    # kinds and passed a visit_id, decode its components and use those as the
    # server-side filter, then keep a copy for client-side fileSetName filter.
    visit14_filter = None
    if visit_id is not None and is_coadd_only(kind_names):
        try:
            parts = parse_visit_id(visit_id)
        except ValueError:
            parts = None
        if parts is not None:
            # Build a 14-digit "visit14" for client-side fileSetName match:
            # coadd fileSetName encodes the visit_id minus the program prefix.
            visit14_filter = str(visit_id)[5:]  # PPPPPCCAAASSSOOOVVV → CCAAASSSOOOVVV
            # Only fill server-side components the user didn't already pass.
            _log(f"Coadd-only kinds + visit_id={visit_id!r}: MAST ignores "
                 f"visit_id for coadd rows; decoding into components "
                 f"(and client-side filter on visit14={visit14_filter!r}).")
            if program is None:         program = parts['program']
            if execution_plan is None:  execution_plan = parts['execution_plan']
            if pass_ is None:           pass_ = parts['pass']
            if segment is None:         segment = parts['segment']
            if observation is None:     observation = parts['observation']
            if visit is None:           visit = parts['visit']
            visit_id = None
        # If product_type wasn't pinned, pin it now for a smaller server response.
        if product_type is None:
            product_type = 'p_visit_coadd'

    # Generalization: if every requested kind lives in one product_type family
    # and the caller didn't pin product_type explicitly, push it server-side.
    # Without this, MAST returns rows from both families and its 5000-row cap
    # can silently drop the rows the caller actually wanted.
    if product_type is None and not no_pin:
        families = _kinds_product_types(kind_names)
        if len(families) == 1:
            product_type = next(iter(families))
            _log(f"Kinds {kind_names} all belong to product_type={product_type!r}; "
                 f"pinning server-side to avoid the 5000-row cap dropping matches.")

    # Build the ">= YYYY-MM-DDTHH:MM:SS" range string MAST accepts for datetime fields.
    est_filter = None
    if days is not None or start_date is not None:
        cutoff = _parse_cutoff(days=days, start_date=start_date)
        est_filter = f'>= {cutoff.strftime("%Y-%m-%dT%H:%M:%S")}'

    search = _build_search(
        program=program, execution_plan=execution_plan, pass_=pass_,
        segment=segment, observation=observation, visit=visit,
        detector=detector, visit_id=visit_id, exposure=exposure,
        optical_element=optical_element, exposure_type=exposure_type,
        product_type=product_type,
        exposure_start_time=est_filter,
    )
    _log(f"Search criteria: {search or '(none — matching everything)'}")
    if not search:
        _log("WARNING: no filters set — this may return a huge result set "
             "and take a very long time.")

    _log(f"Product kinds requested: {kind_names}")

    # When kinds were explicitly requested, data_level is not the right label
    # (it defaults to 2 even for coadd-only queries). Clear it so print_summary
    # shows kinds instead of a misleading "Data level: 2 (suffix: _cal)".
    if kinds is not None:
        data_level = None

    program_first = (plans is None and est_filter is not None and 'program' not in search
                     and 'visit_id' not in search and 'detector' not in search
                     and getattr(getattr(missions, '_service_api_connection', None),
                                 '_session', None) is not None)
    with _timed("query_criteria (metadata search)"):
        if program_first:
            results = _query_program_first(missions, search, columns or DEFAULT_COLUMNS,
                                           exclude_visit_id)
        elif plans is None:
            results = _query_criteria_paginated(
                missions, search, select_cols=columns or DEFAULT_COLUMNS,
            )
        else:
            # One server-side query per plan: far fewer rows (and cap splits)
            # than querying the whole program and filtering client-side.
            from astropy.table import vstack
            pieces = []
            for p in plans:
                sub = _query_criteria_paginated(
                    missions, {**search, 'execution_plan': p},
                    select_cols=columns or DEFAULT_COLUMNS,
                )
                _log(f"execution plan {p}: {len(sub)} rows")
                if len(sub) > 0:
                    pieces.append(sub)
            results = (vstack(pieces, join_type='outer', metadata_conflicts='silent')
                       if pieces else sub)

    # Client-side filter: keep only coadd fileSetNames matching the requested
    # visit14. Applied here so both fast-path and enumerate paths inherit it.
    if visit14_filter is not None and len(results) > 0 and 'fileSetName' in results.colnames:
        import numpy as _np
        keep = _np.array([
            _COADD_FILESET_RE.match(str(fsn)) is not None
            and _COADD_FILESET_RE.match(str(fsn)).group('visit14') == visit14_filter
            for fsn in results['fileSetName']
        ])
        n_before = len(results)
        results = results[keep]
        _log(f"visit14 client-side filter: kept {len(results)} of {n_before} rows")
    if plans is not None and len(results) > 0:
        n_before = len(results)
        results = results[[_row_plan(r) in plans for r in results]]
        _log(f"execution plans {plans} client-side filter: kept {len(results)} of {n_before} rows")
    if exclude_visit_id and len(results) > 0:
        n_before = len(results)
        results = results[[not _visit_excluded(_row_visit_id(r), exclude_visit_id)
                           for r in results]]
        _log(f"--exclude-visit-id {exclude_visit_id!r}: kept {len(results)} of {n_before} rows")
    if ma_table and len(results) > 0:
        n_before = len(results)
        if 'ma_table_name' not in results.colnames:
            raise ValueError("--ma-table: this MAST server returns no ma_table_name column")
        results = results[[_ma_table_ok(_str_or_none(r['ma_table_name']), ma_table) for r in results]]
        _log(f"--ma-table {ma_table!r}: kept {len(results)} of {n_before} rows")
    _log(f"query_criteria returned {len(results)} rows")

    if len(results) == 0:
        return DataResults(
            search=search, data_level=data_level,
            results=results, products=None, filtered=results,
            missions=missions, kind_names=kind_names,
        )

    if enumerate_products:
        # Authoritative but slow — one extra MAST round-trip that can time
        # out on wide searches. Kept for the case where you truly need MAST's
        # own product list (e.g. checking for products we don't know about).
        with _timed(f"get_unique_product_list on {len(results)} rows "
                    "(second MAST round-trip; slow on wide searches)"):
            products = _product_list_retry(missions, results)
        _log(f"get_unique_product_list returned {len(products)} unique products")
        filtered = _filter_products_by_kinds(missions, products, kind_names)

        return DataResults(
            search=search, data_level=data_level,
            results=results, products=products, filtered=filtered,
            missions=missions, kind_names=kind_names,
        )

    # Fast path: derive filenames locally from fileSetName. No second MAST call.
    _log("Building filenames locally from fileSetName (fast path; "
         "pass enumerate_products=True to hit MAST's product list instead).")
    filtered = _synthesize_products(results, kind_names)
    _log(f"Synthesized {len(filtered)} filenames from {len(results)} rows "
         f"({len(kind_names)} kind(s))")

    return DataResults(
        search=search, data_level=data_level,
        results=results, products=None, filtered=filtered,
        missions=missions, kind_names=kind_names,
    )


def _filter_products_by_kinds(missions, products, kind_names):
    """Keep the products whose suffix is one of `kind_names`."""
    suffixes = sorted({PRODUCT_KINDS[k]['suffix'] for k in kind_names})
    with _timed(f"filter_products(file_suffix={suffixes})"):
        filtered = missions.filter_products(products, file_suffix=suffixes)
    _log(f"filter_products kept {len(filtered)} of {len(products)} products")

    # filter_products matches the file_suffix column exactly; for coadd
    # products that column may be absent or unpopulated on MAST's side.
    # Fall back to matching the suffix against the filename directly.
    if len(filtered) == 0 and len(products) > 0:
        _log("filter_products returned 0 — falling back to filename-suffix match")
        import numpy as _np
        mask = _np.array([
            any(str(fn).endswith(f"{s}{e}")
                for k in kind_names
                for s, e in [(PRODUCT_KINDS[k]['suffix'], PRODUCT_KINDS[k]['ext'])])
            for fn in products['filename']
        ])
        filtered = products[mask]
        _log(f"filename-suffix fallback kept {len(filtered)} of {len(products)} products")
    return filtered


# ---------------------------------------------------------------------------
# Local L2 files (roman-l1-batch output, or any folder of _cal.asdf files)
# ---------------------------------------------------------------------------

# A per-SCA product filename: fileSetName (no greedy \w+ filter, unlike
# _FILESET_RE, so the product suffix stays out of it) + `_<suffix>.<ext>`.
_LOCAL_FILE_RE = re.compile(
    r'(?P<fileset>r(?P<visit_id>\d{19})_(?P<exposure>\d{4})_wfi(?P<sca>\d{2})'
    r'_(?P<filter>[A-Za-z0-9]+))_'
)


class LocalMissions:
    """Stands in for `MastMissions` when the L2 files are on local disk.

    `read_product(filename)` opens the local file with asdf, the same object
    MAST's `read_product` returns, so every tool that streams through
    `missions.read_product` (roman_fits._stream_one_sca, stream_exposure,
    ...) reads the local file instead. `download_file` copies a sibling
    product (e.g. the `_cat.parquet` roman-l1-batch keeps next to the
    `_cal.asdf`). Picklable, so roman-phot can hand it to worker processes.
    """
    is_local = True

    def __init__(self, paths):
        self.paths = dict(paths)          # filename -> absolute path
        self._dirs = {}                   # fileSetName -> folder
        for fn, path in self.paths.items():
            m = _LOCAL_FILE_RE.match(fn)
            if m:
                self._dirs[m.group('fileset')] = os.path.dirname(path)

    def local_path(self, filename):
        fn = os.path.basename(str(filename))
        if fn in self.paths:
            return self.paths[fn]
        m = _LOCAL_FILE_RE.match(fn)
        folder = self._dirs.get(m.group('fileset')) if m else None
        if folder and os.path.exists(os.path.join(folder, fn)):
            return os.path.join(folder, fn)
        raise FileNotFoundError(f'{fn}: not among the local L2 files')

    def read_product(self, uri, **kwargs):
        import asdf
        kwargs.setdefault('lazy_load', True)
        kwargs.setdefault('memmap', False)
        return asdf.open(self.local_path(uri), **kwargs)

    def download_file(self, uri, *, local_path=None, **kwargs):
        import shutil
        try:
            src = self.local_path(uri)
        except FileNotFoundError as e:
            return 'ERROR', str(e), None
        dest = local_path or os.path.basename(src)
        if os.path.isdir(dest):
            dest = os.path.join(dest, os.path.basename(src))
        if os.path.abspath(dest) != os.path.abspath(src):
            shutil.copyfile(src, dest)
        return 'COMPLETE', None, None


def find_local_l2(paths):
    """{filename: path} for every per-SCA `*_cal.asdf` under `paths`.

    Each path may be a folder (searched recursively; roman-l1-batch's
    `.tmp-*` work folders are skipped), a text file listing files one per
    line (roman-l1-batch's `cal_files.txt`; relative lines are relative to
    the list), or a `_cal.asdf` file. A filename seen twice keeps the first.
    """
    if isinstance(paths, (str, os.PathLike)):
        paths = [paths]
    found = []
    for p in paths:
        p = os.path.abspath(os.path.expanduser(os.fspath(p)))
        if os.path.isdir(p):
            for root, dirs, files in os.walk(p):
                dirs[:] = sorted(d for d in dirs if not d.startswith('.tmp-'))
                found += [os.path.join(root, f) for f in sorted(files)
                          if f.endswith('_cal.asdf')]
        elif p.endswith('.asdf'):
            if not os.path.exists(p):
                raise FileNotFoundError(f"--l2-dir: no such file: {p}")
            found.append(p)
        elif os.path.isfile(p):
            with open(p) as fh:
                for line in fh:
                    line = line.strip()
                    if line and not line.startswith('#'):
                        found.append(os.path.join(os.path.dirname(p),
                                                  os.path.expanduser(line)))
        else:
            raise FileNotFoundError(f"--l2-dir: no such file or folder: {p}")
    out = {}
    for path in found:
        fn = os.path.basename(path)
        if not _LOCAL_FILE_RE.match(fn) or not fn.endswith('_cal.asdf'):
            _log(f'WARNING: not a per-SCA _cal.asdf name, skipped: {path}')
        elif not os.path.exists(path):
            _log(f'WARNING: listed file is missing, skipped: {path}')
        elif fn in out:
            if os.path.realpath(out[fn]) != os.path.realpath(path):
                _log(f'WARNING: {fn} found twice; using {out[fn]}')
        else:
            out[fn] = path
    return out


def _local_meta(path):
    """MAST-style metadata columns for one exposure, from one of its files.

    `ra`/`dec` are left out: MAST's are the `wcsinfo.ra_ref` of whichever
    SCA row comes first, which differs between SCAs, so pointing offsets
    (roman_stack) use the V1 axis instead, which every SCA file shares.
    """
    import asdf

    def _get(node, *keys):
        try:
            for k in keys:
                node = node[k]
        except (KeyError, TypeError):
            return None
        return node

    def _time(t):
        return None if t is None else (t.isot if hasattr(t, 'isot') else str(t))

    with asdf.open(path, lazy_load=True, memmap=False) as af:
        meta = af['roman']['meta']
        return {
            'exposure_type': _get(meta, 'exposure', 'type'),
            'exposure_start_time': _time(_get(meta, 'exposure', 'start_time')),
            'exposure_end_time': _time(_get(meta, 'exposure', 'end_time')),
            'exposure_time': _get(meta, 'exposure', 'exposure_time'),
            'ma_table_name': _get(meta, 'exposure', 'ma_table_name'),
            'ra_v1': _get(meta, 'pointing', 'ra_v1'),
            'dec_v1': _get(meta, 'pointing', 'dec_v1'),
            'pa_v3': _get(meta, 'pointing', 'pa_v3'),
            'investigator_name': _get(meta, 'program', 'investigator_name'),
            'program_title': _get(meta, 'program', 'title'),
        }


def list_local(paths, *, program=None, execution_plan=None, pass_=None,
               segment=None, observation=None, visit=None, detector=None,
               visit_id=None, exposure=None, optical_element=None,
               exposure_type=None, days=None, start_date=None, max_workers=8,
               exclude_visit_id=None, plans=None, ma_table=None):
    """`list_data` for local L2 `_cal.asdf` files: a DataResults whose
    `missions` is a `LocalMissions`, so streaming reads the local files.

    The filters match what MAST would return: the visit_id fields, detector,
    exposure and filter from the filename (`visit_id` may hold * wildcards,
    `optical_element` may be '!= DARK'); exposure_type and the date window
    from the file metadata, read from one file per exposure.
    """
    import fnmatch
    from concurrent.futures import ThreadPoolExecutor
    from astropy.table import Table

    if days is not None and start_date is not None:
        raise ValueError("Specify at most one of 'days' and 'start_date'")
    files = find_local_l2(paths)
    _log(f'Local L2: {len(files)} _cal.asdf file(s) under '
         f'{", ".join(map(str, [paths] if isinstance(paths, str) else paths))}')

    want = {'program': program, 'execution_plan': execution_plan,
            'pass': pass_, 'segment': segment, 'observation': observation,
            'visit': visit}
    det = _norm_detector(detector)
    elem = str(optical_element).strip().upper() if optical_element else None
    keep = {}
    for fn, path in files.items():
        m = _LOCAL_FILE_RE.match(fn)
        vid = m.group('visit_id')
        parts = parse_visit_id(vid)
        if any(v is not None and parts[k] != int(v) for k, v in want.items()):
            continue
        if plans is not None and parts['execution_plan'] not in plans:
            continue
        if visit_id is not None and not fnmatch.fnmatch(vid, str(visit_id).lstrip('r')):
            continue
        if exclude_visit_id and _visit_excluded(vid, exclude_visit_id):
            continue
        if exposure is not None and int(m.group('exposure')) != int(exposure):
            continue
        if det is not None and f"WFI{m.group('sca')}" != det:
            continue
        f = m.group('filter').upper()
        if elem is not None:
            if elem.startswith('!='):
                if f == elem[2:].strip():
                    continue
            elif f != elem:
                continue
        keep[fn] = path

    # Exposure-level metadata from one file per exposure (asdf reads only the
    # tree, ~0.1 s per file).
    first = {}
    for fn in sorted(keep):
        m = _LOCAL_FILE_RE.match(fn)
        first.setdefault((m.group('visit_id'), m.group('exposure')), keep[fn])

    def _read(path):
        try:
            return _local_meta(path)
        except Exception as e:
            _log(f'WARNING: could not read metadata from {path}: '
                 f'{type(e).__name__}: {e}')
            return {}

    with ThreadPoolExecutor(max_workers=max(1, min(max_workers, len(first) or 1))) as pool:
        metas = dict(zip(first, pool.map(_read, first.values())))

    rows = []
    for fn in sorted(keep):
        m = _LOCAL_FILE_RE.match(fn)
        meta = metas[(m.group('visit_id'), m.group('exposure'))]
        if exposure_type is not None and meta.get('exposure_type') != exposure_type:
            continue
        if ma_table and not _ma_table_ok(_str_or_none(meta.get('ma_table_name')), ma_table):
            continue
        rows.append({'fileSetName': m.group('fileset'), 'visit_id': m.group('visit_id'),
                     'detector': f"WFI{m.group('sca')}",
                     'optical_element': m.group('filter').upper(),
                     'filename': fn, **meta})
    cols = ['fileSetName', 'visit_id', 'detector', 'optical_element',
            'exposure_type', 'exposure_start_time', 'exposure_end_time',
            'exposure_time', 'ra_v1', 'dec_v1', 'pa_v3',
            'investigator_name', 'program_title', 'ma_table_name', 'filename']
    results = Table(rows=[[r.get(c) for c in cols] for r in rows], names=cols,
                    dtype=[object] * len(cols)) if rows else Table(names=cols, dtype=[object] * len(cols))
    if len(results) and (days is not None or start_date is not None):
        results = _filter_by_date(results, days=days, start_date=start_date)
    _log(f'Local L2: {len(results)} file(s) match the filters')

    search = {'l2_dir': paths, **_build_search(
        program=program, execution_plan=execution_plan, pass_=pass_,
        segment=segment, observation=observation, visit=visit,
        detector=detector, visit_id=visit_id, exposure=exposure,
        optical_element=optical_element, exposure_type=exposure_type)}
    filtered = results['filename',] if len(results) else Table(names=['filename'], dtype=[object])
    return DataResults(
        search=search, data_level=2, results=results, products=filtered,
        filtered=filtered,
        missions=LocalMissions({fn: keep[fn] for fn in filtered['filename']}),
        kind_names=['cal'],
    )


def verify_exposures(res, exposures, sentinel=False):
    """Re-check `exposures` (from a fast-path `res`) against MAST's product list.

    Same answer as `enumerate_products=True`, but MAST only enumerates the
    rows of these exposures (~1 s each) instead of every row the search
    matched (~2 min for one day of data). Returns new Exposure objects, in
    input order, keeping only the SCAs whose file MAST can actually serve;
    an exposure with none comes back with empty `scas`.

    sentinel=True checks one SCA per exposure: if MAST serves it, the exposure
    is ingested and keeps the SCAs its metadata rows list (a file still missing
    is skipped by the worker's stream with a warning).
    """
    import dataclasses
    import numpy as _np

    if not exposures:
        return []
    keys = {e.key for e in exposures}
    rows = res.results
    keep = _np.zeros(len(rows), dtype=bool)
    seen = set()
    for i, fsn in enumerate(rows['fileSetName']):
        m = _FILESET_RE.match(str(fsn))
        key = (m.group('visit_id'), int(m.group('exposure'))) if m else None
        # sentinel: one SCA row per exposure (MAST's product list costs ~0.4 s
        # per row; 18 rows per exposure took 58 min for 350 exposures, watch 45125)
        keep[i] = key in keys and (not sentinel or key not in seen)
        if keep[i]:
            seen.add(key)
    sub = rows[keep]
    if sentinel and len(sub):
        with _timed(f"get_unique_product_list on {len(sub)} sentinel rows "
                    f"(1 SCA per exposure, {len(exposures)} exposure(s))"):
            products = _product_list_retry(res.missions, sub, chunk=50)
        served = set(_np.asarray(_filter_products_by_kinds(
            res.missions, products, res.kind_names)['filename']).astype(str))
        ok = set()
        for fsn in sub['fileSetName']:
            m = _FILESET_RE.match(str(fsn))
            if any(f.startswith(str(fsn)) for f in served):
                ok.add((m.group('visit_id'), int(m.group('exposure'))))
        return [e if e.key in ok else dataclasses.replace(e, scas=[], filenames=[])
                for e in exposures]

    found = {}
    if len(sub):
        with _timed(f"get_unique_product_list on {len(sub)} rows "
                    f"({len(exposures)} exposure(s))"):
            products = _product_list_retry(res.missions, sub)
        filtered = _filter_products_by_kinds(res.missions, products, res.kind_names)
        found = {e.key: e for e in _group_exposures(sub, res.data_level, filtered=filtered)}
    return [found.get(e.key) or dataclasses.replace(e, scas=[], filenames=[])
            for e in exposures]


# ---------------------------------------------------------------------------
# Fast-path filename synthesis
# ---------------------------------------------------------------------------

def _synthesize_products(results, kind_names):
    """Build a fake products Table with one 'filename' column, locally.

    Roman WFI filenames follow the pattern ``{fileSetName}{suffix}{ext}``,
    e.g. ``r0011401057001001001_0001_wfi04_f062_cal.asdf``. `fileSetName` is
    already in the metadata result, so we don't need to ask MAST what
    products exist — we know.

    Kinds are family-aware: a `cal` kind (product_type='l2') is only
    synthesized for rows whose product_type is 'l2', and a `coadd` kind is
    only synthesized for 'p_visit_coadd' rows. This keeps mixed-family
    searches honest — no invented `_cal.asdf` for a mosaic row.
    """
    from astropy.table import Table

    if 'fileSetName' not in results.colnames:
        raise RuntimeError(
            "query_criteria result has no fileSetName column — cannot build "
            "filenames locally. Retry with enumerate_products=True."
        )
    has_pt = 'product_type' in results.colnames

    filenames = []
    for row in results:
        fsn = row['fileSetName']
        if fsn is None or str(fsn) in ('', '--'):
            continue
        row_pt = str(row['product_type']) if has_pt else None

        for k in kind_names:
            spec = PRODUCT_KINDS[k]
            # Only emit this kind for rows of the matching family; if we
            # didn't get product_type back for some reason, be permissive.
            if has_pt and row_pt != spec['product_type']:
                continue
            filenames.append(f"{fsn}{spec['suffix']}{spec['ext']}")

    return Table({'filename': filenames})


# ---------------------------------------------------------------------------
# Reporting
# ---------------------------------------------------------------------------

# Terminal color helpers. Auto-disabled when stdout is not a TTY (piping,
# redirect, capturing output). Respects NO_COLOR (https://no-color.org) and
# the module-level COLOR override set by --color / --no-color.
COLOR = None   # None → auto; True → force on; False → force off

# 256-color codes for the six visit_id chunks (used in header + visit_id string).
# Softer than the base 8-color palette; readable on both light and dark terms.
_CHUNK_COLORS = {
    'program':        '38;5;33',    # blue
    'execution_plan': '38;5;44',    # cyan
    'pass':           '38;5;40',    # green
    'segment':        '38;5;178',   # yellow / amber
    'observation':    '38;5;170',   # magenta
    'visit':          '38;5;203',   # red-orange
}


def _use_color():
    if COLOR is True:
        return True
    if COLOR is False:
        return False
    if os.getenv('NO_COLOR') is not None:
        return False
    return sys.stdout.isatty()


def _ansi(text, *codes):
    """Wrap `text` with ANSI SGR codes, or return it unchanged if color is off."""
    if not codes or not _use_color():
        return text
    return f"\x1b[{';'.join(codes)}m{text}\x1b[0m"


def _colorize_visit_id(vid: str) -> str:
    """Color a 19-digit visit_id by its P/EP/Pass/Seg/Obs/Vis chunks."""
    if len(vid) != 19 or not vid.isdigit():
        return vid
    return (
        _ansi(vid[0:5],   _CHUNK_COLORS['program'])
        + _ansi(vid[5:7],   _CHUNK_COLORS['execution_plan'])
        + _ansi(vid[7:10],  _CHUNK_COLORS['pass'])
        + _ansi(vid[10:13], _CHUNK_COLORS['segment'])
        + _ansi(vid[13:16], _CHUNK_COLORS['observation'])
        + _ansi(vid[16:19], _CHUNK_COLORS['visit'])
    )


def _pad_visible(text: str, visible_text: str, width: int) -> str:
    """Left-pad `text` so its VISIBLE width (ignoring ANSI) is `width`.

    Needed because f-string `<20` counts ANSI escape bytes as characters.
    """
    padding = max(0, width - len(visible_text))
    return text + (' ' * padding)


def _visible_len(s: str) -> int:
    """Length of `s` ignoring ANSI SGR escape sequences."""
    import re
    return len(re.sub(r'\x1b\[[0-9;]*m', '', s))


def _pad_visible(text: str, width: int, align: str = '<') -> str:
    """Pad `text` so its VISIBLE width is `width`, respecting `align`.

    `align` is '<' (left), '>' (right), or '^' (center).  Handles strings
    that already contain ANSI escapes.
    """
    vlen = _visible_len(text)
    pad = max(0, width - vlen)
    if align == '>':
        return (' ' * pad) + text
    if align == '^':
        left = pad // 2
        right = pad - left
        return (' ' * left) + text + (' ' * right)
    return text + (' ' * pad)


def _fmt_int(v, w, changed):
    """Integer with bold-on-change / dim-when-repeated.
    `w` is a legacy hint; padding is done by the column layer now."""
    if v is None:
        return '—'
    s = str(v) if w <= 0 else f"{v:>{w}}"
    return _ansi(s, '1') if changed else _ansi(s, '2')


def _fmt_scas(n_scas, expected=18):
    """Green if SCA count is nominal, yellow if short, else plain."""
    s = f"{n_scas:>5}"
    if n_scas == expected:
        return _ansi(s, '38;5;40')      # green
    if n_scas < expected:
        return _ansi(s, '38;5;220')     # yellow
    return s


def _fmt_time(t) -> str:
    """Format a timestamp as 'YYYY-MM-DDTHH:MM:SS' (whole seconds)."""
    if t is None or t == '':
        return ''
    s = str(t).strip()
    if '.' in s:
        s = s.split('.', 1)[0]
    for suf in ('Z', '+00:00'):
        if s.endswith(suf):
            s = s[: -len(suf)]
    return s.replace(' ', 'T')[:19]


def _truncate(s: str, w: int) -> str:
    """Truncate string `s` to width `w` with ellipsis if needed."""
    if s is None:
        return ''
    s = str(s)
    return s if len(s) <= w else s[: max(0, w - 1)] + '…'


# Column widths for print_summary
PI_COL_WIDTH    = 22
TITLE_COL_WIDTH = 40


# ---------------------------------------------------------------------------
# print_summary column definitions
# ---------------------------------------------------------------------------
# Each entry is (key, header, width, align, cell_fn, group).
#   cell_fn(exp, ctx) -> str   returns the (possibly ANSI-colored) cell text.
#   ctx is a dict with 'changed' (dict of flags), 'index' (1-based row #), etc.
# Column visibility is filtered by the flags: proposal / pitch_roll.
# ---------------------------------------------------------------------------

def _c_index(exp, ctx):
    return _ansi(f"{ctx['index']}", '2')

def _c_visit_id(exp, ctx):
    return _colorize_visit_id(exp.visit_id)

def _c_prog(exp, ctx):
    return _fmt_int(exp.program, 0, ctx['changed']['program'])
def _c_ep(exp, ctx):
    return _fmt_int(exp.execution_plan, 0, ctx['changed']['execution_plan'])
def _c_pass(exp, ctx):
    return _fmt_int(exp.pass_, 0, ctx['changed']['pass'])
def _c_seg(exp, ctx):
    return _fmt_int(exp.segment, 0, ctx['changed']['segment'])
def _c_obs(exp, ctx):
    return _fmt_int(exp.observation, 0, ctx['changed']['observation'])
def _c_vis(exp, ctx):
    return _fmt_int(exp.visit, 0, ctx['changed']['visit'])
def _c_exp(exp, ctx):
    return _fmt_int(exp.exposure, 0, ctx['changed']['exposure'])

def _c_filter(exp, ctx):
    return str(exp.optical_element) if exp.optical_element else ''

def _c_scas(exp, ctx):
    return _fmt_scas(exp.n_scas).strip()

def _c_float(attr, fmt):
    def fn(exp, ctx):
        v = getattr(exp, attr)
        return '—' if v is None else format(v, fmt)
    return fn

def _c_pi(exp, ctx):
    return _truncate(exp.pi or '—', ctx['pi_width'])
def _c_title(exp, ctx):
    return _truncate(exp.program_title or '—', ctx['title_width'])

def _c_ma(exp, ctx):
    return exp.ma_table_name or '—'

def _c_start(exp, ctx):
    return _fmt_time(exp.exposure_start_time)
def _c_end(exp, ctx):
    return _fmt_time(exp.exposure_end_time)

# NB: `width` here is the *visible* width the cell/header will be padded to.
_COLUMNS = [
    # key            header           w   align  cell_fn                         group
    ('index',        '#',             3,  '>',   _c_index,                       None),
    ('visit_id',     'Visit ID',     19,  '<',   _c_visit_id,                    None),
    ('program',      'Prog',          5,  '>',   _c_prog,                        None),
    ('exec_plan',    'EP',            2,  '>',   _c_ep,                          None),
    ('pass',         'Pass',          4,  '>',   _c_pass,                        None),
    ('segment',      'Seg',           3,  '>',   _c_seg,                         None),
    ('observation',  'Obs',           3,  '>',   _c_obs,                         None),
    ('visit',        'Vis',           3,  '>',   _c_vis,                         None),
    ('exposure',     'Exp',           4,  '>',   _c_exp,                         None),
    ('filter',       'Filter',        7,  '<',   _c_filter,                      None),
    ('scas',         'SCAs',          4,  '>',   _c_scas,                        None),
    ('ra',           'RA',           10,  '>',   _c_float('ra',     '10.5f'),    None),
    ('dec',          'Dec',          10,  '>',   _c_float('dec',    '+10.5f'),   None),
    ('ra_v1',        'V1 RA',        10,  '>',   _c_float('ra_v1',  '10.5f'),    None),
    ('dec_v1',       'V1 Dec',       10,  '>',   _c_float('dec_v1', '+10.5f'),   None),
    ('pa_v3',        'PA(V3)',        7,  '>',   _c_float('pa_v3',  '7.3f'),     None),
    ('pitch',        'Pitch',         7,  '>',   _c_float('pitch',  '7.3f'),     'pitch_roll'),
    ('roll',         'Roll',          7,  '>',   _c_float('roll',   '7.3f'),     'pitch_roll'),
    ('yaw',          'Yaw',           7,  '>',   _c_float('yaw',    '7.2f'),     'pitch_roll'),
    ('pi',           'PI',           22,  '<',   _c_pi,                          'proposal'),
    ('ma_table',     'MA table',     14,  '<',   _c_ma,                          'ma_table'),
    ('start',        'Start (UTC)',  19,  '<',   _c_start,                       None),
    ('end',          'End (UTC)',    19,  '<',   _c_end,                         None),
]

# Header color per key (falls back to bold-only if not listed)
_HEADER_COLORS = {
    'program':     _CHUNK_COLORS['program'],
    'exec_plan':   _CHUNK_COLORS['execution_plan'],
    'pass':        _CHUNK_COLORS['pass'],
    'segment':     _CHUNK_COLORS['segment'],
    'observation': _CHUNK_COLORS['observation'],
    'visit':       _CHUNK_COLORS['visit'],
}


def print_summary(res: DataResults, max_rows: int = 100, show_files: bool = False,
                  show_proposal: bool = True, pi_width: int = PI_COL_WIDTH,
                  title_width: int = TITLE_COL_WIDTH):
    """Print a compact, human-readable summary of a DataResults.

    Exposures (grouped per visit_id + exposure number) are always shown, since
    that's the natural display unit. Pass ``show_files=True`` to also dump the
    flat filename list at the end.

    Terminal color is on when writing to a TTY and off when redirected. Force
    it with ``--color always`` / ``--no-color`` on the CLI, or the ``COLOR``
    module attribute in Python (True / False / None).
    """
    print("=" * 70)
    print("Roman MAST — list_data")
    print("=" * 70)
    print(f"  Criteria      : {res.search or '(none — matching everything)'}")
    if res.kind_names is not None:
        print(f"  Kinds         : {', '.join(res.kind_names)}")
    else:
        print(f"  Data level    : {res.data_level!r}  "
              f"(suffix filter: {DATA_LEVEL_SUFFIX.get(res.data_level, 'none')})")
    fast_path = res.products is None and res.n_results > 0
    print(f"  Result rows   : {res.n_results}"
          + ("  (files inferred — add --enumerate-products to verify)" if fast_path else ""))
    print(f"  Products kept : {res.n_products}")
    print(f"  Exposures     : {res.n_exposures}")
    if res.n_coadd_groups:
        print(f"  Coadd groups  : {res.n_coadd_groups}  "
              f"({sum(g.n_tiles for g in res.coadd_groups)} skycell tiles)")

    if res.n_products == 0:
        if res.n_results > 0:
            if res.kind_names is not None:
                hint = f" (kinds: {', '.join(res.kind_names)})"
            else:
                suffix = DATA_LEVEL_SUFFIX.get(res.data_level, '')
                hint = (f" (data_level={res.data_level!r} → suffix {suffix!r})"
                        if res.data_level is not None else '')
            print(f"\n  {res.n_results} row(s) returned by MAST but none have "
                  f"a matching file{hint}.\n"
                  f"  The observation may not have been processed yet, or the "
                  f"files may be under a different kind or data level.")
        else:
            print("\n  (no products match)")
        return

    if res.n_exposures:
        print()
        # Legend: each label is colored the same as its column of digits in the
        # visit_id below. Learn once, then a glance at the visit_id shows the
        # whole (program / execution / pass / …) breakdown.
        legend = ' / '.join([
            _ansi('Program',     _CHUNK_COLORS['program']),
            _ansi('ExecPlan',    _CHUNK_COLORS['execution_plan']),
            _ansi('Pass',        _CHUNK_COLORS['pass']),
            _ansi('Segment',     _CHUNK_COLORS['segment']),
            _ansi('Observation', _CHUNK_COLORS['observation']),
            _ansi('Visit',       _CHUNK_COLORS['visit']),
        ])
        print(f"  visit_id decoded as PPPPPCCAAASSSOOOVVV → {legend}")
        print()

        # Decide which columns are active for this run
        show_pitch_roll = any(e.pitch is not None for e in res.exposures)
        show_proposal = show_proposal and any(e.pi is not None or e.program_title is not None for e in res.exposures)

        # Build active column list, respecting groups and dynamic widths
        active_cols = []
        for col in _COLUMNS:
            key, header, width, align, cell_fn, group = col
            if group == 'pitch_roll' and not show_pitch_roll:
                continue
            if group == 'proposal' and not show_proposal:
                continue
            if group == 'ma_table' and not any(e.ma_table_name for e in res.exposures):
                continue
            # Override width for proposal columns if caller specified it
            if key == 'pi':
                width = pi_width
            elif key == 'program_title':
                width = title_width
            active_cols.append((key, header, width, align, cell_fn, group))

        SEP = "  "   # single, consistent separator between every column

        # --- Header --------------------------------------------------------------
        header_cells = []
        for key, header, width, align, _, _ in active_cols:
            code_args = ['1']  # bold
            if key in _HEADER_COLORS:
                code_args.append(_HEADER_COLORS[key])
            header_cells.append(_pad_visible(_ansi(header, *code_args), width, align))
        header_line = SEP.join(header_cells)
        print(header_line)
        # Separator line matches actual header width (ignoring ANSI codes)
        sep_width = _visible_len(header_line)
        print(_ansi("  " + "-" * sep_width, '2'))

        # --- Rows ----------------------------------------------------------------
        prev = None
        for i, exp in enumerate(res.exposures):
            if i >= max_rows:
                print(_ansi(f"  ... and {res.n_exposures - max_rows} more exposures", '2'))
                break

            changed = {
                'program':        prev is None or exp.program        != prev.program,
                'execution_plan': prev is None or exp.execution_plan != prev.execution_plan,
                'pass':           prev is None or exp.pass_          != prev.pass_,
                'segment':        prev is None or exp.segment        != prev.segment,
                'observation':    prev is None or exp.observation    != prev.observation,
                'visit':          prev is None or exp.visit          != prev.visit,
                'exposure':       prev is None or exp.exposure       != prev.exposure,
            }
            ctx = {
                'index':           i + 1,
                'changed':         changed,
                'show_pitch_roll': show_pitch_roll,
                'pi_width':        pi_width,
                'title_width':     title_width,
            }

            cells = []
            for key, _, width, align, cell_fn, _ in active_cols:
                raw = cell_fn(exp, ctx)
                cells.append(_pad_visible(raw, width, align))
            print(SEP.join(cells))

            prev = exp

    if res.n_coadd_groups:
        print_coadd_groups(res.coadd_groups, max_rows=max_rows)

    # --- Products by kind ------------------------------------------------
    # Group the flat filename list into the PRODUCT_KINDS families so a
    # mixed-kind query (--kinds cal,coadd,cat) actually shows what's there.
    if res.n_products:
        by_kind = _classify_products(res.filenames)
        print()
        print(_ansi("  Products by kind:", '1'))
        print(f"    {'kind':<10} {'suffix':<15} {'count':>6}  {'example':<60}")
        print("    " + "-" * 92)
        for kind_name, entries in by_kind.items():
            if not entries:
                continue
            spec = PRODUCT_KINDS.get(kind_name)
            if spec is not None:
                label = _ansi(f"{kind_name:<10}", _CHUNK_COLORS['pass'])
                suffix = f"{spec['suffix']}{spec['ext']}"
            else:
                label = _ansi(f"{kind_name:<10}", '38;5;244')  # unknown → grey
                suffix = '(unrecognized)'
            example = entries[0]
            if len(example) > 60:
                example = example[:57] + '...'
            print(f"    {label} {suffix:<15} {len(entries):>6}  {example}")

    if show_files:
        print("\n  Files:")
        for i, name in enumerate(res.filenames):
            if i >= max_rows:
                print(f"    ... and {res.n_products - max_rows} more")
                break
            print(f"    {name}")


def _c_tiles(grp, ctx):
    return str(grp.n_tiles)

def _c_exptime(grp, ctx):
    try:
        return f"{float(grp.exposure_time):.1f}"
    except (TypeError, ValueError):
        return '—'

# Same look as the exposure table: one row per L3 visit coadd (visit +
# filter). `#` is what `roman-fits --groups` takes.
_COADD_COLUMNS = [
    ('index',        '#',             3,  '>',   _c_index),
    ('visit_id',     'Visit ID',     19,  '<',   _c_visit_id),
    ('program',      'Prog',          5,  '>',   _c_prog),
    ('exec_plan',    'EP',            2,  '>',   _c_ep),
    ('pass',         'Pass',          4,  '>',   _c_pass),
    ('segment',      'Seg',           3,  '>',   _c_seg),
    ('observation',  'Obs',           3,  '>',   _c_obs),
    ('visit',        'Vis',           3,  '>',   _c_vis),
    ('filter',       'Filter',        7,  '<',   _c_filter),
    ('tiles',        'Tiles',         5,  '>',   _c_tiles),
    ('ra',           'RA',           10,  '>',   _c_float('ra',  '10.5f')),
    ('dec',          'Dec',          10,  '>',   _c_float('dec', '+10.5f')),
    ('exptime',      'ExpTime',       8,  '>',   _c_exptime),
    ('start',        'Start (UTC)',  19,  '<',   _c_start),
]


def print_coadd_groups(groups, max_rows: int = 100, start_index: int = 1):
    """Table of L3 visit coadds (one row per visit + filter)."""
    SEP = "  "
    print()
    print(_ansi("  L3 visit coadds (skycell tiles per visit + filter):", '1'))
    header = SEP.join(
        _pad_visible(_ansi(h, *(['1', _HEADER_COLORS[k]] if k in _HEADER_COLORS
                                else ['1'])), w, a)
        for k, h, w, a, _ in _COADD_COLUMNS)
    print(header)
    print(_ansi("  " + "-" * _visible_len(header), '2'))
    prev = None
    for i, g in enumerate(groups):
        if i >= max_rows:
            print(_ansi(f"  ... and {len(groups) - max_rows} more groups", '2'))
            break
        changed = {k: prev is None or getattr(g, a) != getattr(prev, a)
                   for k, a in (('program', 'program'),
                                ('execution_plan', 'execution_plan'),
                                ('pass', 'pass_'), ('segment', 'segment'),
                                ('observation', 'observation'),
                                ('visit', 'visit'))}
        ctx = {'index': start_index + i, 'changed': changed}
        print(SEP.join(_pad_visible(fn(g, ctx), w, a)
                       for _, _, w, a, fn in _COADD_COLUMNS))
        prev = g


def print_coadd_tiles(tiles, max_rows: int = 100):
    """Table of skycell tiles (name, centre) — what `--skycells` takes."""
    print(f"    {'#':>4}  {'skycell':<14} {'RA':>10} {'Dec':>10}  file")
    print("    " + "-" * 92)
    for i, t in enumerate(tiles, start=1):
        if i > max_rows:
            print(f"    ... and {len(tiles) - max_rows} more tiles")
            break
        ra = '—' if t.ra is None else f"{t.ra:10.5f}"
        dec = '—' if t.dec is None else f"{t.dec:+10.5f}"
        print(f"    {i:>4}  {t.skycell:<14} {ra:>10} {dec:>10}  "
              f"{', '.join(t.filenames)}")


# Coadd/mosaic filenames start with r{PROGRAM}_p_v..., per-SCA filenames with
# r{19-digit visit_id}_. Used to disambiguate kinds with shared suffixes
# (segm / segm_sca and cat / cat_sca both have '_segm' / '_cat').
_COADD_FILENAME_RE = re.compile(r'^r\d{5}_p_v')


def _filename_family(fname):
    """Return 'p_visit_coadd' for a coadd-style filename, else 'l2'."""
    return 'p_visit_coadd' if _COADD_FILENAME_RE.match(fname) else 'l2'


def _classify_products(filenames):
    """Group filenames by which PRODUCT_KINDS entry they match, preserving order.

    Matching is family-aware — the coadd `_segm.asdf` classifies as 'segm'
    (product_type='p_visit_coadd'), while the per-SCA `_segm.asdf` classifies
    as 'segm_sca' (product_type='l2'), even though the suffixes are identical.
    Files that don't match any kind land in an 'other' bucket so surprises
    stay visible.
    """
    # Longest suffix first — e.g. hypothetical '_cal2' shouldn't be shadowed by '_cal'.
    lookup = sorted(
        ((spec['suffix'], spec['ext'], spec['product_type'], name)
         for name, spec in PRODUCT_KINDS.items()),
        key=lambda t: -len(t[0]),
    )
    buckets = {name: [] for name in PRODUCT_KINDS}
    buckets['other'] = []

    for fname in filenames:
        family = _filename_family(fname)
        matched = None
        for suffix, ext, spec_family, name in lookup:
            if spec_family != family:
                continue
            if fname.endswith(f'{suffix}{ext}'):
                matched = name
                break
        buckets[matched if matched else 'other'].append(fname)
    return buckets


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def parse_int_spec(s):
    """Parse '1' / '1-3' / '1,2,5' / '1-3,7' → sorted list of unique ints.

    None or '' returns None (meaning "all", caller's choice).
    """
    if s is None or str(s).strip() in ('', '*', 'all'):
        return None
    out = set()
    for part in str(s).split(','):
        part = part.strip()
        if '-' in part:
            lo, hi = part.split('-', 1)
            out.update(range(int(lo), int(hi) + 1))
        else:
            out.add(int(part))
    return sorted(out)


def add_list_data_args(parser):
    """Attach the standard list_data filter flags to *parser*.

    Shared by every CLI that needs to look up MAST data (roman_mast, roman_fits, …).
    Keeps flag names / help text in one place.
    """
    parser.add_argument('--program',         type=int, default=None,
                        help='APT program ID, e.g. 1062')
    parser.add_argument('--execution-plan',  dest='execution_plan',
                        type=_parse_plans, default=None, metavar='N[,N...]',
                        help='Execution plan number within the program; '
                             'several comma-separated (e.g. 3,5) select all of them')
    parser.add_argument('--pass',            dest='pass_', type=int, default=None,
                        metavar='PASS', help='Pass number within the execution plan')
    parser.add_argument('--segment',         type=int, default=None,
                        help='Segment number within the pass')
    parser.add_argument('--observation',     type=int, default=None,
                        help='Observation number within the segment')
    parser.add_argument('--visit',           type=int, default=None,
                        help='Visit number within the observation')
    parser.add_argument('--detector',        default=None,
                        help="Detector — 'WFI04', 'wfi04', or 4")
    parser.add_argument('--visit-id',        default=None,
                        help='Full 19-digit visit ID or wildcard, e.g. 01062010010010*')
    parser.add_argument('--exclude-visit-id', dest='exclude_visit_id', default=None,
                        metavar='PATTERNS',
                        help='Drop exposures whose visit ID matches any of these '
                             'comma-separated wildcards (client-side, after the MAST '
                             "query), e.g. '0105501001001003*'")
    parser.add_argument('--ma-table', dest='ma_table', default=None, metavar='GLOBS',
                        help="Keep only exposures whose MA table matches these comma-separated "
                             "globs, e.g. 'IM_*' (regular imaging); '!DEFOCUS*' drops defocused "
                             "ones (client-side, case-insensitive)")
    parser.add_argument('--exposure',        type=int, default=None,
                        help='Exposure number (last 4 digits of observation_id)')
    parser.add_argument('--optical-element', '--filter', dest='optical_element',
                        default=None,
                        help='Optical element, e.g. F062, F129, F184. '
                             '`--filter` is an alias.')
    parser.add_argument('--no-dark',         action='store_true',
                        help='Exclude DARK exposures (server-side filter on '
                             'optical_element). Ignored if --optical-element '
                             'is also set.')
    parser.add_argument('--exposure-type',   default=None,
                        help='Exposure type, e.g. WFI_IMAGE')
    parser.add_argument('--product-type',    default=None,
                        help="MAST product_type: 'l2' (raw per-SCA), "
                             "'p_visit_coadd' (mosaic tile), or 'any' (no "
                             "product_type filter, not even the one implied by --kinds)")
    parser.add_argument('--sca-only',        action='store_true',
                        help='Shortcut for --product-type l2 (raw per-SCA files only)')
    parser.add_argument('--data-level',      default='2',
                        help="Shortcut: 1=uncal, 2=cal, gw=guide-window, "
                             "none=all kinds (default 2). Use --kinds for "
                             "finer control (mosaic coadds, catalogs, ...).")
    parser.add_argument('--kinds',           default=None,
                        help="Product kinds (comma-separated) — overrides "
                             "--data-level if set. 'all' picks every kind. "
                             "See --list-kinds for the menu.")
    parser.add_argument('--list-kinds',      action='store_true',
                        help='Print the PRODUCT_KINDS registry and exit')
    parser.add_argument('--enumerate-products', action='store_true',
                        help='Hit MAST for the authoritative product list instead '
                             'of synthesizing filenames from fileSetName. Slow on '
                             'wide searches; usually unnecessary.')
    parser.add_argument('--quiet',           action='store_true',
                        help='Suppress the [roman_mast] progress diagnostics')
    parser.add_argument('--color',           choices=['auto', 'always', 'never'],
                        default='auto',
                        help='Terminal color: auto (default; on when stdout '
                             'is a TTY), always, never')
    parser.add_argument('--no-color',        dest='color', action='store_const',
                        const='never', help='Alias for --color never')
    parser.add_argument('--server',          default=None,
                        help="MAST server URL override, e.g. "
                             "'https://mastint.stsci.edu' for the I&T instance. "
                             "Temporary; also settable via roman_mast.MAST_SERVER.")
    parser.add_argument('--l2-dir',          dest='l2_dir', action='append',
                        default=None, metavar='PATH',
                        help='Read local L2 _cal.asdf files instead of MAST: '
                             'a folder (searched recursively), a '
                             'cal_files.txt list or one file; repeatable. '
                             "E.g. roman-l1-batch's <root>/<program>/l2. "
                             'The filters above still select among them; '
                             'no MAST login is needed.')
    parser.add_argument('--days',            type=float, default=None,
                        metavar='N',
                        help='Keep only exposures from the last N days (UTC). '
                             'Mutually exclusive with --start-date.')
    parser.add_argument('--start-date',      dest='start_date', default=None,
                        metavar='DATE',
                        help='Keep only exposures on or after DATE '
                             '(ISO-8601, e.g. 2025-01-15 or 2025-01-15T12:00:00 UTC). '
                             'Mutually exclusive with --days.')


def list_data_from_args(args, missions=None):
    """Build a DataResults from a parsed argparse Namespace (add_list_data_args).

    `missions`: a logged-in session to reuse (several queries, one login)."""
    if getattr(args, 'quiet', False):
        globals()['VERBOSE'] = False

    color = getattr(args, 'color', 'auto')
    if color == 'always':
        globals()['COLOR'] = True
    elif color == 'never':
        globals()['COLOR'] = False
    # 'auto' leaves COLOR = None → _use_color() checks the TTY.

    kinds = None
    if getattr(args, 'kinds', None):
        raw = str(args.kinds).strip()
        kinds = raw if raw.lower() in ('all', '*') else [
            k.strip() for k in raw.split(',') if k.strip()
        ]

    return list_data(
        program=args.program,
        execution_plan=args.execution_plan,
        pass_=args.pass_,
        segment=args.segment,
        observation=args.observation,
        visit=args.visit,
        detector=args.detector,
        visit_id=args.visit_id,
        exposure=args.exposure,
        optical_element=(args.optical_element
                         if args.optical_element
                         else ('!= DARK' if getattr(args, 'no_dark', False) else None)),
        exposure_type=args.exposure_type,
        product_type=args.product_type,
        sca_only=args.sca_only,
        data_level=_parse_data_level(args.data_level),
        kinds=kinds,
        server=getattr(args, 'server', None),
        enumerate_products=args.enumerate_products,
        days=getattr(args, 'days', None),
        start_date=getattr(args, 'start_date', None),
        l2_dir=getattr(args, 'l2_dir', None),
        exclude_visit_id=getattr(args, 'exclude_visit_id', None),
        ma_table=getattr(args, 'ma_table', None),
        missions=missions,
    )


def print_kinds():
    """Dump the PRODUCT_KINDS registry — used by `--list-kinds`."""
    print("Roman product kinds — pass one or more to --kinds (comma-separated):")
    print()
    print(f"  {'name':<10} {'product_type':<15} {'file suffix':<20} description")
    print("  " + "-" * 76)
    for name, spec in PRODUCT_KINDS.items():
        suffix = f"{spec['suffix']}{spec['ext']}"
        print(f"  {name:<10} {spec['product_type']:<15} {suffix:<20} "
              f"{spec['description']}")
    print()
    print("  Notes:")
    print("    * kinds are family-aware — 'cal' only lists per-SCA rows, "
          "'coadd' only mosaic rows.")
    print("    * combine with --product-type to also restrict which rows MAST "
          "returns server-side.")


def _parse_data_level(s):
    if s is None:
        return 2
    s = str(s).strip().lower()
    if s in ('none', 'all', ''):
        return None
    if s == 'gw':
        return 'gw'
    return int(s)


def print_top(exposures):
    """One line per (program, execution plan, pass): which passes were run."""
    groups = {}
    for e in exposures:
        groups.setdefault((e.program or 0, e.execution_plan or 0,
                           e.pass_ or 0), []).append(e)
    if not groups:
        print('No exposures found.')
        return
    rows = []
    for (prog, plan, pas), exps in sorted(groups.items()):
        times = sorted(str(e.exposure_start_time)[:16] for e in exps
                       if e.exposure_start_time)
        filt = ','.join(sorted({e.optical_element for e in exps
                                if e.optical_element}))
        title = next((e.program_title for e in exps if e.program_title), '') or ''
        rows.append((f'{prog:05d}', f'{plan:02d}', f'{pas:03d}',
                     str(len({e.visit_id for e in exps})), str(len(exps)),
                     filt, times[0] if times else '', times[-1] if times else '',
                     _truncate(title, 40)))
    hdr = ('Prog', 'Plan', 'Pass', 'Visits', 'Exps', 'Filters', 'First', 'Last',
           'Title')
    w = [max(len(h), *(len(r[i]) for r in rows)) for i, h in enumerate(hdr)]
    fmt = '  '.join(f'{{:<{x}}}' for x in w)
    print(fmt.format(*hdr))
    for r in rows:
        print(fmt.format(*r))
    progs = sorted({r[0] for r in rows})
    print(f'\n{len(progs)} program(s), {len(rows)} pass(es), '
          f'{len(exposures)} exposures: {", ".join(progs)}')


def _export_csv(res: DataResults, path: str, *, pitch_roll: bool = False) -> None:
    """Write one row per exposure to a CSV file."""
    import csv
    fields = [
        'visit_id', 'exposure', 'program', 'execution_plan', 'pass_',
        'segment', 'observation', 'visit', 'optical_element',
        'exposure_start_time', 'exposure_end_time', 'exposure_time',
        'ra', 'dec', 'ra_v1', 'dec_v1', 'pa_v3',
        'n_scas', 'pi', 'program_title', 'ma_table_name', 'filenames',
    ]
    if pitch_roll:
        fields = fields[:-1] + ['pitch', 'roll', 'yaw'] + [fields[-1]]
    with open(path, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for exp in res.exposures:
            row = {f: getattr(exp, f, None) for f in fields}
            row['n_scas'] = exp.n_scas
            row['filenames'] = ' '.join(exp.filenames)
            w.writerow(row)
    _log(f"wrote {res.n_exposures} exposure(s) to {path}")


@roman_cmdlog.logged('roman-mast')
def _cli():
    import argparse

    p = argparse.ArgumentParser(
        description="List available Roman WFI data on MAST.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""\
Examples:
  # Pass 1 of program 1062 (visit_id wildcard: PPPPPCCAAASSSOOOVVV)
  roman-mast --visit-id '01062010010010*'

  # Every F158 exposure of observation 5 (both passes)
  roman-mast --program 1062 --observation 5 --filter F158

  # One detector. MAST ignores --visit-id when --detector is set, so use the
  # separate fields (at most 4 filters per search; MAST rejects more)
  roman-mast --program 1062 --pass 1 --observation 5 --detector WFI04

  # Last two days, no darks, saved as CSV
  roman-mast --days 2 --no-dark --csv recent.csv

  # Level-1 (uncal) files
  roman-mast --visit-id 0106201001001005001 --data-level 1

  # Every product kind for one visit (cal / uncal / cat / wcs / segm / ...)
  roman-mast --visit-id 0106201001001005001 --data-level none

Listing is the default (there is no --list flag). Docs:
docs/reference/data-access.md.
""",
    )
    add_list_data_args(p)
    p.add_argument('--max-rows',        type=int, default=100,
                   help='Max exposures/filenames to print (default 100)')
    p.add_argument('--csv',             metavar='PATH',
                   help='Export results to CSV (one row per exposure)')
    p.add_argument('--show-files',      action='store_true',
                   help='Also print the flat filename list after the '
                        'per-exposure summary')
    p.add_argument('--no-proposal',     dest='show_proposal',
                   action='store_false', default=True,
                   help='Suppress the PI and Program Title columns.')
    p.add_argument('--pi-width',        type=int, default=22,
                   help='Max width of the PI column (default 22).')
    p.add_argument('--title-width',     type=int, default=40,
                   help='Max width of the Program Title column (default 40).')
    p.add_argument('--top',             action='store_true',
                   help='Print only one line per program / execution plan / '
                        'pass (exposure count, filters, first and last start '
                        'time, title) instead of the exposure list. '
                        'Example: roman-mast --days 2 --top')
    p.add_argument('--pitch-roll',      action='store_true',
                   help='Compute sun-relative pitch, off-normal roll and yaw for '
                        'each exposure (roman_attitude; the Sun from JPL Horizons, '
                        'else astropy offline). $ROMAN_ATTITUDE_BACKEND=opup uses '
                        'roman-opup-tools instead, if installed')

    args = p.parse_args()

    if args.list_kinds:
        print_kinds()
        return

    res = list_data_from_args(args)

    # Sort by exposure start time (ascending)
    res.exposures.sort(key=lambda e: e.exposure_start_time or '')

    if getattr(args, 'top', False):
        print_top(res.exposures)
        if args.csv:
            _export_csv(res, args.csv)
        return

    if getattr(args, 'pitch_roll', False):
        for exp in res.exposures:
            compute_pitch_roll(exp)

    print_summary(res, max_rows=args.max_rows, show_files=args.show_files,
                  show_proposal=args.show_proposal,
                  pi_width=args.pi_width,
                  title_width=args.title_width)

    if args.csv:
        _export_csv(res, args.csv, pitch_roll=getattr(args, 'pitch_roll', False))


main = _cli


if __name__ == '__main__':
    warnings.filterwarnings('ignore')
    _cli()
