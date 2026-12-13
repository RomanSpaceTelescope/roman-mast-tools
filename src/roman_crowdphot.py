"""CrowdPhot.jl crowded-field PSF photometry for roman-phot (``--crowdphot``).

CrowdPhot.jl (https://github.com/crowdphot/CrowdPhot.jl, Julia) fits every
star of an SCA at once against the CRDS ePSF, re-detecting in the residual
over several passes. roman-phot's own pipeline (segmentation, deblending,
aperture + ePSF fits per source) loses stars in globular-cluster cores and
galactic-plane fields, so with ``--crowdphot auto`` each SCA is first checked
for crowding (star-peak density, galactic latitude) and crowded ones are
photometered by CrowdPhot instead; ``--crowdphot on`` sends every SCA there.

Python and Julia talk through a job folder (raw arrays + job.toml in,
catalog.csv + run.toml out), one ``julia`` process per SCA running this
package's driver script (``roman_crowdphot_jl/run_crowdphot.jl``) in a Julia
project that has CrowdPhot. CrowdPhot is an optional dependency, not part of
this repository: ``pip install "roman-mast-tools[crowd]"`` adds ``juliapkg``,
and ``roman-crowdphot-install`` installs Julia (if needed) and the pinned
CrowdPhot (``roman_crowdphot_jl/juliapkg.json``) into the Python
environment's own Julia project. ``$ROMAN_CROWDPHOT_PROJECT`` (+
``$ROMAN_JULIA``) points at a Julia project of your own instead. Without
either, everything but ``--crowdphot auto|on`` works. Reference files
(ePSF, pixel area map) come from CRDS over its JSON-RPC interface, so the
``crds`` Python package is not needed; they are cached under ``$CRDS_PATH``
(default ``~/crds_cache``) in the same layout as the crds client.

Install: docs/reference/crowdphot.md.
"""

import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
import urllib.request
from pathlib import Path
from contextlib import contextmanager

import numpy as np

import roman_crowdphot_jl

RUNNER = roman_crowdphot_jl.RUNNER          # driver script, shipped with the package
INSTALL_HINT = ('CrowdPhot is optional: pip install "roman-mast-tools[crowd]", then '
                'roman-crowdphot-install (installs Julia if needed and CrowdPhot); or set '
                'ROMAN_CROWDPHOT_PROJECT to a Julia project that has CrowdPhot. '
                'See docs/reference/crowdphot.md')
CRDS_SERVER_DEFAULT = 'https://roman-crds.stsci.edu'
CRDS_PATH_DEFAULT = os.path.join('~', 'crds_cache')
PIXEL_SCALE_ARCSEC = 0.11

# Pixels with these DQ bits are left out of detection and the fit (zero
# weight) and of the crowding check: CrowdPhot's Roman default (DO_NOT_USE,
# NO_LIN_CORR) plus DEAD, HOT and WARM. With the default alone 38 % of the
# CrowdPhot sources on 1043 WFI01 F062 sat on HOT pixels. JUMP_DET stays in:
# it flags the cores of real bright stars.
BAD_DQ_BITS = 1 | 1048576 | 1024 | 2048 | 4096
CHECK_DQ_BITS = BAD_DQ_BITS

# Crowding check (crowding_metrics / is_crowded): stars per arcmin^2 in a box
# above which the box is crowded, the share of crowded boxes that makes the
# SCA crowded, and |b| below which every SCA counts as crowded (0 = off).
DENSITY_BOX = 256
DEFAULT_OPTS = dict(
    crowd_density=1500.0,
    crowd_min_frac=0.2,
    crowd_max_glat=0.0,
    fit_type='simultaneous',
    fit_rad=5.0,
    detect_sigma=5.0,
    kernel_rad=10,
    bkg_box_size=25,
    max_iter=3,
    timeout=3600.0,
    epsf=True,         # estimate the SCA's ePSF from its own stars (roman_crowd_epsf)
    epsf_cycles=2,     # neighbour-subtracted rebuild cycles
    epsf_stars=300,    # stars per rebuild cycle
    keep=None,
    flags=None,        # quality_flags thresholds (None = FLAG_DEFAULTS)
)

# Fitter keywords from the CrowdPhot Roman example (examples/roman/single-image).
_FIT_DEFAULTS = dict(blend_threshold=0.25, blend_threshold_initial=0.5, blend_passes=2,
                     min_iter=1, few_sources=100, max_step=1.0)


# ---------------------------------------------------------------------------
# Julia
# ---------------------------------------------------------------------------

def _juliapkg():
    """The juliapkg module, or None when the [crowd] extra is not installed."""
    try:
        import juliapkg
    except ImportError:
        return None
    return juliapkg


def _juliapkg_ready(jp):
    """True when juliapkg has already resolved (installed) the dependencies,
    so asking it for julia / the project does not start an install."""
    try:
        from juliapkg import deps
        return bool(deps.can_skip_resolve())
    except Exception:
        return False


def find_julia():
    """Path of the first working julia launcher: $ROMAN_JULIA, juliapkg's
    (after roman-crowdphot-install), juliaup's, then PATH.

    A candidate must run `--version` successfully: a stale juliaup backup
    (old/julia) exists and is executable but exits with a config-file error.
    """
    jp_exe = None
    if not os.environ.get('ROMAN_CROWDPHOT_PROJECT'):
        jp = _juliapkg()
        if jp is not None and _juliapkg_ready(jp):
            try:
                jp_exe = jp.executable()
            except Exception:
                jp_exe = None
    cands = (os.environ.get('ROMAN_JULIA'), jp_exe, os.path.expanduser('~/.juliaup/bin/julia'),
             shutil.which('julia'))
    for cand in cands:
        if not (cand and os.path.isfile(cand) and os.access(cand, os.X_OK)):
            continue
        try:
            ok = subprocess.run([cand, '--version'], capture_output=True, timeout=60).returncode == 0
        except (OSError, subprocess.SubprocessError):
            ok = False
        if ok:
            return cand
    return None


def project_dir():
    """The Julia project CrowdPhot runs in: $ROMAN_CROWDPHOT_PROJECT, else
    juliapkg's project for this Python environment, else None."""
    env = os.environ.get('ROMAN_CROWDPHOT_PROJECT')
    if env:
        return Path(env)
    jp = _juliapkg()
    if jp is not None and _juliapkg_ready(jp):
        try:
            return Path(jp.project())
        except Exception:
            return None
    return None


def julia_cmd(script, *args):
    """[julia, --project=..., script, args...] for one CrowdPhot run, or
    RuntimeError with the install hint."""
    julia, proj = find_julia(), project_dir()
    if julia is None or proj is None:
        raise RuntimeError(f'CrowdPhot is not installed. {INSTALL_HINT}')
    return [julia, f'--project={proj}', '--startup-file=no', str(script), *map(str, args)]


def check_install(quiet=False):
    """Raise RuntimeError with the install hint unless Julia + CrowdPhot load.

    On success the launcher and project go into $ROMAN_JULIA and
    $ROMAN_CROWDPHOT_PROJECT, so worker processes use the same ones without
    asking juliapkg again."""
    julia, proj = find_julia(), project_dir()
    if proj is None:
        jp = _juliapkg()
        why = ('juliapkg is not installed' if jp is None
               else 'CrowdPhot has not been installed yet')
        raise RuntimeError(f'--crowdphot: {why}. {INSTALL_HINT}')
    if julia is None:
        raise RuntimeError(f'--crowdphot: no julia found ($ROMAN_JULIA, juliapkg, juliaup, '
                           f'PATH). {INSTALL_HINT}')
    proc = subprocess.run([julia, f'--project={proj}', '--startup-file=no', '-e',
                           'using CrowdPhot; print(pkgversion(CrowdPhot))'],
                          capture_output=True, text=True)
    if proc.returncode != 0:
        tail = '\n'.join(proc.stderr.strip().splitlines()[-5:])
        raise RuntimeError(f'--crowdphot: CrowdPhot does not load in {proj}: '
                           f'{tail}\n{INSTALL_HINT}')
    os.environ['ROMAN_JULIA'] = julia
    os.environ['ROMAN_CROWDPHOT_PROJECT'] = str(proj)
    if not quiet:
        print(f'[crowdphot] {julia}, CrowdPhot {proc.stdout.strip()} ({proj})', file=sys.stderr)
    return julia


# ---------------------------------------------------------------------------
# CRDS (JSON-RPC, no crds package)
# ---------------------------------------------------------------------------

_CONTEXT = {}


def _crds_rpc(method, *params):
    url = os.environ.get('CRDS_SERVER_URL', CRDS_SERVER_DEFAULT).rstrip('/') + '/json/'
    body = json.dumps({'jsonrpc': '1.0', 'method': method, 'params': list(params),
                       'id': 1}).encode()
    req = urllib.request.Request(url, data=body, headers={'Content-Type': 'application/json'})
    with urllib.request.urlopen(req, timeout=120) as resp:
        out = json.load(resp)
    if out.get('error'):
        raise RuntimeError(f'CRDS {method}: {out["error"].get("message")}')
    return out['result']


def crds_context():
    """Operational CRDS context ($CRDS_CONTEXT overrides), resolved once."""
    if 'roman' not in _CONTEXT:
        _CONTEXT['roman'] = (os.environ.get('CRDS_CONTEXT')
                             or _crds_rpc('get_default_context', 'roman', 'operational'))
    return _CONTEXT['roman']


def crds_references(detector, filter_name, start_time, reftypes=('epsf', 'area'), context=None):
    """{reftype: local path} for one SCA, downloading into $CRDS_PATH if needed.
    context: a CRDS context (e.g. 'roman_0067.pmap'); default crds_context().

    Downloads go to a temporary name and are renamed into place, so parallel
    workers fetching the same ~180 MB ePSF don't read a half-written file.
    """
    header = {'ROMAN.META.INSTRUMENT.NAME': 'WFI',
              'ROMAN.META.INSTRUMENT.DETECTOR': str(detector).upper(),
              'ROMAN.META.INSTRUMENT.OPTICAL_ELEMENT': str(filter_name).upper(),
              'ROMAN.META.EXPOSURE.START_TIME': str(start_time).replace('T', ' ')}
    best = _crds_rpc('get_best_references', context or crds_context(), header, list(reftypes))
    paths = {}
    for rt in reftypes:
        name = best.get(rt)
        if not name or str(name).upper().startswith('NOT FOUND'):
            raise RuntimeError(f'CRDS has no {rt} reference for {header}: {name}')
        path = crds_file(name)
        paths[rt] = str(path)
    return paths


def crds_file(name):
    """Local path of the CRDS reference file `name` in $CRDS_PATH,
    downloaded once (temporary name, then renamed into place, so parallel
    workers fetching the same file don't read a half-written one)."""
    root = Path(os.path.expanduser(os.environ.get('CRDS_PATH') or CRDS_PATH_DEFAULT))
    refdir = root / 'references' / 'roman' / 'wfi'
    refdir.mkdir(parents=True, exist_ok=True)
    server = os.environ.get('CRDS_SERVER_URL', CRDS_SERVER_DEFAULT).rstrip('/')
    path = refdir / name
    if not path.exists():
        tmp = refdir / f'.{name}.{os.getpid()}.part'
        url = f'{server}/unchecked_get/references/roman/{name}'
        for attempt in range(3):
            try:
                with urllib.request.urlopen(url, timeout=600) as resp, open(tmp, 'wb') as f:
                    shutil.copyfileobj(resp, f, 1 << 20)
                os.replace(tmp, path)
                break
            except OSError:
                if attempt == 2:
                    raise
                time.sleep(5 * (attempt + 1))
    return str(path)


# ---------------------------------------------------------------------------
# Crowding check
# ---------------------------------------------------------------------------

def _block_median(a, box):
    ny, nx = a.shape
    my, mx = ny // box, nx // box
    b = a[:my * box, :mx * box].reshape(my, box, mx, box).transpose(0, 2, 1, 3)
    return np.nanmedian(b.reshape(my, mx, -1), axis=2)


def galactic_latitude(wcs_hdr, shape):
    """|b| (deg) of the SCA centre from its SIP header, NaN without one."""
    if wcs_hdr is None:
        return float('nan')
    try:
        import warnings
        from astropy.wcs import WCS
        from astropy.coordinates import SkyCoord
        import astropy.units as u
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            ra, dec = WCS(wcs_hdr).all_pix2world([[shape[1] / 2, shape[0] / 2]], 0)[0]
        return float(abs(SkyCoord(ra * u.deg, dec * u.deg).galactic.b.deg))
    except Exception:
        return float('nan')


def crowding_metrics(data, dq=None, wcs_hdr=None, box=DENSITY_BOX, nsigma=5.0):
    """Cheap crowding measure on one SCA (DN/s or MJy/sr, any units).

    Removes a 64 px block-median background, smooths with a 1 px Gaussian and
    counts local maxima above `nsigma` x the clipped noise of the smoothed
    image. Returns dict(density_median, density_p90, density_max: stars per
    arcmin^2 over `box` px boxes; density_boxes: the per-box map; n_peaks;
    glat: |b| of the SCA centre). Takes ~2 s on a 4088^2 SCA.
    """
    from scipy import ndimage as ndi
    img = np.array(data, dtype=np.float32)
    bad = ~np.isfinite(img)
    if dq is not None:
        bad |= (np.asarray(dq).astype(np.int64) & CHECK_DQ_BITS) != 0
    img[bad] = np.nan
    bkg = _block_median(img, 64)
    bkg = np.where(np.isfinite(bkg), bkg, np.nanmedian(bkg))
    ny, nx = img.shape
    zoom = ndi.zoom(bkg, (ny / bkg.shape[0], nx / bkg.shape[1]), order=1)
    full = np.full(img.shape, np.nan, np.float32)
    full[:zoom.shape[0], :zoom.shape[1]] = zoom[:ny, :nx]
    full = np.where(np.isfinite(full), full, np.nanmedian(bkg))
    resid = np.where(bad, 0.0, img - full).astype(np.float32)
    del img, full
    sm = ndi.gaussian_filter(resid, 1.0)
    vals = sm[~bad]
    med = np.median(vals)
    sig = 1.4826 * np.median(np.abs(vals - med))
    for _ in range(3):                          # clip the stars out of the noise
        keep = np.abs(vals - med) < 3 * sig
        med = np.median(vals[keep])
        sig = 1.4826 * np.median(np.abs(vals[keep] - med))
    peak = (sm == ndi.maximum_filter(sm, size=3)) & (sm > med + nsigma * sig) & ~bad
    yy, xx = np.nonzero(peak)
    my, mx = max(ny // box, 1), max(nx // box, 1)
    counts = np.zeros((my, mx))
    np.add.at(counts, (np.minimum(yy // box, my - 1), np.minimum(xx // box, mx - 1)), 1)
    good_frac = 1.0 - _block_mean(bad.astype(np.float32), box)[:my, :mx]
    area = (box * PIXEL_SCALE_ARCSEC / 60.0) ** 2 * np.maximum(good_frac, 1e-3)
    dens = np.where(good_frac > 0.5, counts / area, np.nan)
    fin = dens[np.isfinite(dens)]
    return dict(
        density_median=float(np.median(fin)) if fin.size else float('nan'),
        density_p90=float(np.percentile(fin, 90)) if fin.size else float('nan'),
        density_max=float(fin.max()) if fin.size else float('nan'),
        density_boxes=dens, n_peaks=int(len(yy)),
        glat=galactic_latitude(wcs_hdr, data.shape))


def _block_mean(a, box):
    ny, nx = a.shape
    my, mx = max(ny // box, 1), max(nx // box, 1)
    return a[:my * box, :mx * box].reshape(my, box, mx, box).mean(axis=(1, 3))


def is_crowded(metrics, opts=None):
    """(crowded, reason): dense boxes cover crowd_min_frac of the SCA, or |b| is small."""
    o = {**DEFAULT_OPTS, **(opts or {})}
    dens = metrics['density_boxes']
    fin = dens[np.isfinite(dens)]
    frac = float(np.mean(fin >= o['crowd_density'])) if fin.size else 0.0
    metrics['crowd_box_frac'] = frac
    if o['crowd_max_glat'] > 0 and metrics['glat'] == metrics['glat'] \
            and metrics['glat'] < o['crowd_max_glat']:
        return True, f"|b| = {metrics['glat']:.2f} < {o['crowd_max_glat']:g} deg"
    if frac >= o['crowd_min_frac']:
        return True, (f'{frac:.0%} of {DENSITY_BOX} px boxes >= {o["crowd_density"]:g} '
                      f'stars/arcmin2 (max {metrics["density_max"]:.0f})')
    return False, (f'{frac:.0%} of boxes >= {o["crowd_density"]:g} stars/arcmin2 '
                   f'(p90 {metrics["density_p90"]:.0f}, max {metrics["density_max"]:.0f})')


# ---------------------------------------------------------------------------
# Run one SCA
# ---------------------------------------------------------------------------

def _write_job(jobdir, data, err, dq, refs, opts, write_residual):
    ny, nx = data.shape
    np.ascontiguousarray(data, dtype=np.float32).tofile(jobdir / 'data.f32')
    if err is None:
        raise ValueError('CrowdPhot needs the L2 err array (inverse-variance weights)')
    np.ascontiguousarray(err, dtype=np.float32).tofile(jobdir / 'err.f32')
    bad = np.zeros(data.shape, np.uint8) if dq is None else \
        ((np.asarray(dq).astype(np.int64) & BAD_DQ_BITS) != 0).astype(np.uint8)
    bad.tofile(jobdir / 'bad.u8')
    job = dict(ny=ny, nx=nx, epsf=refs['epsf'], area=refs.get('area', ''),
               fit_type=opts['fit_type'], fit_rad=float(opts['fit_rad']),
               detect_sigma=float(opts['detect_sigma']), kernel_rad=int(opts['kernel_rad']),
               bkg_box_size=int(opts['bkg_box_size']), max_iter=int(opts['max_iter']),
               write_residual=bool(write_residual), epsf_seed=bool(opts.get('epsf', False)),
               **_FIT_DEFAULTS)
    with open(jobdir / 'job.toml', 'w') as f:
        for k, v in job.items():
            f.write(f'{k} = {json.dumps(v)}\n')   # JSON scalars are valid TOML here


def _read_run_toml(path):
    out = {}
    for line in Path(path).read_text().splitlines():
        if '=' in line:
            k, v = (s.strip() for s in line.split('=', 1))
            try:
                out[k] = json.loads(v.lower() if v in ('nan', 'NaN') else v)
            except ValueError:
                out[k] = float('nan') if v.lower() == 'nan' else v.strip('"')
    return out


_LAUNCHER_ERRORS = ('failed to load a configuration file', 'juliaupself.json')


def _run_julia(cmd, timeout, tries=4, wait=20.0):
    """subprocess.run for the Julia runner, retried when the juliaup launcher itself
    fails ('failed to load a configuration file': juliaup was being updated or
    switched while many tasks started julia; 1816 of 1825 CrowdPhot failures in
    program 1008 on 2026-10-24). A real CrowdPhot error is returned as is."""
    for i in range(tries):
        proc = _run_measured(cmd, timeout)
        if proc.returncode == 0 or i == tries - 1 or \
                not any(s in (proc.stderr or '') for s in _LAUNCHER_ERRORS):
            return proc
        time.sleep(wait * (i + 1))
    return proc


def _run_measured(cmd, timeout):
    """subprocess.run(capture_output, text) that also records the child's peak RSS
    (os.wait4 rusage) as proc.peak_rss_mb: the Julia process is not in
    the worker's own ru_maxrss, and RUSAGE_CHILDREN is a max over every child."""
    import tempfile as _tf
    with _tf.TemporaryFile('w+') as fo, _tf.TemporaryFile('w+') as fe:
        p = subprocess.Popen(cmd, stdout=fo, stderr=fe, text=True)
        t_end = time.monotonic() + timeout if timeout else None
        while True:
            pid, status, ru = os.wait4(p.pid, os.WNOHANG)
            if pid:
                break
            if t_end and time.monotonic() > t_end:
                p.kill()
                os.wait4(p.pid, 0)
                raise subprocess.TimeoutExpired(cmd, timeout)
            time.sleep(0.5)
        p.returncode = os.waitstatus_to_exitcode(status)
        fo.seek(0), fe.seek(0)
        proc = subprocess.CompletedProcess(cmd, p.returncode, fo.read(), fe.read())
    # ru_maxrss is in KB on Linux but in bytes on macOS
    proc.peak_rss_mb = ru.ru_maxrss / (1024.0 ** 2 if sys.platform == 'darwin' else 1024.0)
    return proc


@contextmanager
def heavy_slot(quiet=True, tag=''):
    """Node-wide limit on concurrent CrowdPhot SCAs (CrowdPhot + ePSF rebuild).

    roman-phot sizes its pool for ordinary SCAs (--mem-per-worker); a crowded
    SCA takes several times that, and 18 of them at once OOM-killed program
    1008 (array 42795). The parent sets ROMAN_CROWD_SLOT_DIR + ROMAN_CROWD_SLOTS
    before spawning workers; each slot is an flock on one file there (released
    by the kernel if the worker dies). Yields the wait in s; no-op when unset."""
    d, n = os.environ.get('ROMAN_CROWD_SLOT_DIR'), int(os.environ.get('ROMAN_CROWD_SLOTS') or 0)
    if not d or n <= 0:
        yield 0.0
        return
    import fcntl
    os.makedirs(d, exist_ok=True)
    t0, fh, said = time.time(), None, False
    while fh is None:
        for k in range(n):
            f = open(os.path.join(d, f'slot_{k:02d}.lock'), 'w')
            try:
                fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
                fh = f
                break
            except OSError:
                f.close()
        if fh is None:
            if not quiet and not said:
                print(f'[crowdphot] {tag}: waiting for one of {n} CrowdPhot slots',
                      file=sys.stderr)
                said = True
            time.sleep(2.0)
    try:
        yield time.time() - t0
    finally:
        fcntl.flock(fh, fcntl.LOCK_UN)
        fh.close()


def _error_summary(proc, n_tail=12):
    """First `ERROR:`/exception line plus the last lines of the Julia output (the
    last 15 lines alone were all stack frames, without the exception message)."""
    lines = (proc.stderr or proc.stdout or '').strip().splitlines()
    head = [l for l in lines if l.startswith(('ERROR:', 'Error:')) or 'Exception' in l][:3]
    return '\n'.join(head + (['...'] if head else []) + lines[-n_tail:])


def run_sca(data, err, dq, *, detector, filter_name, start_time, photmjsr, pixel_area,
            opts=None, quiet=False, sca_tag=''):
    """CrowdPhot on one SCA. `data`/`err` in L2 units (DN/s), `dq` the L2 DQ.

    Returns (point_table, info): an astropy Table in roman-phot's point-source
    layout (x, y 0-based; flux_psf / flux_corrected in the MJy/sr image units
    roman-phot uses, mag_ab from the L2 photometric calibration) with
    CrowdPhot's fit and morphology columns as cp_*, the quality flags
    cp_chisq_rel / cp_flag (quality_flags, thresholds from opts['flags']),
    and a dict of counts and timings ('flag_counts': rows per cp_flag). With
    opts['keep'] (a folder) the job folder, residual included, is kept there.
    """
    from astropy.table import Table
    o = {**DEFAULT_OPTS, **(opts or {})}
    julia_cmd(RUNNER)          # RuntimeError with the install hint, before any work
    t0 = time.time()
    refs = crds_references(detector, filter_name, start_time)
    t_crds = time.time() - t0
    keep = o.get('keep')
    if keep:
        jobdir = Path(keep) / f'crowdphot_{sca_tag or detector}'
        jobdir.mkdir(parents=True, exist_ok=True)
    else:
        jobdir = Path(tempfile.mkdtemp(prefix='crowdphot_'))
    try:
        _write_job(jobdir, data, err, dq, refs, o, write_residual=bool(keep))
        cmd = julia_cmd(RUNNER, jobdir)
        if not quiet:
            print(f'[crowdphot] {sca_tag} {detector} {filter_name}: julia CrowdPhot '
                  f'({o["fit_type"]}), ePSF {Path(refs["epsf"]).name}', file=sys.stderr)
        proc = _run_julia(cmd, o['timeout'])
        if proc.returncode != 0:
            raise RuntimeError(f'CrowdPhot failed (exit {proc.returncode}):\n'
                               f'{_error_summary(proc)}')
        run = _read_run_toml(jobdir / 'run.toml')
        run['julia_peak_rss_mb'] = round(getattr(proc, 'peak_rss_mb', float('nan')), 1)
        cat = Table.read(jobdir / 'catalog.csv', format='ascii.csv')
        seed_path = jobdir / 'epsf_seed.f32'
        if seed_path.exists():
            run['epsf_seed'] = (
                np.fromfile(seed_path, np.float32).reshape(
                    int(run['epsf_seed_ny']), int(run['epsf_seed_nx'])).astype(float),
                int(run['epsf_seed_oversampling']))
    finally:
        if not keep:
            shutil.rmtree(jobdir, ignore_errors=True)
    run.update(t_crds=t_crds, t_wall=time.time() - t0, epsf_ref=Path(refs['epsf']).name,
               area_ref=Path(refs['area']).name if refs.get('area') else '')
    pts = to_point_table(cat, photmjsr, pixel_area)
    if len(pts):
        run['flag_counts'] = quality_flags(pts, o.get('flags'))
    return pts, run


def refit_sca(data, err, dq, psf_arr, oversampling, *, detector, filter_name, start_time,
              photmjsr, pixel_area, opts=None, quiet=False, sca_tag=''):
    """CrowdPhot on one SCA again, with `psf_arr` (the SCA's own ePSF, roman_epsf layout:
    sum / oversampling**2 = 1) instead of the CRDS ePSF; same fit settings, bad-pixel
    mask and area map as run_sca. For SCAs whose PSF differs from the CRDS model
    (1055 EP2 was out of focus: F213 SCA 14 EE80 4.07 px; EP1-EP2 scatter 0.07 ->
    0.02 mag, the commissioning notes).

    Returns (point_table, run) like run_sca.
    """
    o = {**DEFAULT_OPTS, **(opts or {})}
    refs = crds_references(detector, filter_name, start_time)
    bad = np.zeros(data.shape, np.uint8) if dq is None else \
        ((np.asarray(dq).astype(np.int64) & BAD_DQ_BITS) != 0).astype(np.uint8)
    fit = dict(fit_type=o['fit_type'], fit_rad=float(o['fit_rad']),
               detect_sigma=float(o['detect_sigma']), kernel_rad=int(o['kernel_rad']),
               bkg_box_size=int(o['bkg_box_size']), max_iter=int(o['max_iter']), **_FIT_DEFAULTS)
    stamp = np.asarray(psf_arr, float)
    stamp = stamp / stamp.sum() * int(oversampling) ** 2
    keep = o.get('keep')
    jobdir = (Path(keep) / f'crowdphot_refit_{sca_tag or detector}') if keep else None
    if not quiet:
        print(f'[crowdphot] {sca_tag} {detector} {filter_name}: refit with the SCA\'s own ePSF',
              file=sys.stderr)
    t0 = time.time()
    cat, run = run_psf_job(data, err, bad, stamp, int(oversampling), area=refs.get('area', ''),
                           fit=fit, jobdir=jobdir, write_residual=bool(keep),
                           timeout=float(o['timeout']))
    # run_psf_job returns 0-based x, y; to_point_table expects CrowdPhot's 1-based ones
    cat['x'] = np.asarray(cat['x'], float) + 1.0
    cat['y'] = np.asarray(cat['y'], float) + 1.0
    run.update(t_wall=time.time() - t0, epsf_ref='own ePSF (refit)',
               area_ref=Path(refs['area']).name if refs.get('area') else '')
    pts = to_point_table(cat, photmjsr, pixel_area)
    if len(pts):
        run['flag_counts'] = quality_flags(pts, o.get('flags'))
    return pts, run


def run_psf_job(data, err, bad, psf_stamp, oversampling, *, sources=None, area='',
                fit=None, jobdir=None, write_residual=False, timeout=7200.0):
    """CrowdPhot with a given PSF stamp (pixel-integrated, `oversampling` samples per
    image pixel) instead of the CRDS ePSF, optionally starting from `sources`
    (x, y 0-based, flux). `fit` = fitter keywords (FIT_KEYS in the runner, plus
    fit_type, fit_rad); `fit=dict(max_step=0, detect_sigma=1e9, prune=False,
    max_iter=1)` with `sources` is forced photometry at fixed positions.

    Returns (catalog Table with x, y 0-based, run dict). `jobdir` keeps the job
    folder (residual included when `write_residual`).
    """
    from astropy.table import Table
    julia_cmd(RUNNER)          # RuntimeError with the install hint, before any work
    t0 = time.time()
    tmp = jobdir is None
    jobdir = Path(tempfile.mkdtemp(prefix='crowdphot_') if tmp else jobdir)
    jobdir.mkdir(parents=True, exist_ok=True)
    try:
        ny, nx = data.shape
        np.ascontiguousarray(data, dtype=np.float32).tofile(jobdir / 'data.f32')
        np.ascontiguousarray(err, dtype=np.float32).tofile(jobdir / 'err.f32')
        np.ascontiguousarray(bad, dtype=np.uint8).tofile(jobdir / 'bad.u8')
        stamp = np.ascontiguousarray(psf_stamp, dtype=np.float32)
        stamp.tofile(jobdir / 'psf.f32')
        job = dict(ny=ny, nx=nx, area=area or '', psf_file='psf.f32', psf_ny=stamp.shape[0],
                   psf_nx=stamp.shape[1], psf_oversampling=int(oversampling),
                   write_residual=bool(write_residual), **(fit or {}))
        if sources is not None:
            with open(jobdir / 'sources.csv', 'w') as f:
                f.write('y,x,flux\n')
                for x, y, fl in zip(sources['x'], sources['y'], sources['flux']):
                    f.write(f'{y + 1:.6f},{x + 1:.6f},{fl:.6g}\n')
            job['sources_file'] = 'sources.csv'
        with open(jobdir / 'job.toml', 'w') as f:
            for k, v in job.items():
                f.write(f'{k} = {json.dumps(v)}\n')
        proc = subprocess.run(julia_cmd(RUNNER, jobdir),
                              capture_output=True, text=True, timeout=timeout)
        if proc.returncode != 0:
            tail = '\n'.join((proc.stderr or proc.stdout).strip().splitlines()[-15:])
            raise RuntimeError(f'CrowdPhot failed (exit {proc.returncode}):\n{tail}')
        run = _read_run_toml(jobdir / 'run.toml')
        cat = Table.read(jobdir / 'catalog.csv', format='ascii.csv')
    finally:
        if tmp:
            shutil.rmtree(jobdir, ignore_errors=True)
    if len(cat) and 'x' in cat.colnames:
        cat['x'] = np.asarray(cat['x'], float) - 1.0
        cat['y'] = np.asarray(cat['y'], float) - 1.0
    run['t_wall'] = time.time() - t0
    return cat, run


# ---------------------------------------------------------------------------
# Per-detection quality flags (issue #212)
# ---------------------------------------------------------------------------

# CrowdPhot fits every peak it finds; many rows are poor fits (blends, PSF
# mismatch, peaks on bright stars' spikes and halos, noise). cp_flag = the
# first failing test, in this order ('' = passes all). Rows are flagged,
# never dropped. Thresholds from 8 F213 exposures of a 1024 px box of 1055
# WFI02 (M13, ~26k rows each) and 1043 WFI01 F062: the commissioning notes.
FLAG_REASONS = ('no_flux', 'low_snr', 'bad_fit', 'near_bright', 'too_sharp')
FLAG_DEFAULTS = dict(
    min_snr=10.0,          # snr_psf below this: 'low_snr'
    max_chisq_rel=3.0,     # cp_chisq / typical cp_chisq at that magnitude: 'bad_fit'
    max_bright_q=1.0,      # brighter neighbour: (F_nbr / F) * r_px^-3 above this: 'near_bright'
    min_spread=-0.005,     # cp_spread_model below this (sharper than the PSF): 'too_sharp'
    bin_rows=100,          # typical cp_chisq: about this many magnitude bins ...
    min_bin_count=25,      # ... of at least this many rows each
)
NEAR_BRIGHT_MAX_R = 60.0   # px searched around each bright source


def chisq_trend(mag, chisq, *, bin_rows=100, min_bin_count=25):
    """Typical cp_chisq at each row's magnitude on one SCA.

    CrowdPhot's chi^2 grows with flux (the PSF model doesn't match the
    in-flight PSF; 1055 F213: median 3.8 at mag 22, 29 at 18, 880 at 14), so
    a fixed threshold is a magnitude cut: cp_chisq < 5 on 1055 F213 removed
    everything brighter than 19.2. The trend = median log cp_chisq in bins of
    equal row counts along magnitude (max(min_bin_count, n / bin_rows) rows,
    so the sparse bright end still gets bins), linearly interpolated in
    magnitude between bin centres and extrapolated past the end bins with the
    slope of the outer three. NaN where mag is not finite or no bin can be
    formed (fewer than min_bin_count rows with finite mag and chisq > 0).
    """
    mag = np.asarray(mag, float)
    chisq = np.asarray(chisq, float)
    out = np.full(mag.shape, np.nan)
    ok = np.isfinite(mag) & np.isfinite(chisq) & (chisq > 0)
    n = int(ok.sum())
    if n < min_bin_count:
        return out
    order = np.argsort(mag[ok], kind='stable')
    m, lc = mag[ok][order], np.log(chisq[ok][order])
    size = max(int(min_bin_count), n // max(int(bin_rows), 1))
    nb = max(n // size, 1)
    edges = np.linspace(0, n, nb + 1).astype(int)
    centres = np.array([np.median(m[a:b]) for a, b in zip(edges[:-1], edges[1:])])
    meds = np.array([np.median(lc[a:b]) for a, b in zip(edges[:-1], edges[1:])])
    fin = np.isfinite(mag)          # trend at every finite magnitude
    x = mag[fin]
    y = np.interp(x, centres, meds)
    if nb >= 3:
        for sl, side in ((slice(0, 3), x < centres[0]), (slice(-3, None), x > centres[-1])):
            if side.any() and np.ptp(centres[sl]) > 0:
                k, c0 = np.polyfit(centres[sl], meds[sl], 1)
                y[side] = k * x[side] + c0
    out[fin] = np.exp(y)
    return out


def bright_neighbour_q(x, y, flux, *, max_r=NEAR_BRIGHT_MAX_R, min_q=1e-2):
    """Per row: max over brighter rows within `max_r` px of (F_nbr / F) * r^-3.

    The light of a brighter neighbour's wing (PSF ~ r^-3 in the halo; r in
    px, at least 1) relative to the row's own flux: q > 1 = the row is
    fainter than its neighbour's wing at its position (spike and halo peaks,
    close blends). Each row is searched out to the radius where it could
    still reach `min_q` on the faintest row, so values below min_q may read
    0. 0 where no brighter row is near.
    """
    import itertools
    x, y, f = (np.asarray(a, float) for a in (x, y, flux))
    q = np.zeros(x.size)
    ok = np.isfinite(x) & np.isfinite(y) & np.isfinite(f) & (f > 0)
    if ok.sum() < 2:
        return q
    from scipy.spatial import cKDTree
    ii = np.flatnonzero(ok)
    xy = np.c_[x[ii], y[ii]]
    fi = f[ii]
    # Row b reaches q >= min_q on a row of flux F at r only if F_b / F >= min_q r^3.
    rad = np.minimum(max_r, np.cbrt(fi / fi.min() / min_q))
    hits = cKDTree(xy).query_ball_point(xy, r=rad)
    nper = np.fromiter((len(h) for h in hits), np.int64, len(hits))
    nb = np.fromiter(itertools.chain.from_iterable(hits), np.int64, int(nper.sum()))
    br = np.repeat(np.arange(ii.size), nper)
    keep = fi[nb] < fi[br]
    nb, br = nb[keep], br[keep]
    if nb.size:
        r = np.maximum(np.hypot(xy[nb, 0] - xy[br, 0], xy[nb, 1] - xy[br, 1]), 1.0)
        qi = np.zeros(ii.size)
        np.maximum.at(qi, nb, fi[br] / fi[nb] / r ** 3)
        q[ii] = qi
    return q


def quality_flags(t, opts=None):
    """Add cp_chisq_rel, cp_bright_q and cp_flag to a CrowdPhot point table of ONE SCA, in place.

    cp_chisq_rel = cp_chisq / chisq_trend (the typical cp_chisq at the row's
    magnitude on this SCA); cp_bright_q = bright_neighbour_q. cp_flag = first
    failing test of FLAG_REASONS:

      no_flux      flux <= 0 or not finite, or no finite error (no magnitude)
      low_snr      snr_psf < min_snr
      bad_fit      cp_chisq_rel > max_chisq_rel (NaN chisq counts as bad)
      near_bright  cp_bright_q > max_bright_q (on a brighter star's wing/spike)
      too_sharp    cp_spread_model < min_spread (cosmic ray, hot pixel)

    A threshold of None switches its test off. Returns {reason: count} with
    'good' for rows that pass.
    """
    o = {**FLAG_DEFAULTS, **{k: v for k, v in (opts or {}).items()}}
    n = len(t)
    cols = t.colnames if hasattr(t, 'colnames') else list(t.keys())

    def col(name):
        return (np.asarray(t[name], float) if name in cols
                else np.full(n, np.nan))

    def on(key):
        return o.get(key) is not None

    flux, ferr = col('flux_psf'), col('flux_psf_err')
    snr, mag = col('snr_psf'), col('mag_ab')
    chisq = col('cp_chisq')
    with np.errstate(divide='ignore', invalid='ignore'):
        rel = chisq / chisq_trend(mag, chisq, bin_rows=o['bin_rows'],
                                  min_bin_count=o['min_bin_count'])
    q = bright_neighbour_q(col('x'), col('y'), flux)
    ones = np.ones(n, bool)
    tests = {
        'no_flux': np.isfinite(flux) & (flux > 0) & np.isfinite(ferr) & (ferr > 0),
        'low_snr': ~(snr < o['min_snr']) if on('min_snr') else ones,
        # NaN rel (no chisq, or no trend) fails only when the column exists.
        'bad_fit': ((rel <= o['max_chisq_rel']) | ('cp_chisq' not in cols)
                    if on('max_chisq_rel') else ones),
        'near_bright': ~(q > o['max_bright_q']) if on('max_bright_q') else ones,
        'too_sharp': ~(col('cp_spread_model') < o['min_spread']) if on('min_spread') else ones,
    }
    flag = np.full(n, '', dtype=object)
    for r in FLAG_REASONS:
        flag[(flag == '') & ~tests[r]] = r
    t['cp_chisq_rel'] = rel
    t['cp_bright_q'] = q
    t['cp_flag'] = np.asarray(flag, dtype=str) if n else np.zeros(0, dtype='U1')
    counts = {r: int((flag == r).sum()) for r in FLAG_REASONS}
    counts['good'] = int((flag == '').sum())
    return counts


def good_rows(t):
    """Boolean mask: CrowdPhot rows that pass cp_flag (all rows if there is no cp_flag)."""
    n = len(t)
    if n == 0 or 'cp_flag' not in t.colnames:
        return np.ones(n, bool)
    c = t['cp_flag']
    # Read back from CSV, empty cells are masked (their data is not '').
    f = np.asarray(c.filled('') if hasattr(c, 'filled') else c).astype(str)
    return f == ''


def to_point_table(cat, photmjsr, pixel_area):
    """CrowdPhot's to_table CSV -> roman-phot point-source rows."""
    from astropy.table import Table
    n = len(cat)
    t = Table()
    if n == 0 or 'x' not in cat.colnames:
        return t
    conv = float(photmjsr) if photmjsr is not None and np.isfinite(photmjsr) else float('nan')
    flux = np.asarray(cat['flux'], float) * conv          # MJy/sr x pixel
    ferr = np.asarray(cat['flux_err'], float) * conv
    # 1 MJy/sr over one pixel = pixel_area * 1e6 Jy.
    zp = (-2.5 * np.log10(float(pixel_area) * 1e6 / 3631.0)
          if pixel_area else float('nan'))
    with np.errstate(divide='ignore', invalid='ignore'):
        snr = flux / ferr
        mag = np.where(flux > 0, -2.5 * np.log10(flux) + zp, np.nan)
        mag_err = np.where(flux > 0, 1.0857362 * ferr / flux, np.nan)
    t['x'] = np.asarray(cat['x'], float) - 1.0             # Julia 1-based -> 0-based
    t['y'] = np.asarray(cat['y'], float) - 1.0
    t['source_id'] = np.arange(1, n + 1)
    t['flux_psf'] = flux
    t['flux_psf_err'] = ferr
    t['flux_corrected'] = flux
    t['flux_corrected_err'] = ferr
    t['snr'] = snr
    t['snr_psf'] = snr
    t['mag_ab'] = mag
    t['mag_err'] = mag_err
    t['x_psf'] = t['x']
    t['y_psf'] = t['y']
    t['class'] = 'point'
    t['flux_method'] = 'crowdphot'
    for c in cat.colnames:
        if c in ('x', 'y', 'flux', 'flux_err'):
            continue
        v = np.asarray(cat[c], float)
        if c == 'bkg' or c == 'bkg_err':
            v = v * conv
        t[f'cp_{c}'] = v
    t.meta['zp_ab'] = zp
    return t


# ---------------------------------------------------------------------------
# roman-crowdphot-flag: add the quality flags to existing outputs
# ---------------------------------------------------------------------------

def _point_csvs(paths):
    """`*_point_sources.csv` files: given directly, or anywhere under a folder
    (exposure, exposures/ or program folder; `.tmp-*` folders skipped)."""
    out = []
    for p in paths:
        p = Path(p)
        if p.is_file():
            out.append(p)
            continue
        for root, dirs, files in os.walk(p):
            dirs[:] = sorted(d for d in dirs if not d.startswith('.tmp-'))
            out += [Path(root) / f for f in sorted(files) if f.endswith('_point_sources.csv')]
    return out


def _fmt_float(v):
    return '' if not np.isfinite(v) else repr(float(v))


def flag_csv(path, opts=None, *, dry_run=False):
    """Add/refresh cp_chisq_rel, cp_bright_q and cp_flag in one roman-phot point-source CSV.

    Flags are computed per SCA over its CrowdPhot rows (flux_method
    'crowdphot'); other rows get empty cells. Every other cell is copied as
    text, unchanged. Files without CrowdPhot rows are left alone. Returns
    {sca: counts} (empty = nothing to do).
    """
    import csv
    path = Path(path)
    need = ('x', 'y', 'flux_psf', 'flux_psf_err', 'snr_psf', 'mag_ab', 'cp_chisq',
            'cp_spread_model')
    new_cols = ('cp_chisq_rel', 'cp_bright_q', 'cp_flag')
    with open(path, newline='') as fh:
        rd = csv.reader(fh)
        header = next(rd, None)
        if header is None or 'flux_method' not in header:
            return {}
        idx = {c: i for i, c in enumerate(header)}
        im, isca = idx['flux_method'], idx.get('sca')
        rows_by_sca, vals = {}, {c: [] for c in need}
        n = 0
        for row in rd:
            if row[im] != 'crowdphot':
                continue
            sca = row[isca] if isca is not None else ''
            rows_by_sca.setdefault(sca, []).append(n)
            for c in need:
                j = idx.get(c)
                try:
                    vals[c].append(float(row[j]) if j is not None and row[j] != '' else np.nan)
                except ValueError:
                    vals[c].append(np.nan)
            n += 1
    if n == 0:
        return {}
    arr = {c: np.asarray(v, float) for c, v in vals.items() if c in idx}
    rel = np.full(n, np.nan)
    bq = np.zeros(n)
    flag = np.full(n, '', dtype=object)
    counts = {}
    for sca, ii in rows_by_sca.items():
        ii = np.asarray(ii)
        t = _DictTable({c: a[ii] for c, a in arr.items()}, len(ii))
        counts[sca] = quality_flags(t, opts)
        rel[ii] = t['cp_chisq_rel']
        bq[ii] = t['cp_bright_q']
        flag[ii] = t['cp_flag']
    if dry_run:
        return counts
    keep_cols = [c for c in header if c not in new_cols]
    keep_idx = [idx[c] for c in keep_cols]
    tmp = path.with_name(f'.tmp-{os.getpid()}-{path.name}')
    if tmp.exists():
        tmp.unlink()
    try:
        with open(path, newline='') as fh, open(tmp, 'w', newline='') as out:
            rd, wr = csv.reader(fh), csv.writer(out, lineterminator='\n')
            next(rd)
            wr.writerow(keep_cols + list(new_cols))
            k = 0
            for row in rd:
                cells = [row[j] for j in keep_idx]
                if row[im] == 'crowdphot':
                    cells += [_fmt_float(rel[k]), _fmt_float(bq[k]), flag[k]]
                    k += 1
                else:
                    cells += ['', '', '']
                wr.writerow(cells)
        try:
            os.replace(tmp, path)
        except OSError:          # another filesystem / Mountpoint-S3: copy over
            shutil.copyfile(tmp, path)
    finally:
        if tmp.exists():
            tmp.unlink()
    return counts


class _DictTable(dict):
    """Minimal table for quality_flags on plain arrays (flag_csv)."""
    def __init__(self, cols, n):
        super().__init__(cols)
        self._n = n

    def __len__(self):
        return self._n

    @property
    def colnames(self):
        return list(self.keys())


def _flag_parser():
    import argparse
    d = FLAG_DEFAULTS
    ap = argparse.ArgumentParser(
        prog='roman-crowdphot-flag',
        description='Add (or recompute) the CrowdPhot quality flags cp_chisq_rel, '
                    'cp_bright_q and cp_flag in roman-phot point-source CSVs made with '
                    '--crowdphot, in place. Other cells are copied unchanged.')
    ap.add_argument('paths', nargs='+', metavar='PATH',
                    help='point_sources.csv files, or folders searched for them '
                         '(exposure, exposures/ or program folder)')
    ap.add_argument('--min-snr', type=float, default=d['min_snr'],
                    help='low_snr below this snr_psf (default: %(default)s)')
    ap.add_argument('--max-chisq-rel', type=float, default=d['max_chisq_rel'],
                    help='bad_fit above this cp_chisq / typical cp_chisq at the magnitude '
                         '(default: %(default)s)')
    ap.add_argument('--max-bright-q', type=float, default=d['max_bright_q'],
                    help='near_bright above this brighter-neighbour (F_nbr / F) r^-3 '
                         '(default: %(default)s)')
    ap.add_argument('--min-spread', type=float, default=d['min_spread'],
                    help='too_sharp below this cp_spread_model (default: %(default)s)')
    ap.add_argument('--dry-run', action='store_true', help='print the counts, write nothing')
    return ap


def _flag_main(argv=None):
    args = _flag_parser().parse_args(argv)
    opts = dict(min_snr=args.min_snr, max_chisq_rel=args.max_chisq_rel,
                max_bright_q=args.max_bright_q, min_spread=args.min_spread)
    files = _point_csvs(args.paths)
    if not files:
        sys.exit('[crowdphot-flag] no *_point_sources.csv found')
    tot = dict.fromkeys(('good',) + FLAG_REASONS, 0)
    n_files = 0
    for f in files:
        counts = flag_csv(f, opts, dry_run=args.dry_run)
        if not counts:
            continue
        n_files += 1
        for sca, c in sorted(counts.items()):
            n = sum(c.values())
            print(f'{f.name} SCA {sca}: {n} CrowdPhot rows, {c["good"]} good, '
                  + ', '.join(f'{r} {c[r]}' for r in FLAG_REASONS))
            for k in tot:
                tot[k] += c[k]
    n = sum(tot.values())
    print(f'[crowdphot-flag] {n_files} of {len(files)} files had CrowdPhot rows'
          f'{" (dry run)" if args.dry_run else ""}: {n} rows, '
          f'{tot["good"]} good ({tot["good"] / max(n, 1):.0%}), '
          + ', '.join(f'{r} {tot[r]}' for r in FLAG_REASONS))


def _install_parser():
    import argparse
    return argparse.ArgumentParser(
        prog='roman-crowdphot-install',
        description='Install the optional CrowdPhot.jl dependency of roman-phot --crowdphot: '
                    'Julia (only if no compatible one is found) and CrowdPhot at the pinned '
                    'commit (roman_crowdphot_jl/juliapkg.json), into this Python '
                    "environment's own Julia project (juliapkg), not into the repository. "
                    'Needs the [crowd] extra: pip install "roman-mast-tools[crowd]". '
                    'The first install downloads and compiles for several minutes '
                    '(about 1.5 GB in the Julia depot).',
        epilog='examples:\n'
               '  pip install "roman-mast-tools[crowd]"\n'
               '  roman-crowdphot-install            # install (or update to the pin) and check\n'
               '  roman-crowdphot-install --check    # only say whether CrowdPhot loads\n',
        formatter_class=argparse.RawDescriptionHelpFormatter)


def _install_main(argv=None):
    ap = _install_parser()
    ap.add_argument('--check', action='store_true',
                    help='install nothing; say which julia and project roman-phot would use')
    args = ap.parse_args(argv)
    if not args.check and not os.environ.get('ROMAN_CROWDPHOT_PROJECT'):
        jp = _juliapkg()
        if jp is None:
            sys.exit(f'[crowdphot] juliapkg is not installed. {INSTALL_HINT}')
        print(f'[crowdphot] resolving {roman_crowdphot_jl.DEPS_FILE} with juliapkg '
              '(downloads Julia if needed, then CrowdPhot; several minutes the first time)',
              file=sys.stderr)
        jp.resolve()
        print(f'[crowdphot] julia {jp.executable()}\n[crowdphot] project {jp.project()}',
              file=sys.stderr)
    try:
        check_install()
    except RuntimeError as exc:
        sys.exit(f'[crowdphot] {exc}')


def install_main(argv=None):
    """roman-crowdphot-install console script."""
    import roman_cmdlog
    return roman_cmdlog.logged('roman-crowdphot-install')(_install_main)(argv)


def flag_main(argv=None):
    """roman-crowdphot-flag console script."""
    import roman_cmdlog
    return roman_cmdlog.logged('roman-crowdphot-flag')(_flag_main)(argv)


if __name__ == '__main__':
    flag_main()
