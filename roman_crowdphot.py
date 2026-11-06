"""CrowdPhot.jl crowded-field PSF photometry for roman-phot (``--crowdphot``).

CrowdPhot.jl (https://github.com/crowdphot/CrowdPhot.jl, Julia) fits every
star of an SCA at once against the CRDS ePSF, re-detecting in the residual
over several passes. roman-phot's own pipeline (segmentation, deblending,
aperture + ePSF fits per source) loses stars in globular-cluster cores and
galactic-plane fields, so with ``--crowdphot auto`` each SCA is first checked
for crowding (star-peak density, galactic latitude) and crowded ones are
photometered by CrowdPhot instead; ``--crowdphot on`` sends every SCA there.

Python and Julia talk through a job folder (raw arrays + job.toml in,
catalog.csv + run.toml out), one ``julia`` process per SCA, run with the
project in ``julia/crowdphot`` (CrowdPhot pinned there). Reference files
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

import numpy as np

PROJECT_DIR = Path(__file__).resolve().parent / 'julia' / 'crowdphot'
RUNNER = 'run_crowdphot.jl'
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
    keep=None,
)

# Fitter keywords from the CrowdPhot Roman example (examples/roman/single-image).
_FIT_DEFAULTS = dict(blend_threshold=0.25, blend_threshold_initial=0.5, blend_passes=2,
                     min_iter=1, few_sources=100, max_step=1.0)


# ---------------------------------------------------------------------------
# Julia
# ---------------------------------------------------------------------------

def find_julia():
    """Path of the first working julia launcher: $ROMAN_JULIA, juliaup's, then PATH.

    A candidate must run `--version` successfully: a stale juliaup backup
    (old/julia) exists and is executable but exits with a config-file error.
    """
    cands = (os.environ.get('ROMAN_JULIA'), os.path.expanduser('~/.juliaup/bin/julia'),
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
    return Path(os.environ.get('ROMAN_CROWDPHOT_PROJECT') or PROJECT_DIR)


def check_install(quiet=False):
    """Raise RuntimeError with the install hint unless Julia + CrowdPhot load."""
    julia = find_julia()
    hint = ('see docs/reference/crowdphot.md (juliaup, then '
            f'`julia --project={project_dir()} -e "using Pkg; Pkg.instantiate()"`)')
    if julia is None:
        raise RuntimeError(f'--crowdphot: no julia found (PATH, $ROMAN_JULIA); {hint}')
    proc = subprocess.run([julia, f'--project={project_dir()}', '--startup-file=no', '-e',
                           'using CrowdPhot; print(pkgversion(CrowdPhot))'],
                          capture_output=True, text=True)
    if proc.returncode != 0:
        tail = '\n'.join(proc.stderr.strip().splitlines()[-5:])
        raise RuntimeError(f'--crowdphot: CrowdPhot does not load in {project_dir()}: '
                           f'{tail}\n{hint}')
    if not quiet:
        print(f'[crowdphot] {julia}, CrowdPhot {proc.stdout.strip()}', file=sys.stderr)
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
               write_residual=bool(write_residual), **_FIT_DEFAULTS)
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


def run_sca(data, err, dq, *, detector, filter_name, start_time, photmjsr, pixel_area,
            opts=None, quiet=False, sca_tag=''):
    """CrowdPhot on one SCA. `data`/`err` in L2 units (DN/s), `dq` the L2 DQ.

    Returns (point_table, info): an astropy Table in roman-phot's point-source
    layout (x, y 0-based; flux_psf / flux_corrected in the MJy/sr image units
    roman-phot uses, mag_ab from the L2 photometric calibration) with
    CrowdPhot's fit and morphology columns as cp_*, and a dict of counts and
    timings. With opts['keep'] (a folder) the job folder, residual included,
    is kept there.
    """
    from astropy.table import Table
    o = {**DEFAULT_OPTS, **(opts or {})}
    julia = find_julia()
    if julia is None:
        raise RuntimeError('no julia found; see docs/reference/crowdphot.md')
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
        cmd = [julia, f'--project={project_dir()}', '--startup-file=no',
               str(project_dir() / RUNNER), str(jobdir)]
        if not quiet:
            print(f'[crowdphot] {sca_tag} {detector} {filter_name}: julia CrowdPhot '
                  f'({o["fit_type"]}), ePSF {Path(refs["epsf"]).name}', file=sys.stderr)
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=o['timeout'])
        if proc.returncode != 0:
            tail = '\n'.join((proc.stderr or proc.stdout).strip().splitlines()[-15:])
            raise RuntimeError(f'CrowdPhot failed (exit {proc.returncode}):\n{tail}')
        run = _read_run_toml(jobdir / 'run.toml')
        cat = Table.read(jobdir / 'catalog.csv', format='ascii.csv')
    finally:
        if not keep:
            shutil.rmtree(jobdir, ignore_errors=True)
    run.update(t_crds=t_crds, t_wall=time.time() - t0, epsf_ref=Path(refs['epsf']).name,
               area_ref=Path(refs['area']).name if refs.get('area') else '')
    return to_point_table(cat, photmjsr, pixel_area), run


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
    julia = find_julia()
    if julia is None:
        raise RuntimeError('no julia found; see docs/reference/crowdphot.md')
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
        proc = subprocess.run([julia, f'--project={project_dir()}', '--startup-file=no',
                               str(project_dir() / RUNNER), str(jobdir)],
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
