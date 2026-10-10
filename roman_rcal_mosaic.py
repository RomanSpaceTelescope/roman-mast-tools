"""romancal's own L2 → L3 mosaic pipeline on MAST exposures, for
`roman-rcal-mosaic`.

`roman-mosaic` builds gap-filled mosaics with this repo's resampler
(`roman_stack`: bilinear, per-SCA registration, one weight per SCA).
`roman-rcal-mosaic` makes the same mosaic with STScI's pipeline instead:
romancal's ``MosaicPipeline`` (flux → skymatch → outlier_detection →
resample (drizzle) → optional source_catalog), as in the roman_notebooks
``mosaic_pipeline`` tutorial. The point is to run the official L3 code on
real WFI data, see where it struggles, and compare it pixel for pixel with
roman-mosaic.

Per group (same ``--group-by`` groups as roman-mosaic):

1. plan roman-mosaic's grid (`roman_mosaic.plan_mosaic`: TAN, 0.11"/px,
   detector-aligned unless ``--north-up``, ``--near`` crops) and pick the
   input SCAs that reach it, checked against each file's own WCS;
2. download those ``_cal.asdf`` files (or use ``--l2-dir`` files in place);
3. write an association (``asn_from_list``) and run ``MosaicPipeline`` with
   that grid as the resample step's ``output_wcs`` (``--grid romancal``
   lets romancal pick its own grid instead);
4. write the romancal L3 file plus the products roman-mosaic writes, so
   ``roman-mosaic --from-tiles``, roman-zoom and roman-color read it too.

    <out>/<label>/
        <label>_coadd.asdf           romancal's MosaicModel (L3)
        tiles/<label>_xNNyNN.fits    SCI (MJy/sr), ERR, NEXP, WHT
        <label>_binN.fits / .png     block-averaged quick look
        <label>_asn.json             the association that was run
        romancal.log                 the pipeline's own log
        rcal_inputs.csv              per input SCA: sky level, outliers
        rcal_run.json                versions, settings, timings, peak RAM
        mosaic_members.csv, mosaic_footprint.csv
        compare/                     --compare-to: vs a roman-mosaic folder

``--compare-to DIR`` compares the result with a roman-mosaic folder on the
same grid (same selection, ``--near``/``--radius``, ``--pixel-scale`` and
``--north-up``, or a shared ``--grid-from``): coverage, sky level and noise,
the difference image, and aperture photometry and centroids of the bright
isolated stars (`compare_mosaics`). Also on its own:
``roman-rcal-mosaic --compare A B``.

Memory: the pipeline holds whole input SCAs (data, err, dq and three
variance arrays, ~0.4 GB each). By default (no ``--in-memory``) the model
library lives in temporary files and loads one model at a time; outlier detection
still resamples onto a grid covering all its inputs, whatever ``--near``
says. Keep groups small (``--near`` / ``--scas``) on a laptop.
"""

from __future__ import annotations

import json
import logging
import math
import os
import shutil
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from astropy.io import fits

import roman_cmdlog
from roman_mast import _log
from roman_mosaic import (
    DEFAULT_PIXEL_SCALE, MosaicGrid, MosaicProducts, _binned_wcs, _EDGE_X,
    _EDGE_Y, _pixels, _sci_hdu, _write_csv, mosaic_title, plan_mosaic, pointing_offset,
    unit_label, write_nexp_png, write_png,
)

CRDS_SERVER_DEFAULT = 'https://roman-crds.stsci.edu'
CRDS_PATH_DEFAULT = os.path.join('~', 'crds_cache')
COMPARE_DIR = 'compare'


def _setup_crds():
    """Default the CRDS env vars before romancal is imported: stpipe looks
    up the pipeline's parameter reference files there."""
    os.environ.setdefault('CRDS_SERVER_URL', CRDS_SERVER_DEFAULT)
    os.environ.setdefault('CRDS_PATH', os.path.expanduser(CRDS_PATH_DEFAULT))


def _peak_gb() -> float:
    """This process's peak resident memory so far (VmHWM), GB."""
    try:
        with open('/proc/self/status') as f:
            for line in f:
                if line.startswith('VmHWM:'):
                    return round(int(line.split()[1]) / 1024 ** 2, 2)
    except OSError:
        pass
    import resource
    return round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
                 / 1024 ** 2, 2)


# ---------------------------------------------------------------------------
# The grid as a gwcs (romancal's resample takes an ASDF file with a "wcs")
# ---------------------------------------------------------------------------

def grid_gwcs(grid: MosaicGrid):
    """roman-mosaic's TAN grid as the gwcs romancal's L3 products use
    (`FITSImagingWCSTransform`, 0-based pixels), same pixels."""
    import astropy.units as u
    from astropy import coordinates
    from astropy.modeling import models
    from gwcs import WCS, FITSImagingWCSTransform, coordinate_frames

    w = grid.wcs.wcs
    cd = grid.wcs.pixel_scale_matrix
    scale = abs(np.linalg.det(cd)) ** 0.5
    det2sky = FITSImagingWCSTransform(
        models.Pix2Sky_TAN(), crpix=list(np.asarray(w.crpix) - 1.0),
        crval=list(w.crval), cdelt=[scale, scale], pc=cd / scale)
    det2sky.name = 'detector_to_sky'
    det = coordinate_frames.Frame2D(name='detector', axes_names=('x', 'y'),
                                    unit=(u.pix, u.pix))
    sky = coordinate_frames.CelestialFrame(
        reference_frame=coordinates.ICRS(), name='icrs', unit=(u.deg, u.deg))
    g = WCS([(det, det2sky), (sky, None)], name='roman_mosaic_grid')
    g.bounding_box = ((-0.5, grid.nx - 0.5), (-0.5, grid.ny - 0.5))
    g.pixel_shape = (grid.nx, grid.ny)
    g.array_shape = (grid.ny, grid.nx)
    return g


def write_grid_asdf(grid: MosaicGrid, path: str) -> str:
    import asdf
    asdf.AsdfFile({'wcs': grid_gwcs(grid)}).write_to(path)
    return path


def fits_wcs_of(model):
    """FITS (astropy) WCS of a romancal L3 model, from its TAN transform if
    it is one, else a SIP fit of the gwcs."""
    from astropy.wcs import WCS
    g = model.meta.wcs
    t = g.forward_transform
    if hasattr(t, 'crpix') and hasattr(t, 'pc'):
        w = WCS(naxis=2)
        w.wcs.ctype = ['RA---TAN', 'DEC--TAN']
        w.wcs.crpix = np.asarray(t.crpix.value, float) + 1.0
        w.wcs.crval = np.asarray(t.crval.value, float)
        w.wcs.cd = np.asarray(t.pc.value, float) * np.asarray(t.cdelt.value,
                                                             float)[None, :]
        w.wcs.cunit = ['deg', 'deg']
        return w
    ny, nx = model.data.shape
    return WCS(g.to_fits_sip(bounding_box=((0, nx - 1), (0, ny - 1)),
                             degree=4))


# ---------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------

def _sca_box(path, grid: MosaicGrid):
    """(x0, x1, y0, y1) of the SCA file's edge on the grid, from its own
    gwcs (lazy open, no pixels)."""
    import roman_datamodels as rdm
    with rdm.open(path, lazy_load=True) as dm:
        ra, dec = dm.meta.wcs(_EDGE_X, _EDGE_Y, with_bounding_box=False)
    x, y = grid.to_pixel(ra, dec)
    return float(np.min(x)), float(np.max(x)), float(np.min(y)), float(np.max(y))


def _on_grid(box, grid: MosaicGrid) -> bool:
    x0, x1, y0, y1 = box
    return not (x1 < 0 or y1 < 0 or x0 > grid.nx - 1 or y0 > grid.ny - 1)


def _download(missions, filename, dest_dir, attempts=3):
    """One MAST file into dest_dir (via .part); reused if already there."""
    dest = os.path.join(dest_dir, filename)
    if os.path.exists(dest):
        return dest, False
    part = dest + '.part'
    err = None
    for i in range(1, attempts + 1):
        try:
            status, msg, _ = missions.download_file(
                filename, local_path=part, cache=False, verbose=False)
            if status == 'COMPLETE' and os.path.exists(part):
                os.replace(part, dest)
                return dest, True
            err = msg or status
        except Exception as e:      # requests/astroquery errors vary
            err = repr(e)
        if os.path.exists(part):
            os.remove(part)
        if i < attempts:
            _log(f"  download attempt {i} of {filename} failed ({err}); retrying")
            time.sleep(15 * i)
    raise RuntimeError(f"download of {filename} failed {attempts}x: {err}")


def fetch_inputs(exps, missions, grid: MosaicGrid, predicted, input_dir, *,
                 scas=None, workers=3):
    """Local paths of the group's SCA files that land on `grid`: picked
    from roman-mosaic's predicted boxes, downloaded (or used in place for
    --l2-dir), then checked against the file's own WCS. Returns (inputs,
    members) where inputs = [dict(path, visit_id, exposure, sca, ...)]."""
    local = getattr(missions, 'is_local', False)
    os.makedirs(input_dir, exist_ok=True)
    jobs, members = [], []
    ref = exps[0]
    for i, exp in enumerate(exps):
        off = pointing_offset(exp, ref) or (np.nan,) * 4
        members.append(dict(
            index=i, visit_id=exp.visit_id, exposure=exp.exposure,
            filter=exp.optical_element, start=str(exp.exposure_start_time),
            exptime=exp.exposure_time, dx_arcsec=round(off[0], 3),
            dy_arcsec=round(off[1], 3), dpa_deg=round(off[3], 4)))
        boxes = (predicted or {}).get((exp.visit_id, exp.exposure), {})
        for sca, fn in zip(exp.scas, exp.filenames):
            if scas is not None and sca not in scas:
                continue
            b = boxes.get(sca)
            if b is not None and not _on_grid(b, grid):
                continue
            jobs.append(dict(index=i, visit_id=exp.visit_id,
                             exposure=exp.exposure, sca=sca, filename=fn))
    _log(f"{len(jobs)} input SCA file(s) predicted on the grid "
         f"({'local' if local else 'download to ' + input_dir})")
    t0 = time.perf_counter()

    def get(job):
        if local:
            return dict(job, path=missions.local_path(job['filename']),
                        downloaded=False)
        path, new = _download(missions, job['filename'], input_dir)
        return dict(job, path=path, downloaded=new)

    inputs, failed = [], []
    with ThreadPoolExecutor(max_workers=max(1, workers)) as pool:
        for job, fut in [(j, pool.submit(get, j)) for j in jobs]:
            try:
                inputs.append(fut.result())
            except Exception as e:
                _log(f"  {job['filename']}: {e}")
                failed.append(job)
    n_new = sum(1 for r in inputs if r['downloaded'])
    if n_new:
        mb = sum(os.path.getsize(r['path']) for r in inputs
                 if r['downloaded']) / 1e6
        _log(f"downloaded {n_new} file(s), {mb:.0f} MB, in "
             f"{(time.perf_counter() - t0) / 60:.1f} min")
    kept = []
    for r in inputs:
        box = _sca_box(r['path'], grid)
        r.update(x0=round(box[0], 1), x1=round(box[1], 1),
                 y0=round(box[2], 1), y1=round(box[3], 1))
        if _on_grid(box, grid):
            kept.append(r)
        else:
            _log(f"  {os.path.basename(r['path'])}: misses the grid; left out")
    for m in members:
        miss = [j['sca'] for j in failed if j['index'] == m['index']]
        m['missing_scas'] = ' '.join(f'{s:02d}' for s in miss)
        m['n_scas'] = sum(1 for r in kept if r['index'] == m['index'])
    return kept, members


def write_asn(paths, product_name, path) -> str:
    """romancal association (asn_from_list, as the tutorial) at `path`."""
    from romancal.associations import asn_from_list
    asn = asn_from_list.asn_from_list([(p, 'science') for p in paths],
                                      product_name=product_name,
                                      with_exptype=True, target='')
    try:
        _, serialized = asn.dump(format='json')     # the tutorial's call
    except TypeError:                               # romancal 1.1: no format
        _, serialized = asn.dump()
    with open(path, 'w') as f:
        f.write(serialized)
    return path


# ---------------------------------------------------------------------------
# The pipeline
# ---------------------------------------------------------------------------

def step_options(*, skymatch='match', outlier=True, outlier_snr=None,
                 outlier_scale=None, outlier_maskpt=None, pixfrac=1.0,
                 kernel='square', weight_type='ivm', good_bits=None,
                 catalog=False, output_wcs=None, pixel_scale=None,
                 rotation=None) -> dict:
    """MosaicPipeline `steps` dict from the CLI settings."""
    steps = {'resample': dict(pixfrac=pixfrac, kernel=kernel,
                              weight_type=weight_type),
             'source_catalog': {'skip': not catalog}}
    if skymatch == 'skip':
        steps['skymatch'] = {'skip': True}
    else:
        steps['skymatch'] = {'skymethod': skymatch}
    od = {'skip': not outlier, 'pixfrac': pixfrac, 'kernel': kernel}
    if outlier_snr:
        od['snr'] = outlier_snr
    if outlier_scale:
        od['scale'] = outlier_scale
    if outlier_maskpt is not None:
        od['maskpt'] = outlier_maskpt
    steps['outlier_detection'] = od
    if good_bits == 'mosaic':
        from roman_fits import STACK_BAD_BITS
        good_bits = f'~{STACK_BAD_BITS}'
    if good_bits:
        steps['resample']['good_bits'] = good_bits
        steps['outlier_detection']['good_bits'] = good_bits
    if output_wcs:
        steps['resample']['output_wcs'] = output_wcs
    else:
        if pixel_scale:
            steps['resample']['pixel_scale'] = pixel_scale
        if rotation is not None:
            steps['resample']['rotation'] = rotation
    return steps


def _library_rows(library) -> list:
    """Per input model: sky level and outlier pixels (after the step)."""
    from roman_datamodels.dqflags import pixel
    rows = []
    with library:
        for i, model in enumerate(library):
            bg = getattr(model.meta, 'background', None)
            dq = np.asarray(model.dq)
            n_out = int(np.count_nonzero(dq & pixel.OUTLIER))
            n_dnu = int(np.count_nonzero(dq & pixel.DO_NOT_USE))
            rows.append(dict(
                file=model.meta.filename,
                sky_level=(None if bg is None or bg.level is None
                           else round(float(bg.level), 6)),
                sky_method=None if bg is None else str(bg.method),
                outlier_px=n_out, outlier_frac=round(n_out / dq.size, 6),
                do_not_use_frac=round(n_dnu / dq.size, 6)))
            library.shelve(model, i, modify=False)
    return rows


class _LogTo:
    """Send the romancal/stpipe/stcal loggers to a file (INFO) and keep
    only warnings on the console while the pipeline runs."""

    NAMES = ('stpipe', 'romancal', 'stcal', 'py.warnings')

    def __init__(self, path):
        self.path = path

    def __enter__(self):
        self.handler = logging.FileHandler(self.path)
        self.handler.setFormatter(logging.Formatter(
            '%(asctime)s %(name)s %(levelname)s %(message)s'))
        self.handler.setLevel(logging.INFO)
        self.console = logging.StreamHandler(sys.stderr)
        self.console.setLevel(logging.WARNING)
        self.saved = []
        for n in self.NAMES:
            lg = logging.getLogger(n)
            self.saved.append((lg, lg.level, lg.propagate))
            lg.setLevel(logging.INFO)
            lg.propagate = False
            lg.addHandler(self.handler)
            lg.addHandler(self.console)
        logging.captureWarnings(True)
        return self

    def __exit__(self, *exc):
        for lg, level, prop in self.saved:
            lg.removeHandler(self.handler)
            lg.removeHandler(self.console)
            lg.setLevel(level)
            lg.propagate = prop
        logging.captureWarnings(False)
        self.handler.close()


def run_pipeline(asn_path, out_dir, *, steps, on_disk=True,
                 resample_on_skycell=False, log_path=None):
    """Run romancal's MosaicPipeline on the association, saving the L3
    product in `out_dir`. Returns (MosaicModel, info) where info has the
    per-step seconds and peak RAM and the per-input rows recorded after
    skymatch and outlier_detection."""
    _setup_crds()
    from romancal.pipeline import MosaicPipeline

    info = {'steps': {}, 'inputs': {}}
    with _LogTo(log_path or os.path.join(out_dir, 'romancal.log')):
        config, config_file = MosaicPipeline.build_config(
            asn_path, steps=steps, save_results=True, on_disk=on_disk,
            resample_on_skycell=resample_on_skycell, output_dir=out_dir)
        config.pop('class', None)
        pipe = MosaicPipeline.from_config_section(
            config, name=config.get('name'), config_file=config_file)

        def timed(name, record=False):
            step = getattr(pipe, name)
            run = step.run

            def wrapped(*a):
                t = time.perf_counter()
                _log(f"romancal {name}" + (' (skipped)' if step.skip else '')
                     + ' ...')
                res = run(*a)
                el = time.perf_counter() - t
                info['steps'][name] = dict(seconds=round(el, 1),
                                           peak_gb=_peak_gb(),
                                           skipped=bool(step.skip))
                _log(f"  {name}: {el:.0f} s, peak RAM so far "
                     f"{_peak_gb():.2f} GB")
                if record and not step.skip:
                    info['inputs'][name] = _library_rows(res)
                return res
            step.run = wrapped

        for name in ('flux', 'skymatch', 'outlier_detection', 'resample',
                     'source_catalog'):
            timed(name, record=name in ('skymatch', 'outlier_detection'))
        t0 = time.perf_counter()
        result = pipe.run(asn_path)
        info['seconds'] = round(time.perf_counter() - t0, 1)
    model = result[0] if isinstance(result, (tuple, list)) else result
    info['peak_gb'] = _peak_gb()
    return model, info


# ---------------------------------------------------------------------------
# Products
# ---------------------------------------------------------------------------

def _popcount(context) -> np.ndarray:
    """Inputs per pixel from romancal's context bit planes (nplanes, ny, nx),
    one bit per input SCA file."""
    ctx = np.ascontiguousarray(context, dtype=np.uint32)
    n = np.zeros(ctx.shape[1:], np.int16)
    for plane in ctx:
        b = plane.view(np.uint8).reshape(*plane.shape, 4)
        n += np.unpackbits(b, axis=-1).sum(axis=-1, dtype=np.int16)
    return n


def write_l3_products(model, grid: MosaicGrid, out_dir, label, exps, members,
                      inputs, *, header_extra=None, tile=4096, bin_='auto',
                      max_side=8192, png=True, display=None) -> dict:
    """roman-mosaic-style tiles, binned FITS and PNGs of the romancal L3
    model, so MosaicProducts / --from-tiles / roman-zoom read it."""
    from roman_fits import _write_hdulist

    sci = np.asarray(model.data, dtype=np.float32)
    err = np.asarray(model.err, dtype=np.float32)
    wht = np.asarray(model.weight, dtype=np.float32)
    # One context bit per input SCA file; SCAs of one exposure don't
    # overlap, so this is exposures per pixel, as roman-mosaic's NEXP.
    nexp = _popcount(model.context)
    sci = np.where(nexp > 0, sci, np.nan).astype(np.float32)
    ny, nx = sci.shape
    if (nx, ny) != (grid.nx, grid.ny):
        raise RuntimeError(f"L3 shape {nx}x{ny} != grid {grid.nx}x{grid.ny}")
    units = 'MJy/sr'
    extra = {
        'BUNIT': units,
        'MOSNX': (grid.nx, 'Mosaic grid width (px)'),
        'MOSNY': (grid.ny, 'Mosaic grid height (px)'),
        'NCOMBINE': (len(exps), 'Exposures in the mosaic'),
        'NINPUTS': (len(inputs), 'Input SCAs given to romancal'),
        'FILTER': ','.join(sorted({e.optical_element or '?' for e in exps})),
        'PROGRAM': str(exps[0].program),
        'MOSLABEL': label,
        'MOSSKY': ('keep', 'romancal skymatch; level of the lowest input'),
        'SKYLEVEL': (0.0, 'Common sky level added back [MJy/sr]'),
        'MOSTOOL': ('romancal', 'MosaicPipeline (roman-rcal-mosaic)'),
        'MOSREF': (f'{exps[0].visit_id}_{exps[0].exposure:04d}',
                   'First exposure'),
    }
    extra.update(header_extra or {})
    tdir = os.path.join(out_dir, 'tiles')
    os.makedirs(tdir, exist_ok=True)
    tiles = []
    for ty, y0 in enumerate(range(0, ny, tile)):
        for tx, x0 in enumerate(range(0, nx, tile)):
            ys, xs = slice(y0, min(y0 + tile, ny)), slice(x0, min(x0 + tile, nx))
            if not (nexp[ys, xs] > 0).any():
                continue
            hdr = grid.header(x0, y0)
            for k, v in extra.items():
                hdr[k] = v
            hdr['MOSTILE'] = (f'x{tx:02d}y{ty:02d}', 'Tile of the mosaic grid')
            hdr['MOSX0'] = (x0, 'Tile origin on the mosaic grid (0-based x)')
            hdr['MOSY0'] = (y0, 'Tile origin on the mosaic grid (0-based y)')
            path = os.path.join(tdir, f'{label}_x{tx:02d}y{ty:02d}.fits')
            _write_hdulist(fits.HDUList([
                fits.PrimaryHDU(data=sci[ys, xs], header=hdr),
                fits.ImageHDU(data=err[ys, xs], header=grid.header(x0, y0),
                              name='ERR'),
                fits.ImageHDU(data=nexp[ys, xs], header=grid.header(x0, y0),
                              name='NEXP'),
                fits.ImageHDU(data=wht[ys, xs], header=grid.header(x0, y0),
                              name='WHT')]), path)
            tiles.append(path)
    _log(f"wrote {len(tiles)} tile(s) to {tdir}")

    b = (max(1, math.ceil(max(nx, ny) / max_side))
         if str(bin_).lower() == 'auto' else int(bin_))
    nyb, nxb = ny // b, nx // b
    blk = sci[:nyb * b, :nxb * b].reshape(nyb, b, nxb, b)
    with np.errstate(invalid='ignore'):
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)
            sci_b = np.nanmean(blk, axis=(1, 3)).astype(np.float32)
    nexp_b = nexp[:nyb * b, :nxb * b].reshape(nyb, b, nxb, b).mean(
        axis=(1, 3)).astype(np.float32)
    bw = _binned_wcs(grid.wcs, b)
    hdr = bw.to_header()
    for k, v in extra.items():
        hdr[k] = v
    hdr['MOSBIN'] = (b, 'Block-average factor from the mosaic grid')
    stem = os.path.join(out_dir, f'{label}_bin{b}')
    _write_hdulist(fits.HDUList([
        fits.PrimaryHDU(data=sci_b, header=hdr),
        fits.ImageHDU(data=nexp_b, header=bw.to_header(), name='NEXP')]),
        stem + '.fits')
    pngs = []
    if png:
        bgrid = MosaicGrid(bw, nxb, nyb)
        title = mosaic_title(label, exps, grid, units, b).replace(
            'mosaic of', 'romancal mosaic of', 1)
        pngs.append(write_png(sci_b, bgrid, b, stem + '.png', title=title,
                              unit=unit_label(units, 'keep', 0.0),
                              tool='roman-rcal-mosaic', display=display))
        pngs.append(write_nexp_png(
            nexp_b, os.path.join(out_dir, f'{label}_nexp_bin{b}.png'),
            title=title.replace('\n', '   ', 1).split('\n')[0]))
    _write_csv(os.path.join(out_dir, 'mosaic_members.csv'), members)
    covered = int((nexp > 0).sum())
    cov = {'covered_px': covered, 'grid_px': int(nexp.size)}
    if covered:
        for k in (1, 2, 3):
            cov[f'frac_ge{k}'] = round(float((nexp >= k).sum() / covered), 4)
        cov['median_nexp'] = int(np.median(nexp[nexp > 0]))
        cov['max_nexp'] = int(nexp.max())
    return dict(tiles=tiles, pngs=pngs, bin=b, coverage=cov, units=units)


def make_rcal_mosaic(exps, missions, out_dir, label, *, scas=None,
                     pixel_scale=DEFAULT_PIXEL_SCALE, north_up=False,
                     near=None, near_radius_arcmin=0.0, grid_from=None,
                     grid_mode='mosaic', input_dir=None, keep_inputs=False,
                     workers=3, max_mpix=400.0, steps=None, on_disk=True,
                     tile=4096, bin_='auto', png=True, display=None,
                     compare_to=None, list_only=False) -> dict:
    """Plan, fetch, run MosaicPipeline and write products for one group."""
    t0 = time.perf_counter()
    exps = list(exps)
    os.makedirs(out_dir, exist_ok=True)
    grid, predicted = plan_mosaic(
        exps, missions, out_dir, label, scas=scas, pixel_scale=pixel_scale,
        north_up=north_up, near=near, near_radius_arcmin=near_radius_arcmin,
        workers=max(workers, 6), max_mpix=max_mpix, grid_from=grid_from)
    own_inputs = input_dir is None
    input_dir = input_dir or os.path.join(out_dir, 'inputs')
    t_fetch = time.perf_counter()
    inputs, members = fetch_inputs(exps, missions, grid, predicted, input_dir,
                                   scas=scas, workers=workers)
    t_fetch = time.perf_counter() - t_fetch
    if not inputs:
        raise RuntimeError(f"{label}: no input SCA lands on the grid")
    _log(f"{len(inputs)} input SCA(s) from {len({r['index'] for r in inputs})} "
         f"exposure(s) go to romancal")
    # Absolute: romancal resolves member paths against the asn's folder.
    asn_path = write_asn([os.path.abspath(r['path']) for r in inputs], label,
                         os.path.join(out_dir, f'{label}_asn.json'))
    steps = dict(steps or step_options())
    steps = {k: dict(v) for k, v in steps.items()}
    if grid_mode == 'mosaic':
        steps['resample']['output_wcs'] = write_grid_asdf(
            grid, os.path.join(out_dir, f'{label}_grid_wcs.asdf'))
    model, info = run_pipeline(asn_path, out_dir, steps=steps,
                               on_disk=on_disk,
                               log_path=os.path.join(out_dir, 'romancal.log'))
    if grid_mode != 'mosaic':
        from astropy.wcs import WCS
        w = fits_wcs_of(model)
        ny, nx = model.data.shape
        grid = MosaicGrid(WCS(w.to_header()), nx, ny)
        # The planned grid's SCA outlines don't apply to romancal's grid.
        fp = os.path.join(out_dir, 'mosaic_footprint.csv')
        if os.path.exists(fp):
            os.remove(fp)
    # Per-input table: where each SCA landed, sky level, outliers.
    by_file = {}
    for step_name, rows in info['inputs'].items():
        for r in rows:
            d = by_file.setdefault(os.path.basename(r['file']), {})
            if step_name == 'skymatch':
                d.update(sky_level=r['sky_level'], sky_method=r['sky_method'])
            else:
                d.update(outlier_px=r['outlier_px'],
                         outlier_frac=r['outlier_frac'],
                         do_not_use_frac=r['do_not_use_frac'])
    in_rows = []
    for r in inputs:
        row = {k: r[k] for k in ('index', 'visit_id', 'exposure', 'sca',
                                 'filename', 'x0', 'x1', 'y0', 'y1')}
        row.update(by_file.get(os.path.basename(r['path']), {}))
        in_rows.append(row)
    _write_csv(os.path.join(out_dir, 'rcal_inputs.csv'), in_rows)
    from romancal import __version__ as rc_version
    summary = write_l3_products(
        model, grid, out_dir, label, exps, members, inputs, tile=tile,
        bin_=bin_, png=png, display=display,
        header_extra={'RCALVER': (rc_version, 'romancal version')})
    run = dict(label=label, romancal=rc_version,
               roman_datamodels=_version('roman_datamodels'),
               stcal=_version('stcal'),
               crds_context_inputs=_crds_context(inputs[0]['path']),
               grid_mode=grid_mode, grid=[grid.nx, grid.ny],
               n_exposures=len(exps), n_inputs=len(inputs), steps=steps,
               on_disk=on_disk, fetch_seconds=round(t_fetch, 1),
               pipeline_seconds=info['seconds'], step_times=info['steps'],
               peak_gb=info['peak_gb'], coverage=summary['coverage'])
    model.close()
    if compare_to:
        try:
            run['compare'] = compare_mosaics(
                out_dir, compare_to, os.path.join(out_dir, COMPARE_DIR))
        except (ValueError, FileNotFoundError) as e:
            _log(f"--compare-to {compare_to}: {e}")
            run['compare'] = {'error': str(e)}
    run['minutes'] = round((time.perf_counter() - t0) / 60, 2)
    with open(os.path.join(out_dir, 'rcal_run.json'), 'w') as f:
        json.dump(run, f, indent=1, default=str)
    if own_inputs and not keep_inputs:
        shutil.rmtree(input_dir, ignore_errors=True)
    for p in os.listdir(out_dir):
        # The pipeline's own copies of the per-step products, if any.
        if p.endswith(('_flux.asdf', '_skymatch.asdf',
                       '_outlier_detection.asdf')):
            os.remove(os.path.join(out_dir, p))
    _log(f"{label}: done in {run['minutes']:.1f} min (romancal "
         f"{info['seconds'] / 60:.1f} min, peak RAM {info['peak_gb']:.2f} GB)")
    return dict(summary, **run)


def _version(mod):
    try:
        from importlib.metadata import version
        return version(mod)
    except Exception:
        return None


def _crds_context(path):
    """CRDS context the (first) input L2 file was calibrated with."""
    try:
        import roman_datamodels as rdm
        with rdm.open(path, lazy_load=True) as dm:
            return str(dm.meta.ref_file.crds.context)
    except Exception:
        return None


# ---------------------------------------------------------------------------
# Comparison with a roman-mosaic folder on the same grid
# ---------------------------------------------------------------------------

def _same_grid(a: MosaicGrid, b: MosaicGrid, tol_px=0.01) -> bool:
    if (a.nx, a.ny) != (b.nx, b.ny):
        return False
    x = np.array([0, a.nx - 1, 0, a.nx - 1, a.nx / 2])
    y = np.array([0, 0, a.ny - 1, a.ny - 1, a.ny / 2])
    ra, dec = a.wcs.wcs_pix2world(x, y, 0)
    xb, yb = b.to_pixel(ra, dec)
    return bool(np.max(np.hypot(xb - x, yb - y)) < tol_px)


def _load_full(prod: MosaicProducts, box):
    """(sci, nexp) of `box` at full resolution, from the tiles."""
    x0, x1, y0, y1 = box
    sci = np.full((y1 - y0, x1 - x0), np.nan, np.float32)
    nexp = np.zeros((y1 - y0, x1 - x0), np.int16)
    for f, tx, ty, tw, th in prod.tiles:
        ix0, ix1 = max(tx, x0), min(tx + tw, x1)
        iy0, iy1 = max(ty, y0), min(ty + th, y1)
        if ix1 <= ix0 or iy1 <= iy0:
            continue
        with fits.open(f, memmap=True) as hdul:
            sci[iy0 - y0:iy1 - y0, ix0 - x0:ix1 - x0] = _pixels(
                _sci_hdu(hdul))[iy0 - ty:iy1 - ty, ix0 - tx:ix1 - tx]
            if 'NEXP' in hdul:
                nexp[iy0 - y0:iy1 - y0, ix0 - x0:ix1 - x0] = _pixels(
                    hdul['NEXP'])[iy0 - ty:iy1 - ty, ix0 - tx:ix1 - tx]
            else:
                nexp[iy0 - y0:iy1 - y0, ix0 - x0:ix1 - x0] = np.isfinite(
                    sci[iy0 - y0:iy1 - y0, ix0 - x0:ix1 - x0])
    return sci, nexp


def _robust(v):
    v = v[np.isfinite(v)]
    if v.size == 0:
        return np.nan, np.nan
    med = float(np.median(v))
    return med, float(1.4826 * np.median(np.abs(v - med)))


APERTURES = ((4.0, 10.0, 15.0), (10.0, 15.0, 22.0))   # r, annulus in, out (px)
# Flux within 1.5 px / within 4 px above which a detection is a one- or
# two-pixel spike (cosmic ray, hot pixel), not a star (stars: ~0.6).
SPIKE_CONC = 0.85


def _centroid(im, x, y, half=3, iters=3):
    """First moment of the sky-subtracted (x, y) ± `half` px box, positive
    pixels only, re-centred `iters` times. The same estimator on both
    mosaics, so differences are what matters."""
    ny, nx = im.shape
    for _ in range(iters):
        xi, yi = int(round(x)), int(round(y))
        if not (half <= xi < nx - half and half <= yi < ny - half):
            return np.nan, np.nan
        c = im[yi - half:yi + half + 1, xi - half:xi + half + 1]
        c = np.where(np.isfinite(c) & (c > 0), c, 0.0)
        t = c.sum()
        if t <= 0:
            return np.nan, np.nan
        g = np.arange(-half, half + 1)
        x, y = xi + (c.sum(axis=0) * g).sum() / t, yi + (c.sum(axis=1) * g).sum() / t
    return float(x), float(y)


def _star_table(ref_img, other_img, ok, *, fwhm=2.0, nsigma=30.0,
                isolation=12.0, max_stars=3000):
    """Bright isolated point sources found in `ref_img` (sky-subtracted),
    measured the same way in both images: aperture fluxes (APERTURES: 4
    and 10 px radius, sky = annulus median), peak and a windowed centroid.
    Detections with nearly all their flux in one or two pixels (cosmic
    rays, hot pixels that one tool rejects and the other keeps) are
    flagged `spike` (concentration, flux within 1.5 px / within 4 px, above
    SPIKE_CONC); stars are kept within 4 MAD of the median concentration."""
    from photutils.aperture import (ApertureStats, CircularAnnulus,
                                    CircularAperture, aperture_photometry)
    from photutils.detection import DAOStarFinder
    from scipy.spatial import cKDTree

    _, rms = _robust(ref_img[ok])
    finder = DAOStarFinder(fwhm=fwhm, threshold=nsigma * rms,
                           exclude_border=True)
    tab = finder(np.where(ok, ref_img, 0.0))
    if tab is None or len(tab) == 0:
        return []
    x = np.asarray(tab['xcentroid'], float)
    y = np.asarray(tab['ycentroid'], float)
    flux = np.asarray(tab['flux'], float)
    nn = (cKDTree(np.c_[x, y]).query(np.c_[x, y], k=2)[0][:, 1]
          if len(x) > 1 else np.full(len(x), np.inf))
    ny, nx = ref_img.shape
    r_out = max(a[2] for a in APERTURES)
    keep = ((nn > isolation) & (x > r_out + 2) & (y > r_out + 2)
            & (x < nx - r_out - 3) & (y < ny - r_out - 3))
    idx = np.where(keep)[0]
    idx = idx[np.argsort(-flux[idx])][:max_stars]
    m = int(r_out) + 1
    good = [i for i in idx
            if ok[int(round(y[i])) - m:int(round(y[i])) + m + 1,
                  int(round(x[i])) - m:int(round(x[i])) + m + 1].all()]
    if not good:
        return []
    pos = np.c_[x[good], y[good]]

    def phot(im, r, r_in, r_out):
        sky = np.asarray(ApertureStats(
            im, CircularAnnulus(pos, r_in=r_in, r_out=r_out)).median)
        ap = CircularAperture(pos, r=r)
        f = np.asarray(aperture_photometry(im, ap)['aperture_sum'], float)
        return f - sky * ap.area, sky

    rows = [dict(x=round(float(px), 2), y=round(float(py), 2))
            for px, py in pos]
    for name, im in (('rm', ref_img), ('rc', other_img)):
        for r, r_in, r_o in APERTURES:
            f, sky = phot(im, r, r_in, r_o)
            for k, row in enumerate(rows):
                row[f'flux{r:g}_{name}'] = float(f[k])
            if r == APERTURES[0][0]:
                core = phot(im, 1.5, r_in, r_o)[0]
                for k, row in enumerate(rows):
                    xi, yi = int(round(pos[k, 0])), int(round(pos[k, 1]))
                    row[f'peak_{name}'] = float(
                        np.nanmax(im[yi - 1:yi + 2, xi - 1:xi + 2]) - sky[k])
                    row[f'conc_{name}'] = float(core[k] / f[k]) if f[k] > 0 else np.nan
                    cx, cy = _centroid(im - sky[k], pos[k, 0], pos[k, 1])
                    row[f'cx_{name}'], row[f'cy_{name}'] = cx, cy
    conc = np.array([r_['conc_rm'] for r_ in rows])
    med, mad = _robust(conc[conc < SPIKE_CONC])
    out = []
    for row, c in zip(rows, conc):
        row['spike'] = bool(np.isfinite(c) and c >= SPIKE_CONC)
        if not (np.isfinite(c) and (row['spike'] or abs(c - med) < 4 * mad)):
            continue
        for r, _, _ in APERTURES:
            f_rm, f_rc = row[f'flux{r:g}_rm'], row[f'flux{r:g}_rc']
            row[f'ratio{r:g}'] = float(f_rc / f_rm) if f_rm > 0 else np.nan
        row['dx'] = row['cx_rc'] - row['cx_rm']
        row['dy'] = row['cy_rc'] - row['cy_rm']
        out.append(row)
    return out


def compare_mosaics(rc_dir, rm_dir, out_dir, *, max_mpix=150.0) -> dict:
    """romancal mosaic `rc_dir` vs roman-mosaic folder `rm_dir` on the same
    grid: coverage, sky and noise, difference image, star photometry and
    centroids. Writes compare.json, compare_stars.csv and compare.png to
    `out_dir`; returns the summary."""
    from astropy.stats import sigma_clipped_stats
    rc, rm = MosaicProducts(rc_dir), MosaicProducts(rm_dir)
    if not (rc.has_pixels and rm.has_pixels):
        raise ValueError("both folders need full-resolution tiles")
    if not _same_grid(rc.grid, rm.grid):
        raise ValueError(
            f"{rc_dir} and {rm_dir} are not on the same grid; run both with "
            f"the same selection, --near/--radius, --pixel-scale and "
            f"--north-up, or one --grid-from")
    box = rc.whole()
    npix = (box[1] - box[0]) * (box[3] - box[2])
    if npix / 1e6 > max_mpix:
        raise ValueError(f"grid is {npix / 1e6:.0f} Mpx; compare a --near "
                         f"crop (limit {max_mpix:g} Mpx)")
    os.makedirs(out_dir, exist_ok=True)
    a, na = _load_full(rc, box)
    b, nb = _load_full(rm, box)
    ok = np.isfinite(a) & np.isfinite(b)
    res = {'grid': [rc.grid.nx, rc.grid.ny],
           'rc_dir': os.path.abspath(rc_dir), 'rm_dir': os.path.abspath(rm_dir),
           'rm_sky_mode': rm.sky, 'rm_sky0': rm.sky0,
           'covered_rc': int(np.isfinite(a).sum()),
           'covered_rm': int(np.isfinite(b).sum()),
           'covered_both': int(ok.sum()),
           'only_rm': int((np.isfinite(b) & ~np.isfinite(a)).sum()),
           'only_rc': int((np.isfinite(a) & ~np.isfinite(b)).sum())}
    if not ok.any():
        raise ValueError("the two mosaics share no covered pixel")
    # Sky and pixel noise on the common area (sigma-clipped).
    stats = {}
    for name, im in (('rc', a), ('rm', b)):
        m, med, sd = sigma_clipped_stats(im[ok][::max(1, ok.sum() // 4_000_000)],
                                         sigma=3.0, maxiters=10)
        stats[name] = (float(med), float(sd))
        res[f'sky_{name}'] = round(float(med), 6)
        res[f'noise_{name}'] = round(float(sd), 6)
    res['noise_ratio_rc_rm'] = round(stats['rc'][1] / stats['rm'][1], 4)
    a0, b0 = a - stats['rc'][0], b - stats['rm'][0]
    d = np.where(ok, a0 - b0, np.nan)
    sky_px = ok & (np.abs(b0) < 3 * stats['rm'][1])
    dm, ds = _robust(d[sky_px])
    res['diff_sky_median'] = round(dm, 6)
    res['diff_sky_rms'] = round(ds, 6)
    # Large-scale difference: 64-px block medians of the sky pixels.
    bs = 64
    ny, nx = d.shape

    def block_medians(im):
        blk = np.where(sky_px, im, np.nan)[:ny // bs * bs, :nx // bs * bs]
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)
            return np.nanmedian(blk.reshape(ny // bs, bs, nx // bs, bs),
                                axis=(1, 3))

    import warnings
    bmed = block_medians(d)
    # Flatness of each mosaic's own background (SCA steps, gradients).
    for name, im in (('rc', a0), ('rm', b0)):
        res[f'bkg_block64_rms_{name}'] = round(
            _robust(block_medians(im).ravel())[1], 6)
    res['diff_block64_rms'] = round(_robust(bmed.ravel())[1], 6)
    res['diff_block64_p2_p98'] = [round(float(v), 6) for v in
                                  np.nanpercentile(bmed, [2, 98])] \
        if np.isfinite(bmed).any() else None
    # Exposures per pixel: does romancal lose inputs (outlier-flagged
    # star cores, DQ) where roman-mosaic has them?
    both = ok & (nb > 0)
    res['nexp_lower_frac'] = round(float((na[both] < nb[both]).mean()), 5)
    res['nexp_higher_frac'] = round(float((na[both] > nb[both]).mean()), 5)
    found = _star_table(b0, a0, ok)
    _write_csv(os.path.join(out_dir, 'compare_stars.csv'), found)
    stars = [s for s in found if not s['spike']]
    spikes = [s for s in found if s['spike']]
    # One- or two-pixel spikes in roman-mosaic (no outlier rejection there):
    # how many romancal removed (less than a quarter of the flux left).
    res['spikes_rm'] = len(spikes)
    res['spikes_rm_gone_in_rc'] = sum(1 for s in spikes
                                      if s['flux4_rc'] < 0.25 * s['flux4_rm'])
    if stars:
        dx = np.array([s['dx'] for s in stars])
        dy = np.array([s['dy'] for s in stars])
        res['n_stars'] = len(stars)
        f4 = np.array([s['flux4_rm'] for s in stars])
        bright = f4 >= np.median(f4)
        for r_ap, _, _ in APERTURES:
            r = np.array([s[f'ratio{r_ap:g}'] for s in stars])
            res[f'flux_ratio_r{r_ap:g}_median'] = round(float(np.nanmedian(r)), 5)
            res[f'flux_ratio_r{r_ap:g}_rms'] = round(_robust(r)[1], 5)
            res[f'flux_ratio_r{r_ap:g}_bright_half'] = round(
                float(np.nanmedian(r[bright])), 5)
            res[f'flux_ratio_r{r_ap:g}_faint_half'] = round(
                float(np.nanmedian(r[~bright])), 5)
        cr = np.array([s['conc_rc'] / s['conc_rm'] for s in stars])
        res['concentration_ratio_median'] = round(float(np.nanmedian(cr)), 4)
        res['centroid_dx_median'] = round(float(np.nanmedian(dx)), 4)
        res['centroid_dy_median'] = round(float(np.nanmedian(dy)), 4)
        res['centroid_rms'] = round(float(np.hypot(_robust(dx)[1],
                                                   _robust(dy)[1])), 4)
        pr = np.array([s['peak_rc'] / s['peak_rm'] for s in stars
                       if s['peak_rm'] > 0])
        res['peak_ratio_median'] = round(float(np.median(pr)), 4)
        # Stars whose core pixel lost an exposure in romancal.
        lost = [s for s in stars
                if na[int(round(s['y'])), int(round(s['x']))]
                < nb[int(round(s['y'])), int(round(s['x']))]]
        res['stars_core_nexp_lower'] = len(lost)
    _compare_png(a0, b0, d, na, nb, stars, stats, res,
                 os.path.join(out_dir, 'compare.png'), rc.label)
    with open(os.path.join(out_dir, 'compare.json'), 'w') as f:
        json.dump(res, f, indent=1)
    _log("compare: " + ', '.join(f"{k}={v}" for k, v in res.items()
                                  if k not in ('rc_dir', 'rm_dir')))
    return res


def _compare_png(a0, b0, d, na, nb, stars, stats, res, path, label):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    ny, nx = a0.shape
    b = max(1, int(math.ceil(max(nx, ny) / 1500)))

    def binned(im):
        h, w = im.shape[0] // b * b, im.shape[1] // b * b
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)
            return np.nanmean(im[:h, :w].reshape(h // b, b, w // b, b),
                              axis=(1, 3))

    sd = stats['rm'][1]
    fig, ax = plt.subplots(2, 3, figsize=(16, 10.5))
    for k, (im, t) in enumerate(((b0, 'roman-mosaic (sky-subtracted)'),
                                 (a0, 'romancal MosaicPipeline'))):
        ax[0, k].imshow(np.arcsinh(binned(im) / sd), origin='lower',
                        cmap='gray', vmin=-1.5, vmax=6, interpolation='nearest')
        ax[0, k].set_title(f'{t}, bin {b}', fontsize=10)
    ax[0, 2].imshow(binned(d), origin='lower', cmap='RdBu_r',
                    vmin=-3 * sd / b, vmax=3 * sd / b, interpolation='nearest')
    ax[0, 2].set_title(f'romancal − roman-mosaic, ±3σ/{b} '
                       f'(σ = {sd:.2g} MJy/sr)', fontsize=10)
    dn = (na.astype(np.int16) - nb.astype(np.int16)).astype(float)
    dn[(na == 0) & (nb == 0)] = np.nan
    im = ax[1, 0].imshow(binned(dn), origin='lower', cmap='PuOr', vmin=-1,
                         vmax=1, interpolation='nearest')
    ax[1, 0].set_title('inputs per pixel: romancal − roman-mosaic', fontsize=10)
    fig.colorbar(im, ax=ax[1, 0], fraction=0.046)
    for a_ in ax[0].tolist() + [ax[1, 0]]:
        a_.set_xticks([])
        a_.set_yticks([])
    if stars:
        f = np.array([s['flux4_rm'] for s in stars])
        mag = -2.5 * np.log10(np.clip(f, 1e-30, None))
        allr = []
        for k, (r_ap, _, _) in enumerate(APERTURES):
            r = np.array([s[f'ratio{r_ap:g}'] for s in stars])
            allr.append(r)
            ax[1, 1].scatter(mag, r, s=6, alpha=0.6, color=f'C{k}',
                             label=f"r = {r_ap:g} px: median "
                                   f"{res[f'flux_ratio_r{r_ap:g}_median']:.4f}")
        ax[1, 1].axhline(1.0, color='k', lw=0.8)
        lo, hi = np.nanpercentile(np.concatenate(allr), [1, 99])
        pad = max(0.01, (hi - lo) * 0.2)
        ax[1, 1].set_ylim(lo - pad, hi + pad)
        ax[1, 1].legend(fontsize=9)
        ax[1, 1].set_xlabel('−2.5 log10(r = 4 px flux, roman-mosaic) [MJy/sr·px]')
        ax[1, 1].set_ylabel('aperture flux romancal / roman-mosaic')
        ax[1, 1].set_title(f"{len(stars)} isolated point sources", fontsize=10)
        dx = np.array([s['dx'] for s in stars])
        dy = np.array([s['dy'] for s in stars])
        ax[1, 2].scatter(dx, dy, s=6, alpha=0.6)
        ax[1, 2].axhline(0, color='k', lw=0.6)
        ax[1, 2].axvline(0, color='k', lw=0.6)
        lim = max(0.1, float(np.nanpercentile(np.hypot(dx, dy), 98)) * 1.2)
        ax[1, 2].set_xlim(-lim, lim)
        ax[1, 2].set_ylim(-lim, lim)
        ax[1, 2].set_aspect('equal')
        ax[1, 2].set_xlabel('Δx centroid (px)')
        ax[1, 2].set_ylabel('Δy centroid (px)')
        ax[1, 2].set_title(f"centroids romancal − roman-mosaic: median "
                           f"({res['centroid_dx_median']:+.3f}, "
                           f"{res['centroid_dy_median']:+.3f}) px", fontsize=10)
    fig.suptitle(f"{label}: noise ratio {res['noise_ratio_rc_rm']:.3f}, "
                 f"sky diff rms {res['diff_sky_rms']:.2g}, 64-px block rms "
                 f"{res['diff_block64_rms']:.2g} MJy/sr", fontsize=12)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)
    _log(f"wrote {path}")
    return path


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

@roman_cmdlog.logged('roman-rcal-mosaic')
def _cli():
    import argparse
    import warnings
    warnings.filterwarnings('ignore')

    from roman_fits import (_check_group_homogeneity, _dither_kwargs,
                            _group_exposures, _phot_output_root,
                            _resolve_exposure_keys, _select_groups)
    from roman_mast import (add_list_data_args, list_data_from_args,
                            parse_int_spec, print_summary)
    from roman_mosaic import add_display_args, display_from_args

    p = argparse.ArgumentParser(
        description="Mosaic Roman WFI L2 exposures from MAST with romancal's "
                    "own L3 pipeline (MosaicPipeline: flux, skymatch, "
                    "outlier_detection, resample), on roman-mosaic's grid, "
                    "and compare with roman-mosaic.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""\
Same selection and groups as roman-mosaic. The input SCA files that land on
the grid are downloaded (~130 MB each) and run through romancal's
MosaicPipeline with roman-mosaic's grid as the output WCS, so the two tools
can be compared pixel for pixel.

    <out-dir>/<label>/
        <label>_coadd.asdf           romancal L3 (MosaicModel)
        tiles/<label>_xNNyNN.fits    SCI (MJy/sr), ERR, NEXP, WHT
        <label>_binN.fits/.png       quick look; romancal.log; rcal_*.csv/json
        compare/                     --compare-to

Default <out-dir>: roman-phot's output root + <program>/rcal_mosaics/.

Examples:
  # One 1084 visit around one position, then the same with roman-mosaic,
  # then compare (same --near/--radius → same grid)
  roman-rcal-mosaic --program 1084 --filter F158 --pass 3 --group-by visit_id \\
      --groups 1 --near 264.4151 73.0640 --radius 2 --out-dir rc
  roman-mosaic --program 1084 --filter F158 --pass 3 --group-by visit_id \\
      --groups 1 --near 264.4151 73.0640 --radius 2 --out-dir rm
  roman-rcal-mosaic --compare rc/<label> rm/<label>

  # Or in one go
  roman-rcal-mosaic ... --compare-to rm/<label>

  # romancal settings: no outlier detection, pixfrac 0.8, its own grid
  roman-rcal-mosaic ... --no-outlier --pixfrac 0.8 --grid romancal
""")
    add_list_data_args(p)
    p.add_argument('--exposures', default=None,
                   help="Filename exposure numbers to keep ('1', '1-4').")
    p.add_argument('--scas', default=None,
                   help="Use only these input SCAs (e.g. '1-6').")
    p.add_argument('--group-by', default='dither', metavar='FIELDS',
                   help="As roman-mosaic (default 'dither'; 'none' = one "
                        "mosaic of everything selected).")
    p.add_argument('--dither-radius', type=float, default=600.0,
                   metavar='ARCSEC', help='As roman-mosaic (default 600").')
    p.add_argument('--dither-max-roll', type=float, default=1.0, metavar='DEG',
                   help='As roman-mosaic (default 1°).')
    p.add_argument('--groups', default=None,
                   help="Make only these groups ('1', '2-3'), numbered as "
                        "--list shows.")
    p.add_argument('--allow-mixed-filter', action='store_true',
                   help='Allow a group that spans several filters.')
    g = p.add_argument_group('Grid (as roman-mosaic, so the two compare)')
    g.add_argument('--grid', choices=('mosaic', 'romancal'), default='mosaic',
                   help="'mosaic' (default): roman-mosaic's grid, given to "
                        "romancal's resample as output_wcs. 'romancal': let "
                        "romancal pick (its default orientation, from the "
                        "inputs; rotation 0 with --north-up; covering every "
                        "input; "
                        "--near only selects the inputs).")
    g.add_argument('--pixel-scale', type=float, default=DEFAULT_PIXEL_SCALE,
                   metavar='ARCSEC', help='Output pixel scale (default 0.11).')
    g.add_argument('--north-up', action='store_true',
                   help="North-up grid (default: the first exposure's "
                        "detector axes, as roman-mosaic).")
    g.add_argument('--near', nargs=2, type=float, metavar=('RA', 'DEC'),
                   default=None,
                   help='Crop the grid to a box around this position (deg); '
                        'only input SCAs that reach it are downloaded.')
    g.add_argument('--radius', type=float, default=0.0, metavar='ARCMIN',
                   help='--near: half-width of the box (default: half an SCA).')
    g.add_argument('--grid-from', default=None, metavar='PATH',
                   help="A roman-mosaic --write-grid JSON to use as the grid.")
    g.add_argument('--max-mpix', type=float, default=400.0,
                   help='Refuse grids whose inputs reach more than this many '
                        'Mpx (default 400; the L3 model is held in memory, '
                        '~30 bytes/px).')
    r = p.add_argument_group('romancal MosaicPipeline settings')
    r.add_argument('--skymatch', default='match',
                   choices=('match', 'global', 'local', 'global+match', 'skip'),
                   help="skymatch skymethod (default 'match', romancal's "
                        "default: relative offsets, lowest input kept).")
    r.add_argument('--no-outlier', action='store_true',
                   help='Skip outlier_detection.')
    r.add_argument('--outlier-snr', default=None, metavar="'S1 S2'",
                   help="outlier_detection snr (romancal default '5.0 4.0').")
    r.add_argument('--outlier-scale', default=None, metavar="'A B'",
                   help="outlier_detection scale (romancal default '1.2 0.7').")
    r.add_argument('--outlier-maskpt', type=float, default=None,
                   help='outlier_detection maskpt (romancal default 0.7).')
    r.add_argument('--pixfrac', type=float, default=1.0,
                   help='Drizzle pixfrac for resample and outlier_detection '
                        '(default 1.0).')
    r.add_argument('--kernel', default='square',
                   choices=('square', 'turbo', 'point', 'gaussian', 'lanczos2',
                            'lanczos3'),
                   help='Drizzle kernel (default square).')
    r.add_argument('--weight-type', default='ivm',
                   choices=('ivm', 'exptime', 'ivm-sky'),
                   help='resample weight_type (default ivm).')
    r.add_argument('--good-bits', default=None, metavar='BITS',
                   help="DQ bits treated as good in resample and "
                        "outlier_detection (romancal default '~DO_NOT_USE', "
                        "which keeps HOT/WARM/DEAD/... pixels). 'mosaic' = "
                        "every bit but roman-mosaic's bad classes "
                        "(roman_fits.STACK_BAD_BITS).")
    r.add_argument('--catalog', action='store_true',
                   help="Also run source_catalog (L4 catalog + segmentation "
                        "map next to the coadd).")
    r.add_argument('--in-memory', action='store_true',
                   help='Keep every input model in RAM (default: on disk, '
                        'one at a time).')
    io = p.add_argument_group('Inputs and outputs')
    io.add_argument('--input-dir', default=None, metavar='DIR',
                    help='Download the input SCA files here and keep them '
                         '(files already there are reused). Default: '
                         '<out>/<label>/inputs, deleted after the run.')
    io.add_argument('--keep-inputs', action='store_true',
                    help='Keep the default inputs/ folder.')
    io.add_argument('--out-dir', default=None,
                    help="Root for the per-group folders (default: roman-phot's "
                         "output root + <program>/rcal_mosaics/).")
    io.add_argument('--workers', type=int, default=3,
                    help='Files downloading at once (default 3).')
    io.add_argument('--tile-size', type=int, default=4096, metavar='PX',
                    help='Full-resolution FITS tile size (default 4096).')
    io.add_argument('--bin', default='auto',
                    help="Block-average factor for the binned FITS and PNGs "
                         "('auto' keeps them under 8192 px).")
    io.add_argument('--no-png', action='store_true', help='Skip the PNGs.')
    io.add_argument('--compare-to', default=None, metavar='DIR',
                    help='A roman-mosaic folder on the same grid to compare '
                         'with (one group).')
    io.add_argument('--compare', nargs=2, default=None, metavar=('RCAL', 'MOSAIC'),
                    help='Only compare two finished folders (no MAST); '
                         'results go to RCAL/compare/.')
    io.add_argument('--list', action='store_true',
                    help='Show the groups and their members, download nothing.')
    io.add_argument('--max-rows', type=int, default=50,
                    help='Rows in the --list summary (default 50).')
    add_display_args(p, 'PNG display')
    args = p.parse_args()

    if args.compare:
        compare_mosaics(args.compare[0], args.compare[1],
                        os.path.join(args.compare[0], COMPARE_DIR))
        return
    bin_arg = str(args.bin).strip().lower()
    if bin_arg != 'auto' and not (bin_arg.isdigit() and int(bin_arg) >= 1):
        p.error(f"--bin must be 'auto' or a positive integer, got {args.bin!r}")
    args.sca_only = True
    res = list_data_from_args(args)
    if res.n_exposures == 0:
        print_summary(res, max_rows=args.max_rows)
        print("\nNo exposures match — nothing to mosaic.")
        return
    try:
        indices = _resolve_exposure_keys(res, args.exposures)
    except ValueError as e:
        p.error(str(e))
    exps = [res.select(i) for i in indices]
    gb = None if args.group_by.strip().lower() in ('', 'none') else [
        s.strip() for s in args.group_by.split(',') if s.strip()]
    try:
        groups = _select_groups(
            _group_exposures(exps, gb, **_dither_kwargs(args)), args.groups)
    except ValueError as e:
        p.error(str(e))
    scas = parse_int_spec(args.scas) if args.scas else None
    if args.list:
        print_summary(res, max_rows=args.max_rows)
        print(f"\nroman-rcal-mosaic: {len(exps)} exposure(s) → {len(groups)} "
              f"mosaic(s)" + (f" by {','.join(gb)}" if gb else ''))
        for k, label, members in groups:
            print(f"  {k}. {label}: {len(members)} exposure(s)")
        return
    if args.compare_to and len(groups) != 1:
        p.error(f'--compare-to takes one group; {len(groups)} selected '
                f'(pick one with --groups)')
    steps = step_options(
        skymatch=args.skymatch, outlier=not args.no_outlier,
        outlier_snr=args.outlier_snr, outlier_scale=args.outlier_scale,
        outlier_maskpt=args.outlier_maskpt, pixfrac=args.pixfrac,
        kernel=args.kernel, weight_type=args.weight_type,
        good_bits=args.good_bits, catalog=args.catalog,
        pixel_scale=args.pixel_scale if args.grid == 'romancal' else None,
        rotation=0.0 if args.grid == 'romancal' and args.north_up else None)
    display = display_from_args(args)
    failed, summaries = [], []
    for _k, label, members in groups:
        _check_group_homogeneity(members, label,
                                 allow_mixed_filter=args.allow_mixed_filter,
                                 reproject=True)
        name = f'{label}_n{len(members):02d}'
        if args.out_dir:
            out_dir = os.path.join(args.out_dir, name)
        else:
            first = members[0]
            program = (f'{first.program:05d}' if first.program is not None
                       else first.visit_id[:5])
            out_dir = os.path.join(_phot_output_root(quiet=True), program,
                                   'rcal_mosaics', name)
        try:
            summaries.append(make_rcal_mosaic(
                members, res.missions, out_dir, name, scas=scas,
                pixel_scale=args.pixel_scale, north_up=args.north_up,
                near=args.near, near_radius_arcmin=args.radius,
                grid_from=args.grid_from, grid_mode=args.grid,
                input_dir=args.input_dir, keep_inputs=args.keep_inputs,
                workers=args.workers, max_mpix=args.max_mpix, steps=steps,
                on_disk=not args.in_memory, tile=args.tile_size, bin_=bin_arg,
                png=not args.no_png, display=display,
                compare_to=args.compare_to))
        except (ValueError, RuntimeError) as e:
            _log(f"{name}: {e}")
            failed.append(name)
    for s in summaries:
        cov = s['coverage']
        print(f"{s['label']}: {s['grid'][0]}x{s['grid'][1]} px, "
              f"{s['n_inputs']} input SCAs, ≥2 inputs on "
              f"{100 * cov.get('frac_ge2', 0):.1f}%, romancal "
              f"{s['pipeline_seconds'] / 60:.1f} min, peak {s['peak_gb']:.2f} GB")
    if failed:
        _log(f"{len(failed)} of {len(groups)} mosaic(s) failed: "
             f"{', '.join(failed)}")
        sys.exit(1)


main = _cli

if __name__ == '__main__':
    _cli()
