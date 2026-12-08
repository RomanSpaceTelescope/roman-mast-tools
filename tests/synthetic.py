"""Synthetic Roman WFI L2 (`*_cal.asdf`) files for the offline tests.

Each file is a real `roman_datamodels` ImageModel: a flat sky, Gaussian
stars and a few small galaxies at fixed sky positions, Poisson-like noise,
a TAN gWCS at 0.11"/px, and the metadata the tools read (visit ID,
exposure, filter, SCA, times, pointing, MJy/sr conversion). The same star
list is used in every file, so dithered or repeated exposures see the same
sky. Files are small (default 512 x 512 px) so the tests stay fast.

    from synthetic import make_visit
    paths = make_visit(tmp_path, visit_id='0099901001001001001', exposures=[1, 2],
                       scas=[1, 2], filters=['F158'])
"""
from __future__ import annotations

import os
import zlib

import numpy as np

PIXSCALE = 0.11 / 3600.0          # degrees per pixel
RA0, DEC0 = 150.10, 2.20          # field center (COSMOS-like, nothing real)
SKY_MJYSR = 0.30                  # flat sky level, MJy/sr
CONV = 1.0                        # MJy/sr per DN/s (data are written in MJy/sr)


def sky_sources(n_stars=300, n_gal=50, seed=7, radius_deg=0.02):
    """Fixed list of sources around (RA0, DEC0): (ra, dec, flux, sigma_px)."""
    rng = np.random.default_rng(seed)
    n = n_stars + n_gal
    r = radius_deg * np.sqrt(rng.uniform(0, 1, n))
    t = rng.uniform(0, 2 * np.pi, n)
    ra = RA0 + r * np.cos(t) / np.cos(np.radians(DEC0))
    dec = DEC0 + r * np.sin(t)
    flux = 10 ** rng.uniform(1.3, 3.3, n)        # MJy/sr summed over the profile
    sig = np.r_[np.full(n_stars, 1.2), rng.uniform(2.5, 4.0, n_gal)]
    return ra, dec, flux, sig


def make_gwcs(ra, dec, shape, pa_deg=0.0):
    """A TAN gWCS centered on (ra, dec) with 0.11"/px, north up for pa 0."""
    from astropy import coordinates as coord
    from astropy import units as u
    from astropy.modeling import models
    from gwcs import coordinate_frames as cf
    from gwcs import wcs as gwcs_wcs

    ny, nx = shape
    t = np.radians(pa_deg)
    cd = PIXSCALE * np.array([[-np.cos(t), np.sin(t)], [np.sin(t), np.cos(t)]])
    det2sky = ((models.Shift(-(nx - 1) / 2) & models.Shift(-(ny - 1) / 2))
               | models.AffineTransformation2D(matrix=cd, translation=[0, 0])
               | models.Pix2Sky_TAN()
               | models.RotateNative2Celestial(ra, dec, 180.0))
    det = cf.Frame2D(name='detector', axes_names=('x', 'y'), unit=(u.pix, u.pix))
    sky = cf.CelestialFrame(reference_frame=coord.ICRS(), name='world',
                            unit=(u.deg, u.deg), axes_names=('lon', 'lat'))
    w = gwcs_wcs.WCS([(det, det2sky), (sky, None)])
    w.bounding_box = ((-0.5, nx - 0.5), (-0.5, ny - 0.5))
    return w


def render(w, shape, seed=0, sky=SKY_MJYSR, scale=1.0, pedestal=0.0, alpha=1.0,
           s_cal=100.0, noise=True):
    """Image of the fixed sources seen through gWCS `w`, and its error.

    `scale` multiplies every source (a throughput change); `pedestal` adds
    a uniform rate (an RCS lamp) and `alpha` applies a power-law count-rate
    non-linearity S = s_cal * (s / s_cal)**alpha to the total, as roman-lolo
    models it."""
    ny, nx = shape
    rng = np.random.default_rng(seed)
    img = np.full(shape, sky, dtype=np.float64)
    ra, dec, flux, sig = sky_sources()
    x, y = w.invert(ra, dec)
    yy, xx = np.mgrid[0:ny, 0:nx]
    for xi, yi, f, s in zip(x, y, flux, sig):
        if not (np.isfinite(xi) and -10 < xi < nx + 10 and -10 < yi < ny + 10):
            continue
        x0, x1 = max(int(xi) - 15, 0), min(int(xi) + 16, nx)
        y0, y1 = max(int(yi) - 15, 0), min(int(yi) + 16, ny)
        if x0 >= x1 or y0 >= y1:
            continue
        g = np.exp(-0.5 * ((xx[y0:y1, x0:x1] - xi) ** 2 + (yy[y0:y1, x0:x1] - yi) ** 2) / s ** 2)
        img[y0:y1, x0:x1] += scale * f * g / (2 * np.pi * s ** 2)
    img += pedestal
    if alpha != 1.0:
        img = s_cal * (np.clip(img, 1e-6, None) / s_cal) ** alpha
    err = np.sqrt(0.002 + 0.01 * np.clip(img, 0, None))
    if noise:
        img += rng.normal(0, 1, shape) * err
    return img.astype(np.float32), err.astype(np.float32)


def cal_name(visit_id, exposure, sca, filt):
    return f'r{visit_id}_{exposure:04d}_wfi{sca:02d}_{filt.lower()}_cal.asdf'


def make_cal(path, *, visit_id='0099901001001001001', exposure=1, sca=1,
             filt='F158', shape=(512, 512), offset_arcsec=(0.0, 0.0),
             start='2026-10-01T00:00:00', exptime=139.8, seed=None, scale=1.0,
             exposure_type='WFI_IMAGE', sky=SKY_MJYSR, pedestal=0.0, alpha=1.0,
             rcs=None):
    """Write one synthetic `_cal.asdf` file and return its path.

    SCAs are laid out side by side in RA without overlap, as on the real
    focal plane (SCAs 1 and 2 straddle the field center);
    `offset_arcsec` adds a dither (the pointing moves with it). `rcs` sets
    meta.rcs (e.g. {'active': True, 'led': '3', 'counts': 600}) for lamp-on
    files; see render() for `scale`, `pedestal` and `alpha`."""
    from astropy.time import Time, TimeDelta
    from roman_datamodels import datamodels as dm

    ny, nx = shape
    sca_shift = (sca - 1.5) * nx * PIXSCALE * 1.05      # SCAs 1 and 2 either side of RA0
    ra = RA0 + sca_shift / np.cos(np.radians(DEC0)) + offset_arcsec[0] / 3600 / np.cos(np.radians(DEC0))
    dec = DEC0 + offset_arcsec[1] / 3600
    w = make_gwcs(ra, dec, shape)
    seed = zlib.crc32(f"{visit_id}{exposure}{sca}{filt}".encode()) if seed is None else seed
    data, err = render(w, shape, seed=seed, scale=scale, sky=sky,
                       pedestal=pedestal, alpha=alpha)

    m = dm.ImageModel.create_fake_data(shape=shape)
    m.data = data
    m.err = err.astype(m.err.dtype)                      # float16 in the schema
    m.var_poisson = (err ** 2).astype(m.var_poisson.dtype)
    m.dq = np.zeros(shape, np.uint32)
    m.dq[5, 7] = 1                                # one flagged pixel
    meta = m.meta
    meta.wcs = w
    meta.instrument.detector = f'WFI{sca:02d}'
    meta.instrument.optical_element = filt.upper()
    t0 = Time(start, format='isot', scale='utc') + TimeDelta((exposure - 1) * 200.0, format='sec')
    meta.exposure.type = exposure_type
    meta.exposure.start_time = t0
    meta.exposure.end_time = t0 + TimeDelta(exptime, format='sec')
    meta.exposure.exposure_time = exptime
    meta.exposure.effective_exposure_time = exptime
    p = int(visit_id[0:5]); ep = int(visit_id[5:7]); ps = int(visit_id[7:10])
    seg = int(visit_id[10:13]); obs = int(visit_id[13:16]); vis = int(visit_id[16:19])
    o = meta.observation
    o.program, o.execution_plan, o['pass'], o.segment, o.observation, o.visit = p, ep, ps, seg, obs, vis
    o.exposure = exposure
    o.visit_id = visit_id
    o.observation_id = visit_id
    meta.pointing.ra_v1 = float(RA0 + offset_arcsec[0] / 3600 / np.cos(np.radians(DEC0)))
    meta.pointing.dec_v1 = float(DEC0 + offset_arcsec[1] / 3600)
    meta.pointing.pa_v3 = 0.0
    meta.pointing.target_ra = float(RA0)
    meta.pointing.target_dec = float(DEC0)
    meta.wcsinfo.ra_ref = float(ra)
    meta.wcsinfo.dec_ref = float(dec)
    meta.wcsinfo.roll_ref = 0.0
    meta.wcsinfo.v2_ref = 0.0
    meta.wcsinfo.v3_ref = 0.0
    meta.wcsinfo.v3yangle = 0.0
    meta.photometry.conversion_megajanskys = CONV
    meta.photometry.conversion_megajanskys_uncertainty = 0.0
    meta.photometry.pixel_area = (0.11 / 206265.0) ** 2
    meta.program.investigator_name = 'Synthetic'
    meta.program.title = 'Synthetic test data'
    meta.filename = os.path.basename(path)
    if rcs:
        for k, v in rcs.items():
            meta.rcs[k] = v
    m.save(path)
    return path


def make_visit(folder, *, visit_id='0099901001001001001', exposures=(1,), scas=(1,),
               filters=('F158',), shape=(512, 512), dithers=None, start='2026-10-01T00:00:00',
               **kwargs):
    """Write the cal files of one visit: every exposure x SCA x filter.
    `dithers` maps an exposure number to an (ra, dec) offset in arcsec."""
    os.makedirs(folder, exist_ok=True)
    paths = []
    for i, filt in enumerate(filters):
        for e in exposures:
            for s in scas:
                p = os.path.join(str(folder), cal_name(visit_id, e, s, filt))
                off = (dithers or {}).get(e, (0.0, 0.0))
                paths.append(make_cal(p, visit_id=visit_id, exposure=e, sca=s, filt=filt,
                                      shape=shape, offset_arcsec=off, start=start, **kwargs))
    return paths
