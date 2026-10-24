"""ePSF library: one effective PSF per filter, SCA and detector zone (3x3
grid), built once from chosen exposures and reused by roman-phot.

roman-phot's default ePSF is rebuilt from each exposure's own stars
(roman_epsf.epsf_for_sca): one ePSF per SCA, from at most 100 stars, and
nothing at all on sparse fields. A library is built from many exposures
(programs picked by the user), varies across the SCA, and can be added to
as more good data comes in.

Workflow:

  roman-phot ... --epsf-lib-add LIB      # save clean star stamps (any number of runs)
  roman-epsf-lib build LIB               # (re)build the ePSFs + fit report
  roman-phot ... --epsf-lib LIB          # detect + PSF-fit with the library

Library layout:

  LIB/stars/{FILTER}/sca{NN}/{exp_label}.fits   stamps from one exposure + SCA
  LIB/epsf/{FILTER}/sca{NN}.fits                 9 ePSFs (cube) + ZONES table
  LIB/report/{FILTER}_zones.csv                  fit quality per SCA zone
  LIB/report/{FILTER}_exposures.csv              fit quality per contributing exposure
  LIB/report/{FILTER}_epsf_grid.png              the ePSFs, 3x3 per SCA
  LIB/report/history.csv                         one row per (re)build

The star files are kept, so a rebuild uses every exposure collected so far
(or a subset: --programs, --exclude, --since, --until). Each stamp is the
background-subtracted image around a roman-phot ePSF star (stellar locus,
SNR >= 50, isolated, clean core) plus its weights (1/err, 0 where masked).
"""
import argparse
import datetime
import glob
import os
import sys
import warnings

import numpy as np

import roman_epsf
import roman_cmdlog

GRID_N = 3                 # zones per SCA axis: 3x3 = 9 ePSFs per SCA
STARS_PER_ZONE_ADD = 40    # stamps saved per zone per exposure (brightest)
LIB_MAX_STARS_ZONE = 200   # stars per zone in a build (interleaved over exposures)
LIB_MIN_STARS_ZONE = 15    # fewer: the zone gets the whole-SCA ePSF ('sca' source)
FIT_SNR_MIN = 50.0         # stars that enter the fit-quality metrics
FIT_RESID_HALF = 3         # residual stamp = the 7x7 fit box
# Discrepancy flags (fit-quality rows). resid_frac is the summed |median
# normalised residual| over the 7x7 box: the fraction of a star's flux the
# model gets systematically wrong (median over stars: one blend or cosmic
# ray in a zone made the mean 5x larger on 1043 SCA 09). chi2 values depend
# on how good the L2 err array is, so they are compared with the library's
# own build values.
STAR_RESID_OUTLIER = 0.15  # one star's summed |normalised residual|: an outlier above this
OUTLIER_VS_MEDIAN = 3.0    # ... and above this x its zone's median; dropped from a build
RESID_FLAG = 0.05          # 'resid_high' above this ...
RESID_FLAG_VS_LIB = 2.0    # ... and above this x the library's own value
CHI2_FLAG_VS_LIB = 2.0     # 'chi2_high': median chi2r above this x the library's
FEW_STARS = 5              # 'few_stars': metrics from fewer stars than this
FIT_CHUNK = 5000           # stars per fit_stamps pass (memory, not results)


# ---------------------------------------------------------------------------
# Zones and the position-dependent model
# ---------------------------------------------------------------------------

def zone_nodes(n):
    """Zone centres along one axis of an n-pixel detector (pixel coords)."""
    return (np.arange(GRID_N) + 0.5) * n / GRID_N


def zone_of(x, y, nx, ny):
    """Zone index 0..8 (row-major from the detector origin) of each (x, y)."""
    ix = np.clip((np.asarray(x, float) * GRID_N / nx).astype(int), 0, GRID_N - 1)
    iy = np.clip((np.asarray(y, float) * GRID_N / ny).astype(int), 0, GRID_N - 1)
    return iy * GRID_N + ix


class EPSFGrid:
    """9 ePSFs of one SCA on the zone-centre grid. `at(x, y)` returns the
    model for stars at (x, y), bilinearly interpolated between the four
    nearest zone ePSFs (held constant beyond the outer zone centres), in the
    form roman_epsf.psf_photometry expects: f(dx, dy) with one row per star."""

    def __init__(self, cube, oversampling, nx, ny, zones=None, meta=None, path=None):
        self.cube = np.asarray(cube, float)
        self.oversampling = int(oversampling)
        self.nx, self.ny = int(nx), int(ny)
        self.xn, self.yn = zone_nodes(self.nx), zone_nodes(self.ny)
        self.zones = zones
        self.meta = meta or {}
        self.path = path
        self._samplers = [roman_epsf.epsf_sampler(a, self.oversampling) for a in self.cube]

    def weights(self, x, y):
        """(n, 9) bilinear weights of the zone ePSFs at (x, y)."""
        fx = np.interp(np.asarray(x, float), self.xn, np.arange(GRID_N))
        fy = np.interp(np.asarray(y, float), self.yn, np.arange(GRID_N))
        i0 = np.clip(np.floor(fx).astype(int), 0, GRID_N - 2)
        j0 = np.clip(np.floor(fy).astype(int), 0, GRID_N - 2)
        tx, ty = fx - i0, fy - j0
        w = np.zeros((len(fx), GRID_N * GRID_N))
        r = np.arange(len(fx))
        for dj, di, wt in ((0, 0, (1 - tx) * (1 - ty)), (0, 1, tx * (1 - ty)),
                           (1, 0, (1 - tx) * ty), (1, 1, tx * ty)):
            np.add.at(w, (r, (j0 + dj) * GRID_N + i0 + di), wt)
        return w

    def at(self, x, y):
        w = self.weights(np.atleast_1d(x), np.atleast_1d(y))
        samplers = self._samplers

        def f(dx, dy):
            dx = np.asarray(dx, float)
            dy = np.broadcast_to(np.asarray(dy, float), dx.shape)
            out = np.zeros(dx.shape)
            for k in np.flatnonzero((w > 0).any(axis=0)):
                rows = w[:, k] > 0
                out[rows] += w[rows, k][:, None] * samplers[k](dx[rows], dy[rows])
            return out
        return f

    def centre(self):
        """The middle zone's oversampled ePSF."""
        return self.cube[GRID_N * GRID_N // 2]

    def native_kernel(self, half=4):
        """Middle-zone ePSF at native-pixel offsets (a star on a pixel
        centre), (2*half+1)^2, unit sum: the matched filter for detection."""
        k = np.arange(-half, half + 1, dtype=float)
        dx, dy = np.meshgrid(k, k)
        f = self._samplers[GRID_N * GRID_N // 2]
        ker = np.clip(f(dx, dy), 0, None)
        return ker / ker.sum()


def epsf_path(lib, filter_name, sca):
    return os.path.join(lib, 'epsf', str(filter_name).upper(), f'sca{int(sca):02d}.fits')


def load_grid(lib, filter_name, sca):
    """EPSFGrid for (filter, SCA) from library `lib`, or None if not built."""
    from astropy.io import fits
    from astropy.table import Table
    path = epsf_path(lib, filter_name, sca)
    if not os.path.exists(path):
        return None
    with fits.open(path) as hdul:
        h = hdul[0].header
        cube = np.asarray(hdul[0].data, float)
        zones = Table(hdul['ZONES'].data)
    return EPSFGrid(cube, h['OVERSAMP'], h['NX'], h['NY'], zones=zones,
                    meta=dict(h), path=path)


# ---------------------------------------------------------------------------
# Collecting stars (roman-phot --epsf-lib-add)
# ---------------------------------------------------------------------------

def collect_stars(merged, data_sub, err, bad, *, per_zone=STARS_PER_ZONE_ADD,
                  size=roman_epsf.EPSF_SIZE):
    """Stamps of the usable ePSF stars of one SCA (roman_epsf.select_epsf_stars,
    all of them), the `per_zone` brightest in each zone. Returns a dict
    (stamps, weights, table columns), or None when there are none."""
    idx = roman_epsf.select_epsf_stars(merged, bad, size=size, max_stars=None)
    if len(idx) == 0:
        return None
    ny, nx = data_sub.shape
    x = np.asarray(merged['x_centroid'], float)[idx]
    y = np.asarray(merged['y_centroid'], float)[idx]
    snr = np.asarray(merged['snr_est'], float)[idx]
    zone = zone_of(x, y, nx, ny)
    keep = np.zeros(len(idx), bool)
    for z in np.unique(zone):
        k = np.flatnonzero(zone == z)       # already brightest first
        keep[k[:per_zone]] = True
    x, y, snr, zone = x[keep], y[keep], snr[keep], zone[keep]
    half = size // 2
    x0 = np.round(x).astype(int) - half
    y0 = np.round(y).astype(int) - half
    stamps = np.empty((len(x), size, size), np.float32)
    weights = np.empty_like(stamps)
    for i in range(len(x)):
        sl = (slice(y0[i], y0[i] + size), slice(x0[i], x0[i] + size))
        d, e, b = data_sub[sl], err[sl], bad[sl]
        good = ~b & np.isfinite(d) & np.isfinite(e) & (e > 0)
        stamps[i] = np.where(good, d, 0.0)
        weights[i] = np.where(good, 1.0 / np.where(good, e, 1.0), 0.0)
    conc = (np.asarray(merged['concentration'], float)[idx][keep]
            if 'concentration' in merged.colnames else np.full(len(x), np.nan))
    return dict(stamps=stamps, weights=weights, x=x, y=y, x0=x0, y0=y0, snr=snr,
                zone=zone, concentration=conc, nx=nx, ny=ny)


def write_star_file(lib, stars, *, exp_label, filter_name, sca, detector=None,
                    start_time=None, version=None):
    """LIB/stars/{FILTER}/sca{NN}/{exp_label}.fits (overwritten if re-run)."""
    from astropy.io import fits
    from astropy.table import Table
    d = os.path.join(lib, 'stars', str(filter_name).upper(), f'sca{int(sca):02d}')
    os.makedirs(d, exist_ok=True)
    path = os.path.join(d, f'{exp_label}.fits')
    h = fits.Header()
    for k, v in (('EXPOSURE', exp_label), ('PROGRAM', str(exp_label)[:5]),
                 ('FILTER', str(filter_name).upper()), ('SCA', int(sca)),
                 ('DETECTOR', detector), ('DATE-OBS', None if start_time is None else str(start_time)),
                 ('NX', stars['nx']), ('NY', stars['ny']), ('NSTARS', len(stars['x'])),
                 ('ROMPHOT', version)):
        if v is not None:
            h[k] = v
    h['COMMENT'] = 'ePSF-library star stamps (roman-phot --epsf-lib-add); see roman_epsf_lib.'
    tab = Table({k: stars[k] for k in ('x', 'y', 'x0', 'y0', 'snr', 'zone', 'concentration')})
    hdul = fits.HDUList([fits.PrimaryHDU(header=h),
                         fits.ImageHDU(stars['stamps'], name='STAMPS'),
                         fits.ImageHDU(stars['weights'], name='WEIGHTS'),
                         fits.BinTableHDU(tab, name='STARS')])
    tmp = path + '.tmp'
    hdul.writeto(tmp, overwrite=True)
    os.replace(tmp, path)
    return path


def read_star_files(lib, filter_name, sca, *, programs=None, exclude=None,
                    since=None, until=None):
    """Every star file of (filter, SCA) that passes the selection, joined:
    (stamps, weights, table with exposure / program / date columns, nx, ny)."""
    from astropy.io import fits
    from astropy.table import Table, vstack
    files = sorted(glob.glob(os.path.join(lib, 'stars', str(filter_name).upper(),
                                          f'sca{int(sca):02d}', '*.fits')))
    stamps, weights, tabs, shape = [], [], [], None
    progs = None if not programs else {f'{int(p):05d}' for p in programs}
    for f in files:
        with fits.open(f) as hdul:
            h = hdul[0].header
            exp = h.get('EXPOSURE', os.path.basename(f)[:-5])
            date = str(h.get('DATE-OBS', ''))
            if progs is not None and str(h.get('PROGRAM', exp[:5])) not in progs:
                continue
            if exclude and any(exp.startswith(e) for e in exclude):
                continue
            if since and date and date[:10] < since:
                continue
            if until and date and date[:10] > until:
                continue
            if h.get('NSTARS', 0) == 0:
                continue
            if shape is None:
                shape = (h['NX'], h['NY'])
            t = Table(hdul['STARS'].data)
            t['exposure'] = exp
            t['program'] = str(h.get('PROGRAM', exp[:5]))
            t['date_obs'] = date
            stamps.append(np.asarray(hdul['STAMPS'].data, np.float32))
            weights.append(np.asarray(hdul['WEIGHTS'].data, np.float32))
            tabs.append(t)
    if not tabs:
        return None
    return (np.concatenate(stamps), np.concatenate(weights), vstack(tabs),
            shape[0], shape[1])


# ---------------------------------------------------------------------------
# Building
# ---------------------------------------------------------------------------

def _interleave(t, rows, n_max):
    """Up to n_max of `rows`, taking each exposure's brightest star in turn,
    so a new exposure counts as much as the old ones and no single bright
    exposure fills the zone."""
    exp = np.asarray(t['exposure'])[rows]
    snr = np.asarray(t['snr'], float)[rows]
    order = np.lexsort((-snr, exp))
    rows, exp = rows[order], exp[order]
    rank = np.zeros(len(rows), int)
    for e in np.unique(exp):
        k = np.flatnonzero(exp == e)
        rank[k] = np.arange(len(k))
    pick = np.lexsort((-np.asarray(t['snr'], float)[rows], rank))[:n_max]
    return rows[pick]


def _epsf_stars(stamps, weights, t, rows):
    from photutils.psf import EPSFStar, EPSFStars
    # id_label: EPSFBuilder names the stars it drops by it (and crashes on
    # None when one fails to fit).
    out = []
    for i in rows:
        xc = float(t['x'][i] - t['x0'][i])
        yc = float(t['y'][i] - t['y0'][i])
        out.append(EPSFStar(np.asarray(stamps[i], float), weights=np.asarray(weights[i], float),
                            cutout_center=(xc, yc), origin=(int(t['x0'][i]), int(t['y0'][i])),
                            id_label=int(i) + 1))
    return EPSFStars(out)


def build_sca(lib, filter_name, sca, *, max_stars=LIB_MAX_STARS_ZONE,
              min_stars=LIB_MIN_STARS_ZONE, oversampling=None,
              maxiters=roman_epsf.EPSF_MAXITERS, smoothing='quartic', out=None,
              reject=None, zone_smooth=0.0, quiet=False, **select):
    """Build and write the 9 zone ePSFs of one (filter, SCA). Returns
    (zone_rows, exposure_rows) for the report, or None if no stars.
    `out`: write the ePSFs under out/epsf instead of lib/epsf (the stars
    still come from lib), so builds with other options sit side by side.
    `reject`: also drop the stars that carry any of these
    roman_epsf_compare.star_flags flags under the first model ('neighbour',
    'core_hit', 'masked_core'; 'outlier' is always applied).
    `zone_smooth` > 0: each zone ePSF becomes the whole-SCA ePSF from up to
    9 x max_stars stars plus the zone's own difference from it smoothed by a
    Gaussian of this many oversampled cells. The zones keep their shape
    (position dependence) but lose most of their noise, which on 1059 F158
    set the star-to-star flux scatter (issue #182)."""
    from astropy.io import fits
    from astropy.table import Table
    got = read_star_files(lib, filter_name, sca, **select)
    if got is None:
        return None
    stamps, weights, t, nx, ny = got
    n = len(t)
    if n < roman_epsf.EPSF_MIN_STARS:
        if not quiet:
            print(f'[epsf-lib] {filter_name} SCA {sca:02d}: only {n} stars, skipped',
                  file=sys.stderr)
        return None
    zone = zone_of(t['x'], t['y'], nx, ny)
    counts = np.bincount(zone, minlength=GRID_N ** 2)
    use = {z: _interleave(t, np.flatnonzero(zone == z), max_stars)
           for z in range(GRID_N ** 2)}
    full = [z for z in use if len(use[z]) >= min_stars]
    n_typ = int(np.median([len(use[z]) for z in full])) if full else n
    os_ = oversampling or roman_epsf.auto_oversampling(n_typ)
    sca_rows = _interleave(t, np.arange(n), max_stars)
    def _build(use, sca_rows, only=None, prev=None):
        cube, info_z, src = ([], [], []) if prev is None else (list(prev[0]), list(prev[1]), list(prev[2]))
        sca_epsf = None
        for z in range(GRID_N ** 2):
            if only is not None and z not in only:
                continue
            rows = use[z]
            if len(rows) < min_stars:
                if sca_epsf is None:
                    sca_epsf = roman_epsf.build_epsf_from_stars(
                        _epsf_stars(stamps, weights, t, sca_rows), oversampling=os_,
                        maxiters=maxiters, smoothing_kernel=smoothing)
                arr, info, s = sca_epsf[0], sca_epsf[1], 'sca'
            else:
                arr, info = roman_epsf.build_epsf_from_stars(
                    _epsf_stars(stamps, weights, t, rows), oversampling=os_, maxiters=maxiters,
                    smoothing_kernel=smoothing)
                s = 'zone'
            if prev is None:
                cube.append(arr), info_z.append(info), src.append(s)
            else:
                cube[z], info_z[z], src[z] = arr, info, s
        return cube, info_z, src

    cube, info_z, src = _build(use, sca_rows)
    fitq = fit_stamps(EPSFGrid(np.array(cube), os_, nx, ny), stamps, weights, t)
    # One rejection pass: stars the first model fits much worse than their
    # zone's other stars (blends, cosmic rays, compact galaxies on the locus)
    # are dropped and the zones that used them rebuilt.
    sr = fitq['star_resid']
    bad = np.zeros(n, bool)
    for z in range(GRID_N ** 2):
        m = zone == z
        if m.any() and np.isfinite(sr[m]).any():
            lim = max(STAR_RESID_OUTLIER, OUTLIER_VS_MEDIAN * np.nanmedian(sr[m]))
            bad |= m & (sr > lim)
    if reject:
        import roman_epsf_compare
        fl, _ = roman_epsf_compare.star_flags(
            roman_epsf_compare.fit_model(roman_epsf_compare._Grid(EPSFGrid(np.array(cube), os_, nx, ny)),
                                         stamps, weights, t),
            stamps, weights, t, nx, ny)
        want = set(reject)
        bad |= np.array([bool(want & set(f.split(','))) for f in fl])
    redo = set()
    if bad.any():
        good = np.flatnonzero(~bad)
        new_use = {z: _interleave(t, good[zone[good] == z], max_stars) for z in use}
        redo = {z for z in use if bad[use[z]].any()}
        if bad[sca_rows].any():
            sca_rows = _interleave(t, good, max_stars)
            redo |= {z for z in use if len(new_use[z]) < min_stars}
        use = new_use
        cube, info_z, src = _build(use, sca_rows, only=redo, prev=(cube, info_z, src))
        fitq = fit_stamps(EPSFGrid(np.array(cube), os_, nx, ny), stamps, weights, t)
    n_mean = 0
    if zone_smooth and zone_smooth > 0:
        from scipy.ndimage import gaussian_filter
        rows_all = _interleave(t, np.flatnonzero(~bad), GRID_N ** 2 * max_stars)
        mean_arr, _ = roman_epsf.build_epsf_from_stars(
            _epsf_stars(stamps, weights, t, rows_all), oversampling=os_, maxiters=maxiters,
            smoothing_kernel=smoothing)
        n_mean = len(rows_all)
        for z in range(GRID_N ** 2):
            a = mean_arr + gaussian_filter(np.asarray(cube[z], float) - mean_arr, zone_smooth)
            cube[z] = a / a.sum() * os_ ** 2
            info_z[z] = dict(info_z[z], **roman_epsf.epsf_metrics(cube[z], os_))
        fitq = fit_stamps(EPSFGrid(np.array(cube), os_, nx, ny), stamps, weights, t)
    cube = np.array(cube)
    xn, yn = zone_nodes(nx), zone_nodes(ny)
    zones = Table()
    zones['zone'] = np.arange(GRID_N ** 2)
    zones['x_node'] = np.tile(xn, GRID_N)
    zones['y_node'] = np.repeat(yn, GRID_N)
    zones['source'] = src
    zones['n_available'] = counts
    zones['n_stars'] = [i['n_stars'] for i in info_z]
    zones['n_rejected'] = [int((bad & (zone == z)).sum()) for z in range(GRID_N ** 2)]
    zones['n_exposures'] = [len(set(np.asarray(t['exposure'])[use[z]])) for z in range(GRID_N ** 2)]
    for k in ('fwhm_pix', 'ee50_pix', 'ee80_pix', 'ellipticity', 'theta_deg'):
        zones[k] = [i[k] for i in info_z]
    # Quality from the stars the ePSFs were built from (rejected ones left out).
    use_all = fitq['use']
    fitq['use'] = use_all & ~bad
    zq = quality_by(fitq, zone)
    for k in ('n_fit', 'chi2r_med', 'resid_frac', 'core_resid'):
        zones[k] = [zq.get(z, {}).get(k, np.nan) for z in range(GRID_N ** 2)]
    exps = sorted(set(t['exposure']))
    h = fits.Header()
    for k, v in (('FILTER', str(filter_name).upper()), ('SCA', int(sca)),
                 ('OVERSAMP', os_), ('NX', nx), ('NY', ny), ('GRIDN', GRID_N),
                 ('NSTARS', int(sum(len(use[z]) for z in use))), ('NEXP', len(exps)),
                 ('MAXITERS', int(maxiters)), ('SMOOTH', str(smoothing)),
                 ('ZSMOOTH', float(zone_smooth or 0)), ('NMEAN', int(n_mean)),
                 ('PROGRAMS', ','.join(sorted(set(t['program'])))),
                 ('BUILT', datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%S'))):
        h[k] = v
    h['COMMENT'] = 'Cube: one oversampled ePSF per zone (row-major, 3x3 over the SCA);'
    h['COMMENT'] = 'each sums to OVERSAMP**2. ZONES: node positions, stars, fit quality.'
    h['COMMENT'] = 'EXPOSURES: the exposures the stars came from.'
    out = epsf_path(out or lib, filter_name, sca)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    fits.HDUList([fits.PrimaryHDU(cube.astype(np.float32), header=h),
                  fits.BinTableHDU(zones, name='ZONES'),
                  fits.BinTableHDU(Table(dict(exposure=exps)), name='EXPOSURES')]
                 ).writeto(out + '.tmp', overwrite=True, output_verify='silentfix')
    os.replace(out + '.tmp', out)
    # Per contributing exposure: does the library fit its stars as well as
    # the others'? A focus change or a bad exposure stands out here.
    eq = quality_by(dict(fitq, use=use_all), np.asarray(t['exposure']))
    exp_rows = []
    for e in exps:
        q = eq.get(e, {})
        r = dict(filter=str(filter_name).upper(), sca=int(sca), exposure=e,
                 n_stars=int((t['exposure'] == e).sum()), **q)
        exp_rows.append(r)
    med_rf = np.nanmedian([r.get('resid_frac', np.nan) for r in exp_rows])
    for r in exp_rows:
        rf = r.get('resid_frac', np.nan)
        r['flag'] = ('few_stars' if r.get('n_fit', 0) < FEW_STARS else
                     'resid_high' if rf > max(RESID_FLAG, RESID_FLAG_VS_LIB * med_rf) else '')
    zone_rows = []
    for row in zones:
        r = {k: (row[k].item() if hasattr(row[k], 'item') else row[k]) for k in zones.colnames}
        r = dict(filter=str(filter_name).upper(), sca=int(sca), oversampling=os_, **r)
        r['flag'] = ('sca_fallback' if r['source'] == 'sca' else
                     'few_stars' if (r['n_fit'] or 0) < FEW_STARS else
                     'resid_high' if r['resid_frac'] > RESID_FLAG else '')
        zone_rows.append(r)
    if not quiet:
        print(f'[epsf-lib] {filter_name} SCA {sca:02d}: {n} stars from {len(exps)} exposure(s), '
              f'os={os_}, zones {"".join("Z" if s == "zone" else "." for s in src)}, '
              f'{int(bad.sum())} rejected, '
              f'EE50 {np.nanmedian(zones["ee50_pix"]):.2f} px, '
              f'resid {np.nanmedian(zones["resid_frac"]):.3f} -> {out}', file=sys.stderr)
    rej_rows = [dict(filter=str(filter_name).upper(), sca=int(sca), exposure=str(t['exposure'][i]),
                     x=float(t['x'][i]), y=float(t['y'][i]), zone=int(zone[i]),
                     snr=float(t['snr'][i]), star_resid=float(sr[i]),
                     chi2r=float(fitq['chi2r'][i])) for i in np.flatnonzero(bad)]
    return zone_rows, exp_rows, (cube, os_, zones), rej_rows


# ---------------------------------------------------------------------------
# Fit quality (build report and roman-phot runs)
# ---------------------------------------------------------------------------

def residual_stamps(data_sub, err, mask, x_fit, y_fit, flux, psf, half=FIT_RESID_HALF):
    """(data - flux * model) / flux in the (2*half+1)^2 box around the
    rounded fitted position; masked / off-detector pixels are NaN. `psf` is
    bound to the stars (EPSFGrid.at, or epsf_sampler)."""
    ny, nx = data_sub.shape
    k = np.arange(-half, half + 1)
    oy, ox = (a.ravel() for a in np.meshgrid(k, k, indexing='ij'))
    px = np.round(x_fit).astype(int)[:, None] + ox[None, :]
    py = np.round(y_fit).astype(int)[:, None] + oy[None, :]
    inside = (px >= 0) & (px < nx) & (py >= 0) & (py < ny)
    pxc, pyc = np.clip(px, 0, nx - 1), np.clip(py, 0, ny - 1)
    d = data_sub[pyc, pxc].astype(float)
    good = inside & ~mask[pyc, pxc] & np.isfinite(d)
    if err is not None:
        good &= np.isfinite(err[pyc, pxc])
    model = flux[:, None] * psf(px - x_fit[:, None], py - y_fit[:, None])
    with np.errstate(invalid='ignore', divide='ignore'):
        r = np.where(good, (d - model) / flux[:, None], np.nan)
    return r.reshape(len(x_fit), 2 * half + 1, 2 * half + 1)


def quality_by(fitq, key):
    """Fit metrics grouped by `key` (zone or exposure): n_fit, chi2r_med,
    resid_frac (sum over the box of |median normalised residual|), core_resid
    (the median residual in the central pixel: > 0 the model is too broad
    for these stars, < 0 too sharp), n_outlier (stars whose own summed
    |residual| > STAR_RESID_OUTLIER: blends, cosmic rays, galaxies),
    dx_med / dy_med (fitted - catalogue)."""
    out = {}
    if fitq is None or len(fitq['chi2r']) == 0:
        return out
    key = np.asarray(key)
    for g in np.unique(key[fitq['use']]):
        m = fitq['use'] & (key == g)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)
            R = np.nanmedian(fitq['resid'][m], axis=0)
        h = R.shape[0] // 2
        out[g.item() if hasattr(g, 'item') else g] = dict(
            n_fit=int(m.sum()),
            chi2r_med=float(np.nanmedian(fitq['chi2r'][m])),
            resid_frac=float(np.nansum(np.abs(R))),
            core_resid=float(R[h, h]),
            n_outlier=int((fitq['star_resid'][m] > STAR_RESID_OUTLIER).sum()),
            dx_med=float(np.nanmedian(fitq['dx'][m])),
            dy_med=float(np.nanmedian(fitq['dy'][m])))
    return out


def fit_stamps(grid, stamps, weights, t, chunk=FIT_CHUNK):
    """Fit the library model to every library star (in its own stamp, the
    7x7 box of roman-phot's fit) and keep chi2r and residual stamps.
    Each star is fitted on its own, so `chunk` stars at a time give the
    same numbers with bounded memory (all at once: ~35 kB per star, 3 GB
    for 80k stars)."""
    n = len(stamps)
    parts = [_fit_stamps_chunk(grid, stamps[i:i + chunk], weights[i:i + chunk], t[i:i + chunk])
             for i in range(0, n, chunk)]
    if len(parts) == 1:
        return parts[0]
    return {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}


def _fit_stamps_chunk(grid, stamps, weights, t):
    n, s, _ = stamps.shape
    # Stamps side by side in one strip image; the model is evaluated at each
    # star's detector position.
    img = np.transpose(stamps, (1, 0, 2)).reshape(s, n * s).astype(float)
    w = np.transpose(weights, (1, 0, 2)).reshape(s, n * s).astype(float)
    mask = ~(w > 0)
    err = np.where(mask, np.inf, 1.0 / np.where(mask, 1.0, w))
    xd, yd = np.asarray(t['x'], float), np.asarray(t['y'], float)
    xs = np.arange(n) * s + (xd - np.asarray(t['x0']))
    ys = yd - np.asarray(t['y0'])
    psf = grid.at(xd, yd)
    r = roman_epsf._fit_box(img, err, mask, xs, ys, None, None, psf,
                            roman_epsf.PSF_FIT_HALF, False)
    use = r['ok'] & (r['flux'] > 0) & (np.asarray(t['snr'], float) >= FIT_SNR_MIN)
    flux = np.where(use, r['flux'], np.nan)
    resid = residual_stamps(img, None, mask, r['x'], r['y'], flux, psf)
    return dict(chi2r=r['chi2r'], resid=resid, use=use, star_resid=_star_resid(resid, use),
                dx=r['x'] - xs, dy=r['y'] - ys)


def _star_resid(resid, use):
    """Each star's summed |normalised residual| over the box (NaN if unused)."""
    return np.where(use, np.nansum(np.abs(resid), axis=(1, 2)), np.nan)


def fit_quality_rows(data_sub, err, mask, fit, x_cat, y_cat, snr, *, psf, lib_zones=None):
    """Fit-quality rows (one per zone, then zone -1 = the whole SCA) for one
    SCA of a roman-phot run, from
    the point-source ePSF fit `fit` (roman_epsf.psf_photometry output).
    Stars: SNR >= FIT_SNR_MIN, fitted in the 7x7 box with < 1 % masked.
    `psf` binds the model to stars (EPSFGrid.at or a fixed sampler).
    `lib_zones` (library ZONES table) adds the library's own build values and
    the flags that compare against them."""
    ny, nx = data_sub.shape
    x, y, flux = np.asarray(fit['x'], float), np.asarray(fit['y'], float), np.asarray(fit['flux'], float)
    use = (fit['ok'] & (flux > 0) & (np.asarray(snr, float) >= FIT_SNR_MIN)
           & (fit['masked'] < 0.01) & (fit['box'] == 2 * roman_epsf.PSF_FIT_HALF + 1))
    zone = zone_of(x_cat, y_cat, nx, ny)
    k = np.flatnonzero(use)
    resid = np.full((len(x), 2 * FIT_RESID_HALF + 1, 2 * FIT_RESID_HALF + 1), np.nan)
    if len(k):
        resid[k] = residual_stamps(data_sub, err, mask, x[k], y[k], flux[k], psf(x[k], y[k]))
    fitq = dict(chi2r=np.asarray(fit['chi2r'], float), resid=resid, use=use,
                star_resid=_star_resid(resid, use),
                dx=x - np.asarray(x_cat, float), dy=y - np.asarray(y_cat, float))
    q = quality_by(fitq, zone)
    q[-1] = quality_by(fitq, np.zeros(len(x), int)).get(0, {})
    rows = []
    for z in list(range(GRID_N ** 2)) + [-1]:
        whole = z < 0
        r = dict(zone=z, x_node=nx / 2 if whole else float(zone_nodes(nx)[z % GRID_N]),
                 y_node=ny / 2 if whole else float(zone_nodes(ny)[z // GRID_N]),
                 n_fit=0, chi2r_med=np.nan, resid_frac=np.nan, core_resid=np.nan,
                 n_outlier=0, dx_med=np.nan, dy_med=np.nan)
        r.update(q.get(z, {}))
        lib_chi2 = lib_rf = np.nan
        if lib_zones is not None:
            zz = slice(None) if whole else z
            lib_chi2 = float(np.nanmedian(np.atleast_1d(lib_zones['chi2r_med'][zz])))
            lib_rf = float(np.nanmedian(np.atleast_1d(lib_zones['resid_frac'][zz])))
        r['lib_chi2r_med'], r['lib_resid_frac'] = lib_chi2, lib_rf
        r['flag'] = flag_row(r['n_fit'], r['chi2r_med'], r['resid_frac'], lib_chi2, lib_rf)
        rows.append(r)
    return rows


def flag_row(n_fit, chi2r, resid_frac, lib_chi2=np.nan, lib_rf=np.nan):
    """'' (fine), 'few_stars', 'resid_high' or 'chi2_high' (comma-joined)."""
    if n_fit < FEW_STARS:
        return 'few_stars'
    flags = []
    rf_lim = RESID_FLAG if not np.isfinite(lib_rf) else max(RESID_FLAG, RESID_FLAG_VS_LIB * lib_rf)
    if np.isfinite(resid_frac) and resid_frac > rf_lim:
        flags.append('resid_high')
    if np.isfinite(lib_chi2) and np.isfinite(chi2r) and chi2r > CHI2_FLAG_VS_LIB * lib_chi2:
        flags.append('chi2_high')
    return ','.join(flags)


# ---------------------------------------------------------------------------
# Report plot
# ---------------------------------------------------------------------------

def plot_library(built, out_path, *, title=None):
    """The library's ePSFs, one 3x3 block per SCA (detector orientation,
    zone 0 bottom-left), log stretch, EE50 and flag on each tile."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    scas = sorted(built)
    if not scas:
        return
    ncol = min(6, len(scas))
    nrow = int(np.ceil(len(scas) / ncol))
    blk_w, blk_h, head = 2.3, 2.6, 0.55          # inches
    W, H = blk_w * ncol, blk_h * nrow + head
    fig = plt.figure(figsize=(W, H), facecolor='#1a1a1a')
    peak = max(c.max() for c, _, _ in built.values())
    norm = LogNorm(vmin=peak * 1e-4, vmax=peak)
    tile = 0.68                                   # inches per zone tile
    for i, sca in enumerate(scas):
        cube, os_, zones = built[sca]
        col, row = i % ncol, i // ncol
        bx = col * blk_w + (blk_w - 3 * tile) / 2
        by = H - head - (row + 1) * blk_h + 0.1   # block bottom
        for z in range(GRID_N ** 2):
            iz, jz = z % GRID_N, z // GRID_N
            ax = fig.add_axes([(bx + iz * tile) / W, (by + jz * tile) / H,
                               0.97 * tile / W, 0.97 * tile / H])
            c = cube[z].shape[0] // 2
            r = 6 * os_
            ax.imshow(np.clip(cube[z][c - r:c + r + 1, c - r:c + r + 1], peak * 1e-4, None),
                      origin='lower', cmap='inferno', norm=norm, interpolation='nearest')
            ax.set_xticks([]); ax.set_yticks([])
            src = zones['source'][z]
            ax.text(0.04, 0.96, f"{zones['ee50_pix'][z]:.2f}", transform=ax.transAxes,
                    color='white' if src == 'zone' else '#ff8080', fontsize=6, va='top')
            for sp in ax.spines.values():
                sp.set_color('#555555')
        n_used = int(np.sum(zones['n_stars'][zones['source'] == 'zone']))
        fig.text((col + 0.5) * blk_w / W, (by + 3 * tile + 0.08) / H,
                 f'SCA {sca:02d}  N={n_used}', color='#cccccc', ha='center', va='bottom',
                 fontsize=8)
    fig.text(0.5, 1 - 0.1 / H, title or 'ePSF library', color='white', ha='center',
             va='top', fontsize=10)
    fig.text(0.5, 1 - 0.32 / H, 'EE50 (px) per zone; zone 0 bottom-left (detector x right, '
             'y up); red = whole-SCA fallback; central 13x13 px, log stretch',
             color='#aaaaaa', ha='center', va='top', fontsize=6.5)
    fig.savefig(out_path, dpi=150, facecolor=fig.get_facecolor())
    plt.close(fig)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def _write_csv(rows, path, append=False):
    from astropy.table import Table
    if not rows:
        return
    t = Table(rows=rows, names=list(rows[0].keys()))
    if append and os.path.exists(path):
        from astropy.table import vstack
        old = Table.read(path, format='ascii.csv')
        t = vstack([old, t])
    t.write(path, format='ascii.csv', overwrite=True)


def build_tasks(lib, *, filters=None, scas=None):
    """The (filter, SCA) pairs of `lib` that have star files (or the subset
    given), in build order. Each one builds on its own."""
    sdir = os.path.join(lib, 'stars')
    fl = sorted(os.listdir(sdir)) if os.path.isdir(sdir) else []
    if filters:
        fl = [f for f in fl if f in {x.upper() for x in filters}]
    tasks = []
    for f in fl:
        for d in sorted(glob.glob(os.path.join(sdir, f, 'sca*'))):
            sca = int(os.path.basename(d)[3:])
            if scas and sca not in scas:
                continue
            tasks.append((f, sca))
    return tasks


def history_row(filter_name, sca, result, kw):
    """history.csv row for one built (filter, SCA)."""
    zones = result[2][2]
    return dict(built_utc=datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%S'),
                filter=filter_name, sca=sca, n_stars=int(sum(zones['n_stars'][zones['source'] == 'zone'])),
                n_exposures=len(result[1]),
                n_zone_fallback=int((zones['source'] == 'sca').sum()),
                options=' '.join(f'{k}={v}' for k, v in kw.items() if v))


def write_report(lib, filter_name, results, *, quiet=False):
    """LIB/report/{FILTER}_zones|exposures|rejected.csv + _epsf_grid.png
    from build_sca results [(sca, result), ...]. Returns {sca: (cube, os, zones)}."""
    rdir = os.path.join(lib, 'report')
    os.makedirs(rdir, exist_ok=True)
    f = filter_name
    zone_rows, exp_rows, rej_rows, built = [], [], [], {}
    for sca, r in results:
        zone_rows += r[0]
        exp_rows += r[1]
        rej_rows += r[3]
        built[sca] = r[2]
    if not built:
        return built
    _write_csv(zone_rows, os.path.join(rdir, f'{f}_zones.csv'))
    _write_csv(exp_rows, os.path.join(rdir, f'{f}_exposures.csv'))
    _write_csv(rej_rows, os.path.join(rdir, f'{f}_rejected.csv'))
    png = os.path.join(rdir, f'{f}_epsf_grid.png')
    plot_library(built, png, title=f'ePSF library {f}')
    if not quiet:
        nflag = sum(1 for r in exp_rows if r['flag'] == 'resid_high')
        print(f'[epsf-lib] {f}: {len(built)} SCA(s); {nflag} exposure/SCA pair(s) '
              f'flagged resid_high -> {rdir}', file=sys.stderr)
    return built


def _build_task(args):
    lib, f, sca, quiet, kw = args
    return build_sca(lib, f, sca, quiet=quiet, **kw)


def _iter_builds(lib, tasks, *, quiet, kw, workers=1):
    """build_sca results for `tasks`, in task order; `workers` > 1 builds
    that many (filter, SCA) pairs at once in spawn processes."""
    if workers <= 1 or len(tasks) <= 1:
        for f, sca in tasks:
            yield build_sca(lib, f, sca, quiet=quiet, **kw)
        return
    import multiprocessing
    from concurrent.futures import ProcessPoolExecutor
    # One BLAS/OpenMP thread per worker (inherited at spawn).
    for var in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
        os.environ.setdefault(var, '1')
    pool = ProcessPoolExecutor(max_workers=min(workers, len(tasks)),
                               mp_context=multiprocessing.get_context('spawn'))
    try:
        yield from pool.map(_build_task, [(lib, f, sca, quiet, kw) for f, sca in tasks])
    finally:
        pool.shutdown(wait=True, cancel_futures=True)


def build(lib, *, filters=None, scas=None, quiet=False, workers=1, **kw):
    """Rebuild every (filter, SCA) with star files in `lib` (or the subset
    given) and write the report. Returns {filter: {sca: (cube, os, zones)}}.
    `workers` > 1 builds that many (filter, SCA) pairs in parallel (same
    output); roman-epsf-lib-batch spreads them over a SLURM array. With
    kw['out'] the ePSFs and the report go there instead of into `lib`."""
    tasks = build_tasks(lib, filters=filters, scas=scas)
    dest = kw.get('out') or lib
    rdir = os.path.join(dest, 'report')
    os.makedirs(rdir, exist_ok=True)
    built_all, hist, done = {}, [], {}
    for i, ((f, sca), r) in enumerate(zip(tasks, _iter_builds(lib, tasks, quiet=quiet, kw=kw,
                                                             workers=workers))):
        if r is not None:
            done.setdefault(f, []).append((sca, r))
            hist.append(history_row(f, sca, r, kw))
        # Last SCA of a filter: write its report now (as soon as it's done).
        if (i + 1 == len(tasks) or tasks[i + 1][0] != f) and f in done:
            built = write_report(dest, f, done.pop(f), quiet=quiet)
            if built:
                built_all[f] = built
    _write_csv(hist, os.path.join(rdir, 'history.csv'), append=True)
    return built_all


def status(lib):
    """What the library holds: stars per filter / SCA / program, and which
    ePSFs are built (and when)."""
    from astropy.io import fits
    rows = []
    for d in sorted(glob.glob(os.path.join(lib, 'stars', '*', 'sca*'))):
        f, sca = d.split(os.sep)[-2], int(os.path.basename(d)[3:])
        n, exps, progs = 0, 0, set()
        for p in glob.glob(os.path.join(d, '*.fits')):
            h = fits.getheader(p)
            n += h.get('NSTARS', 0)
            exps += 1
            progs.add(str(h.get('PROGRAM', '')))
        built = ''
        ep = epsf_path(lib, f, sca)
        if os.path.exists(ep):
            hb = fits.getheader(ep)
            built = f"{hb.get('BUILT', '')} ({hb.get('NEXP', 0)} exp)"
        rows.append((f, sca, exps, n, ','.join(sorted(progs)), built))
    print(f'{"filter":7s} {"sca":>3s} {"exp":>4s} {"stars":>6s}  {"programs":20s} built')
    for r in rows:
        print(f'{r[0]:7s} {r[1]:3d} {r[2]:4d} {r[3]:6d}  {r[4]:20s} {r[5]}')
    return rows


def add_build_args(b):
    """The build selection/options (shared with roman-epsf-lib-batch plan)."""
    b.add_argument('lib', help='library directory')
    b.add_argument('--filters', nargs='+', help='only these filters (e.g. F158)')
    b.add_argument('--scas', nargs='+', type=int, help='only these SCAs')
    b.add_argument('--programs', nargs='+', type=int,
                   help='use stars from these programs only (default: every program collected)')
    b.add_argument('--exclude', nargs='+', metavar='EXP',
                   help='leave out exposures whose label starts with any of these '
                        '(e.g. a visit id, or one flagged in the report)')
    b.add_argument('--since', metavar='YYYY-MM-DD', help='only exposures taken on or after this date')
    b.add_argument('--until', metavar='YYYY-MM-DD', help='only exposures taken on or before this date')
    b.add_argument('--max-stars', type=int, default=LIB_MAX_STARS_ZONE,
                   help='stars per zone, taken in turn from each exposure (default: %(default)s)')
    b.add_argument('--min-stars', type=int, default=LIB_MIN_STARS_ZONE,
                   help='zones with fewer stars use the whole-SCA ePSF (default: %(default)s)')
    b.add_argument('--oversampling', type=int, default=None,
                   help='ePSF oversampling (default: from the star count, 2-4)')
    b.add_argument('--maxiters', type=int, default=roman_epsf.EPSF_MAXITERS,
                   help='EPSFBuilder iterations (default: %(default)s)')
    b.add_argument('--smoothing', default='quartic', choices=('quartic', 'quadratic', 'none'),
                   help="EPSFBuilder's smoothing kernel at each iteration (default: %(default)s)")
    b.add_argument('--reject', nargs='+', default=None,
                   choices=('neighbour', 'core_hit', 'masked_core'),
                   help='also drop stars with these roman-epsf-lib inspect flags under the first '
                        'model before the rebuild (default: only the residual outliers)')
    b.add_argument('--zone-smooth', type=float, default=0.0, metavar='CELLS',
                   help='each zone = the whole-SCA ePSF (from up to 9 x --max-stars stars) + '
                        "the zone's difference from it smoothed by this many oversampled "
                        'cells (Gaussian sigma; 1 is a good start). Default 0: off')
    b.add_argument('--out', metavar='DIR', default=None,
                   help='write the ePSFs and report to DIR/epsf and DIR/report instead of into '
                        'the library (stars still read from LIB): builds with other options '
                        'side by side, for roman-epsf-lib compare')
    b.add_argument('--quiet', action='store_true')


def build_kwargs(args):
    """build_sca keyword arguments from add_build_args' options."""
    kw = dict(programs=args.programs, exclude=args.exclude, since=args.since,
              until=args.until, max_stars=args.max_stars, min_stars=args.min_stars,
              oversampling=args.oversampling)
    # Only when not the default, so plan manifests / history rows of default
    # builds read as before.
    if getattr(args, 'maxiters', roman_epsf.EPSF_MAXITERS) != roman_epsf.EPSF_MAXITERS:
        kw['maxiters'] = args.maxiters
    sm = getattr(args, 'smoothing', 'quartic')
    if sm != 'quartic':
        kw['smoothing'] = None if sm == 'none' else sm
    if getattr(args, 'zone_smooth', 0):
        kw['zone_smooth'] = args.zone_smooth
    if getattr(args, 'reject', None):
        kw['reject'] = list(args.reject)
    if getattr(args, 'out', None):
        kw['out'] = args.out
    return kw


@roman_cmdlog.logged('roman-epsf-lib')
def main(argv=None):
    ap = argparse.ArgumentParser(
        prog='roman-epsf-lib',
        description='Build and inspect an ePSF library (9 ePSFs per filter and SCA) from star '
                    'stamps that roman-phot --epsf-lib-add saved. roman-phot --epsf-lib LIB '
                    'then detects and PSF-fits with it.')
    sub = ap.add_subparsers(dest='cmd', required=True)
    b = sub.add_parser('build', help='(Re)build the ePSFs from every star file collected so far')
    add_build_args(b)
    b.add_argument('--workers', type=int, default=1,
                   help='build this many (filter, SCA) pairs at once, one process each '
                        '(default: %(default)s; each needs ~0.5-1 GB). For a SLURM array: '
                        'slurm/submit_epsf_lib.sh')
    s = sub.add_parser('status', help='List the stars collected and the ePSFs built')
    s.add_argument('lib')
    c = sub.add_parser('compare', help='Fit several ePSF models to the same (held-out) library '
                                       'stars and compare residuals, chi2 and photometry')
    c.add_argument('lib', help='library whose saved stars are fitted')
    c.add_argument('--model', action='append', required=True, metavar='NAME=SPEC',
                   help='a model: NAME=LIB (library or build --out DIR), NAME=FILE.fits (one '
                        'ePSF for the SCA, e.g. a roman-phot {exp}_scaNN_epsf.fits) or '
                        'NAME=own:ROOT (each star\'s own exposure ePSF from roman-phot outputs '
                        'under ROOT). Repeat; the summary plot keeps this order')
    c.add_argument('--filter', required=True)
    c.add_argument('--scas', nargs='+', type=int, required=True)
    c.add_argument('--exposures', nargs='+', metavar='EXP',
                   help='only stars from exposures whose label starts with these (the ones '
                        'left out of the builds with build --exclude)')
    c.add_argument('--programs', nargs='+', type=int)
    c.add_argument('--ref', metavar='NAME', help='model the others\' shapes are differenced against')
    c.add_argument('--snr-min', type=float, default=FIT_SNR_MIN,
                   help='stars fitted (default: %(default)s)')
    c.add_argument('--out', required=True, metavar='DIR')
    c.add_argument('--quiet', action='store_true')
    i = sub.add_parser('inspect', help='Contact sheets of every star of a build (data | '
                                       'residual), worst first, with per-star artifact flags')
    i.add_argument('lib', help='library whose saved stars are shown')
    i.add_argument('--filter', required=True)
    i.add_argument('--scas', nargs='+', type=int, required=True)
    i.add_argument('--model', metavar='DIR', default=None,
                   help='library or build --out DIR whose ePSFs fit the stars (default: LIB)')
    i.add_argument('--programs', nargs='+', type=int)
    i.add_argument('--exclude', nargs='+', metavar='EXP')
    i.add_argument('--per-page', type=int, default=100)
    i.add_argument('--max-pages', type=int, default=None,
                   help='only the first (worst) N pages per SCA (default: all)')
    i.add_argument('--out', metavar='DIR', default=None,
                   help='default: MODEL/report/inspect')
    i.add_argument('--quiet', action='store_true')
    k = sub.add_parser('crds', help="Write the CRDS (STPSF) EPSF reference as a library, for "
                                    "compare or roman-phot --epsf-lib")
    k.add_argument('out', help='folder (gets epsf/FILTER/scaNN.fits)')
    k.add_argument('--filters', nargs='+', required=True)
    k.add_argument('--scas', nargs='+', type=int, required=True)
    k.add_argument('--date', required=True, metavar='YYYY-MM-DDTHH:MM:SS',
                   help='exposure start time the CRDS reference is chosen for')
    k.add_argument('--spectral-type', default='G2V', choices=('A0V', 'G2V', 'M5V'))
    k.add_argument('--defocus', type=int, default=0, choices=(0, 1, 2), help='waves of defocus')
    k.add_argument('--no-pixel-integrate', action='store_true',
                   help='keep the CRDS arrays as they are (not integrated over the native pixel)')
    k.add_argument('--orient', default='none', choices=('none', 'rot180', 'flipx', 'flipy'),
                   help='flip the reference stamps (its frame vs the L2 images was not checked)')
    k.add_argument('--blur', type=float, default=0.0, metavar='SIGMA',
                   help='Gaussian blur, sigma in native px (default: none)')
    k.add_argument('--context', default=None, help='CRDS context (default: operational)')
    args = ap.parse_args(argv)
    if args.cmd == 'crds':
        import roman_epsf_compare
        for f in args.filters:
            roman_epsf_compare.crds_library(args.out, filter_name=f, scas=args.scas,
                                            start_time=args.date, spectral=args.spectral_type,
                                            defocus=args.defocus, context=args.context,
                                            orient=args.orient, blur=args.blur,
                                            pixel_integrate=not args.no_pixel_integrate)
        return 0
    if args.cmd == 'status':
        status(args.lib)
        return 0
    if args.cmd == 'compare':
        import roman_epsf_compare
        rows = roman_epsf_compare.compare(args.lib, args.model, filter_name=args.filter,
                                          scas=args.scas, exposures=args.exposures,
                                          out=args.out, ref=args.ref, snr_min=args.snr_min,
                                          programs=args.programs, quiet=args.quiet)
        return 0 if rows else 1
    if args.cmd == 'inspect':
        import roman_epsf_compare
        ok = False
        for sca in args.scas:
            ok |= roman_epsf_compare.inspect(
                args.lib, filter_name=args.filter, sca=sca, model_lib=args.model, out=args.out,
                per_page=args.per_page, max_pages=args.max_pages, quiet=args.quiet,
                programs=args.programs, exclude=args.exclude) is not None
        return 0 if ok else 1
    built = build(args.lib, filters=args.filters, scas=args.scas, quiet=args.quiet,
                  workers=args.workers, **build_kwargs(args))
    if not built:
        print(f'[epsf-lib] nothing built: no star files under {args.lib}/stars '
              f'(run roman-phot --epsf-lib-add {args.lib} first)', file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    with warnings.catch_warnings():
        sys.exit(main())
