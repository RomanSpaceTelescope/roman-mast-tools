#!/usr/bin/env python
"""Photometric repeatability across large dithers (roman-trend, issue #199).

roman-trend's repeatability compares the back-to-back exposures of one visit:
sub-pixel dithers, so a star stays on the same pixels. Programs such as 1008
(LMC, Casertano) also point at the same stars from several places: per filter,
five visits about 0.3-0.7 deg apart, so a star falls on different SCAs and
pixels. This module measures that second kind of repeatability.

1. Visit means. Per star, filter, epoch, visit and SCA: the inverse-variance
   mean flux of its back-to-back detections (F_v, error S_v), and its median
   detector position.

2. Raw repeatability across visits. Stars with means from at least two
   visits of one filter in one epoch: each visit mean minus the star's
   inverse-variance mean over its visits, scaled to the scatter of one visit
   mean (as roman-trend's back-to-back numbers are scaled to one detection).
   This scatter holds everything that changes with the position on the
   detector: SCA zeropoints, flat field, PSF variation, crowding that looks
   different at another position or PSF.

3. Zeropoint model. Per filter and epoch, a least-squares fit of
   mag = star + z(unit) + g(visit), where the unit is the SCA (or a
   --dither-cell superpixel of it) and g a grey offset per visit (guiding,
   settling; --no-dither-visit-term drops it). 4 sigma clipping, 3 rounds,
   each visit mean weighted by 1 / (S_v^2 + 5 mmag^2). The z are relative
   (mean zero over the units, as the g over the visits); a unit with fewer than
   --min-stars stars seen on another unit gets no value. Errors from a
   bootstrap over stars. The residuals give the repeatability once SCA (or
   cell) zeropoints are known: what is left is flat-field structure inside the
   unit, PSF and crowding.

4. Crowding. For every star, the summed flux of the catalog sources within
   --crowd-radius (default 0.5", the 7x7 ePSF fit box and the 3.75 px
   aperture), relative to the star's own flux in the same filter
   (contamination), and the number of such neighbours. Both repeatabilities
   (back-to-back and across dithers) per contamination bin. Only catalogued
   neighbours count: the unresolved background below the detection limit
   (confusion) does not.

Outputs (in roman-trend's folder, prefix as roman-trend):

    {prefix}_dither_filters.csv   per filter (and epoch): visits, stars, scatter
                                  of one visit mean raw and after the model,
                                  expected from errors, excess (quadrature
                                  difference), faint pull scatter, zeropoint
                                  and visit-term rms, + the back-to-back floor
    {prefix}_dither_mag.csv       per filter and magnitude bin: the same scatters
    {prefix}_dither_zp.csv        per filter, epoch and unit: zeropoint (mmag,
                                  + = fainter), bootstrap error, stars, linked
    {prefix}_dither_visits.csv    per filter, epoch and visit: grey offset, V1, PA
    {prefix}_crowding.csv         per filter and contamination bin: back-to-back
                                  and across-dither floor, pull scatter
    {prefix}_repeat_vs_filter.png repeatability vs filter (the summary)
    {prefix}_dither_repeat.png    visit mean - star mean vs magnitude per filter
    {prefix}_dither_zp.png        zeropoint per SCA per filter
    {prefix}_dither_zp_cells_{f}.png  focal-plane map of the cell zeropoints
                                  (--dither-cell)
    {prefix}_crowding.png         repeatability vs contamination per filter
"""

import sys

import numpy as np

SIGMA_TO_MAGERR = 2.5 / np.log(10)
AB_UJY_ZP = 23.9
_SCA_FULL = 4096
WEIGHT_FLOOR = 0.005          # mag added in quadrature to the visit-mean errors in the fit
CROWD_EDGES = (0.0, 0.01, 0.03, 0.1, 0.3, 1.0, np.inf)


def _log(msg):
    print(f'[roman_dither] {msg}', file=sys.stderr)


def robust_sigma(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) == 0:
        return np.nan
    return 1.4826 * np.median(np.abs(x - np.median(x)))


# ---------------------------------------------------------------------------
# Visit means
# ---------------------------------------------------------------------------

def visit_means(df):
    """Per star, filter, epoch, visit and SCA: inverse-variance mean flux F
    (error S, n detections), median x_det / y_det and mjd."""
    keys = ['roman_source_id', 'filter', 'epoch_key', 'epoch', 'visit_id', 'sca']
    w = 1.0 / df['flux_err'] ** 2
    tmp = df[keys + ['x_det', 'y_det', 'mjd']].copy()
    tmp['w'] = w
    tmp['wf'] = w * df['flux']
    g = tmp.groupby(keys, sort=False)
    out = g.agg(sw=('w', 'sum'), swf=('wf', 'sum'), n=('w', 'size'),
                x_det=('x_det', 'median'), y_det=('y_det', 'median'), mjd=('mjd', 'median'))
    out['F'] = out['swf'] / out['sw']
    out['S'] = 1.0 / np.sqrt(out['sw'])
    out = out.drop(columns=['sw', 'swf']).reset_index()
    out['mag'] = AB_UJY_ZP - 2.5 * np.log10(out['F'])
    out['mag_err'] = SIGMA_TO_MAGERR * out['S'] / out['F']
    return out


def multi_visit(vm, min_visits=2):
    """Rows of stars with means from at least `min_visits` visits of one filter in
    one epoch; adds n_visits."""
    k = ['roman_source_id', 'filter', 'epoch_key']
    nv = vm.groupby(k)['visit_id'].transform('nunique')
    out = vm[nv >= min_visits].copy()
    out['n_visits'] = nv[nv >= min_visits]
    return out.reset_index(drop=True)


def has_dithers(df):
    """True when some star has detections from two visits of one filter in one
    epoch (1043: one visit per filter per epoch, so False)."""
    k = ['roman_source_id', 'filter', 'epoch_key']
    return bool((df.groupby(k)['visit_id'].nunique() >= 2).any())


def unit_of(vm, cell=None):
    """Zeropoint unit per row: the SCA, or (SCA, cell column, cell row)."""
    if not cell:
        return vm['sca'].astype(int).astype(str)
    cx = np.clip((vm['x_det'] // cell).astype(int), 0, _SCA_FULL // cell - 1)
    cy = np.clip((vm['y_det'] // cell).astype(int), 0, _SCA_FULL // cell - 1)
    return vm['sca'].astype(int).astype(str) + ':' + cx.astype(str) + ':' + cy.astype(str)


def raw_offsets(mv):
    """Each visit mean minus the star's inverse-variance mean over its visits
    (same filter and epoch). Columns as roman_trend.visit_offsets, one level up:
    dmag, pull, dmag1 (scaled to the scatter of one visit mean), exp_err,
    mean_mag, mean_mag_err (of the star's mean over its visits)."""
    k = ['roman_source_id', 'filter', 'epoch_key']
    w = 1.0 / mv['S'] ** 2
    sw = w.groupby([mv[c] for c in k]).transform('sum')
    swf = (w * mv['F']).groupby([mv[c] for c in k]).transform('sum')
    d = mv.copy()
    d['Fs'] = swf / sw
    d['Ss'] = 1.0 / np.sqrt(sw)
    var = d['S'] ** 2 - d['Ss'] ** 2
    ok = (var > 0) & (d['Fs'] > 0)
    d, var = d[ok].copy(), var[ok]
    d['dmag'] = -2.5 * np.log10(d['F'] / d['Fs'])
    d['pull'] = (d['F'] - d['Fs']) / np.sqrt(var)
    d['scale'] = d['S'] / np.sqrt(var)
    d['dmag1'] = d['dmag'] * d['scale']
    d['exp_err'] = SIGMA_TO_MAGERR * d['S'] / d['Fs']
    d['mean_mag'] = AB_UJY_ZP - 2.5 * np.log10(d['Fs'])
    d['mean_mag_err'] = SIGMA_TO_MAGERR * d['Ss'] / d['Fs']
    return d.drop(columns=['Fs', 'Ss']).reset_index(drop=True)


# ---------------------------------------------------------------------------
# Zeropoint model: mag = star + z(unit) + g(visit)
# ---------------------------------------------------------------------------

def _solve(star, unit, visit, y, w, n_star, n_unit, n_visit, visit_term):
    """Weighted least squares for mag = m(star) + z(unit) + g(visit); returns
    (m_star, z_unit, g_visit). The star means are eliminated exactly (each is
    the weighted mean of its rows given the offsets), which leaves a small dense
    system in the offsets alone: N = A'WA - B' diag(1/W_s) B with B = S W A
    (S: star x row indicator). Gauge: sum z = 0, sum g = 0 (penalty). Stars with
    one row only fix their own mean."""
    from scipy.sparse import csr_matrix
    n = len(y)
    p = n_unit + (n_visit if visit_term else 0)
    rows = np.r_[np.arange(n), np.arange(n)] if visit_term else np.arange(n)
    cols = np.r_[unit, n_unit + visit] if visit_term else unit
    A = csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, p))
    S = csr_matrix((w, (star, np.arange(n))), shape=(n_star, n))     # S W
    Ws = np.asarray(S.sum(axis=1)).ravel()
    inv = np.where(Ws > 0, 1.0 / np.where(Ws > 0, Ws, 1.0), 0.0)
    B = (S @ A).toarray() if n_star * p < 1e7 else S @ A
    WA = A.multiply(w[:, None]).tocsr()
    N = (A.T @ WA).toarray()
    Sy = S @ y
    if isinstance(B, np.ndarray):
        N -= B.T @ (B * inv[:, None])
        rhs = WA.T @ y - B.T @ (inv * Sy)
    else:
        Bi = B.multiply(inv[:, None]).tocsr()
        N -= (B.T @ Bi).toarray()
        rhs = WA.T @ y - B.T @ (inv * Sy)
    # Offsets the data can't separate: null directions of N beyond the two
    # gauges (all z + c, all g + c). E.g. a unit seen only in visits that no
    # other unit shares, or links that only pass through free visit terms.
    # Groups of units (and visits) tied by shared stars: each has its own gauge
    # (zeropoints relative within the group; 1008 subsets can split in two).
    from scipy.sparse.csgraph import connected_components
    link = csr_matrix(np.abs(N) > 1e-12 * max(float(np.abs(N).max()), 1e-300))
    _, comp = connected_components(link, directed=False)
    gauges = []
    for c in np.unique(comp):
        for lo, hi in ((0, n_unit), (n_unit, p)):
            v = np.zeros(p)
            v[lo:hi][comp[lo:hi] == c] = 1.0
            if v.any():
                gauges.append(v / np.linalg.norm(v))
    G = np.array(gauges).T
    ev, V = np.linalg.eigh(N)
    null = V[:, ev < 1e-9 * max(float(ev.max()), 1e-300)]
    null = null - G @ np.linalg.lstsq(G, null, rcond=None)[0]
    free = np.zeros(p, bool)
    if null.size:
        u, sv, _ = np.linalg.svd(null, full_matrices=False)
        u = u[:, sv > 1e-6]
        free = (u ** 2).sum(axis=1) > 1e-6
    lam = float(np.trace(N)) / max(p, 1) + 1.0
    N += lam * (G @ G.T)
    theta = np.linalg.lstsq(N, np.asarray(rhs).ravel(), rcond=1e-12)[0]
    z = theta[:n_unit]
    g = theta[n_unit:] if visit_term else np.zeros(n_visit)
    off = A @ theta
    m = inv * (S @ (y - off))
    _solve.group = comp[:n_unit]
    _solve.free_units = free[:n_unit]
    _solve.free_visits = free[n_unit:] if visit_term else np.zeros(n_visit, bool)
    return m, z, g


def fit_zeropoints(mv, *, cell=None, visit_term=True, clip=4.0, n_iter=3, n_boot=20,
                   min_stars=10, seed=1):
    """Fit mag = star + z(unit) + g(visit) to the visit means of one filter and
    epoch (multi_visit rows). Returns (rows with columns unit, model, resid,
    used; zp table; visit table)."""
    import pandas as pd
    d = mv.copy()
    d['unit'] = unit_of(d, cell)
    star_codes, star_idx = np.unique(d['roman_source_id'].astype(str), return_inverse=True)
    unit_codes, unit_idx = np.unique(d['unit'], return_inverse=True)
    visit_codes, visit_idx = np.unique(d['visit_id'].astype(str), return_inverse=True)
    y = d['mag'].to_numpy(float)
    err = np.hypot(d['mag_err'].to_numpy(float), WEIGHT_FLOOR)
    w = 1.0 / err ** 2
    ns, nu, nvis = len(star_codes), len(unit_codes), len(visit_codes)

    # Stars seen on at least two units (or two visits when the visit term is
    # on) tie the offsets together; the rest only fit their own mean.
    def linked(mask):
        su = pd.DataFrame({'s': star_idx[mask], 'u': unit_idx[mask]}).drop_duplicates()
        multi = su.groupby('s')['u'].transform('size') >= 2
        return np.bincount(su['u'][multi], minlength=nu)

    used = np.ones(len(d), bool)
    for _ in range(n_iter + 1):
        m, z, g = _solve(star_idx[used], unit_idx[used], visit_idx[used], y[used], w[used],
                         ns, nu, nvis, visit_term)
        resid = y - m[star_idx] - z[unit_idx] - g[visit_idx]
        chi = resid / err
        s = robust_sigma(chi[used])
        new = np.abs(chi) < clip * max(s, 1e-6)
        if np.array_equal(new, used):
            break
        used = new
    free_u, free_v = _solve.free_units.copy(), _solve.free_visits.copy()
    _, group = np.unique(_solve.group, return_inverse=True)
    if group.max() > 0:
        _log(f'units fall into {group.max() + 1} groups no star links: zeropoints are '
             f'relative within each group (column group)')
    if free_u.any() or free_v.any():
        _log(f'zeropoints not determined by the data for units '
             f'{", ".join(unit_codes[free_u]) or "-"} (visits '
             f'{", ".join(visit_codes[free_v]) or "-"}): the stars linking them only pass '
             f'through visits with their own grey term'
             + ('; try --no-dither-visit-term' if visit_term else ''))
    n_link = linked(used)
    n_units = np.bincount(np.unique(np.c_[star_idx[used], unit_idx[used]], axis=0)[:, 1],
                          minlength=nu)

    # Bootstrap over stars for the errors of z and g.
    rng = np.random.default_rng(seed)
    zb, gb = [], []
    for _ in range(n_boot):
        pick = rng.integers(0, ns, ns)
        cnt = np.bincount(pick, minlength=ns)
        wb = w * cnt[star_idx]
        sel = used & (wb > 0)
        if sel.sum() < 2:
            continue
        _, z_b, g_b = _solve(star_idx[sel], unit_idx[sel], visit_idx[sel], y[sel], wb[sel],
                             ns, nu, nvis, visit_term)
        zb.append(z_b)
        gb.append(g_b)
    z_err = np.std(zb, axis=0) if len(zb) > 1 else np.full(nu, np.nan)
    g_err = np.std(gb, axis=0) if len(gb) > 1 else np.full(nvis, np.nan)

    bad = (n_link < min_stars) | free_u
    z_out = np.where(bad, np.nan, z)
    d['unit'] = unit_codes[unit_idx]
    d['model'] = m[star_idx] + z[unit_idx] + g[visit_idx]
    d['zp'] = z_out[unit_idx]
    d['visit_term'] = g[visit_idx]
    d['resid'] = resid
    d['used'] = used
    d['unit_ok'] = (n_link >= min_stars)[unit_idx]      # residuals don't depend on the split
    zt = pd.DataFrame({'unit': unit_codes, 'zp_mmag': 1000 * z_out,
                       'zp_err_mmag': np.where(bad, np.nan, 1000 * z_err),
                       'n_stars': n_units, 'n_linked': n_link, 'group': group + 1})
    sp = zt['unit'].str.split(':', expand=True)
    zt.insert(1, 'sca', sp[0].astype(int))
    zt.insert(2, 'cell_x', sp[1].astype(int) if cell else -1)
    zt.insert(3, 'cell_y', sp[2].astype(int) if cell else -1)
    vt = pd.DataFrame({'visit_id': visit_codes,
                       'visit_mmag': np.where(free_v, np.nan, 1000 * g) if visit_term
                       else np.nan,
                       'visit_err_mmag': np.where(free_v, np.nan, 1000 * g_err) if visit_term
                       else np.nan,
                       'n_stars': [int((visit_idx[used] == i).sum()) for i in range(nvis)]})
    return d, zt, vt


def model_offsets(fit):
    """Residuals of the zeropoint model in the raw_offsets layout (dmag = resid,
    scaled to one visit mean with the same factor), rows with a usable unit."""
    d = raw_offsets(fit.drop(columns=['resid']).assign(_r=fit['resid']))
    d['dmag'] = d.pop('_r')
    d['dmag1'] = d['dmag'] * d['scale']
    d['pull'] = d['dmag1'] / d['exp_err']
    return d[d['unit_ok']].reset_index(drop=True)


# ---------------------------------------------------------------------------
# Statistics
# ---------------------------------------------------------------------------

def _excess(obs, exp):
    return float(np.sqrt(obs ** 2 - exp ** 2)) if np.isfinite(obs) and np.isfinite(exp) \
        and obs > exp else 0.0 if np.isfinite(obs) and np.isfinite(exp) else np.nan


def _stats(d, floor_err, faint_err, prefix):
    hi = d['mean_mag_err'] < floor_err
    faint = (d['mean_mag_err'] >= faint_err[0]) & (d['mean_mag_err'] < faint_err[1])
    obs = 1000 * robust_sigma(d.loc[hi, 'dmag1'])
    exp = 1000 * float(np.median(d.loc[hi, 'exp_err'])) if hi.any() else np.nan
    return {f'{prefix}_floor_mmag': obs, f'{prefix}_floor_expected_mmag': exp,
            f'{prefix}_floor_excess_mmag': _excess(obs, exp),
            f'{prefix}_n_floor': int(hi.sum()),
            f'{prefix}_pull_sigma_faint': robust_sigma(d.loc[faint, 'pull'])}


def dither_repeatability(df, *, cell=None, visit_term=True, floor_err=0.01,
                         faint_err=(0.02, 0.2), bin_mag=0.5, min_n=20, min_stars=10,
                         n_boot=20, quiet=False):
    """Repeatability across visits (large dithers). Returns a dict of DataFrames:
    raw / model (per visit mean offsets), filters, mag, zp, visits."""
    import pandas as pd
    vm = visit_means(df)
    mv = multi_visit(vm)
    empty = {k: pd.DataFrame() for k in ('raw', 'model', 'filters', 'mag', 'zp', 'visits')}
    if mv.empty:
        return empty
    raw = raw_offsets(mv)
    fits, zps, vts = [], [], []
    for (f, ek, ep), g in mv.groupby(['filter', 'epoch_key', 'epoch'], sort=False):
        fit, zt, vt = fit_zeropoints(g, cell=cell, visit_term=visit_term, n_boot=n_boot,
                                     min_stars=min_stars)
        fits.append(fit)
        for t in (zt, vt):
            t.insert(0, 'epoch', ep)
            t.insert(0, 'epoch_key', ek)
            t.insert(0, 'filter', f)
        zps.append(zt)
        vt['mjd'] = vt['visit_id'].map(g.groupby('visit_id')['mjd'].median())
        vts.append(vt)
        if not quiet:
            ok = zt['zp_mmag'].notna()
            _log(f'{f.upper()} {ep}: {g["roman_source_id"].nunique()} stars in '
                 f'{g["visit_id"].nunique()} visits, {ok.sum()} of {len(zt)} units tied '
                 f'(zeropoint rms {np.nanstd(zt["zp_mmag"]):.1f} mmag)')
    model = model_offsets(pd.concat(fits, ignore_index=True))
    zp = pd.concat(zps, ignore_index=True)
    visits = pd.concat(vts, ignore_index=True)
    rows, mrows = [], []
    for (f, ek, ep), r in raw.groupby(['filter', 'epoch_key', 'epoch'], sort=False):
        m = model[(model['filter'] == f) & (model['epoch_key'] == ek)]
        z = zp[(zp['filter'] == f) & (zp['epoch_key'] == ek)]
        v = visits[(visits['filter'] == f) & (visits['epoch_key'] == ek)]
        sca_z = z[z['cell_x'] < 0]['zp_mmag'] if not cell else \
            z.groupby('sca')['zp_mmag'].median()
        rows.append({'filter': f, 'epoch': ep, 'epoch_key': ek,
                     'n_visits': r['visit_id'].nunique(),
                     'n_stars': r['roman_source_id'].nunique(), 'n_visit_means': len(r),
                     'n_scas': r['sca'].nunique(),
                     **_stats(r, floor_err, faint_err, 'raw'),
                     **_stats(m, floor_err, faint_err, 'model'),
                     'zp_rms_mmag': float(np.nanstd(sca_z)) if np.isfinite(sca_z).sum() > 1
                     else np.nan,
                     'cell_zp_rms_mmag': float(np.nanstd(z['zp_mmag'])) if cell else np.nan,
                     'visit_rms_mmag': float(np.nanstd(v['visit_mmag']))
                     if visit_term and v['visit_mmag'].notna().sum() > 1 else np.nan})
        lo, hi = np.nanpercentile(r['mean_mag'], [0.5, 99.5])
        edges = np.arange(np.floor(lo / bin_mag) * bin_mag, hi + bin_mag, bin_mag)
        ir = np.digitize(r['mean_mag'], edges) - 1
        im = np.digitize(m['mean_mag'], edges) - 1
        for i in range(len(edges) - 1):
            b, bm = r[ir == i], m[im == i]
            if len(b) < min_n:
                continue
            mrows.append({'filter': f, 'epoch': ep, 'mag_lo': edges[i], 'mag_hi': edges[i + 1],
                          'mag': 0.5 * (edges[i] + edges[i + 1]), 'n': len(b),
                          'sigma_raw_mmag': 1000 * robust_sigma(b['dmag1']),
                          'sigma_model_mmag': 1000 * robust_sigma(bm['dmag1'])
                          if len(bm) >= min_n else np.nan,
                          'sigma_exp_mmag': 1000 * float(np.median(b['exp_err'])),
                          'pull_sigma_raw': robust_sigma(b['pull']),
                          'pull_sigma_model': robust_sigma(bm['pull'])
                          if len(bm) >= min_n else np.nan})
    return {'raw': raw, 'model': model, 'filters': pd.DataFrame(rows),
            'mag': pd.DataFrame(mrows), 'zp': zp, 'visits': visits}


# ---------------------------------------------------------------------------
# Crowding
# ---------------------------------------------------------------------------

def _unit_vectors(ra, dec):
    ra, dec = np.radians(np.asarray(ra, float)), np.radians(np.asarray(dec, float))
    return np.c_[np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]


def crowding(catalog, ids, filters, radius=0.5):
    """Per star (index roman_source_id) and filter: contamination = summed catalog
    flux of the other sources within `radius` arcsec over the star's own flux
    (columns contam_{f}), and the number of such neighbours (n_neigh).

    `catalog`: roman-catalog's {prefix}_catalog table (path or DataFrame) with
    ra, dec and {f}_flux columns. A neighbour without a flux in that filter
    (not detected in it) adds nothing."""
    import pandas as pd
    from scipy.spatial import cKDTree
    import roman_trend
    if isinstance(catalog, str):
        catalog = roman_trend._read_table(catalog, ['roman_source_id', 'ra', 'dec']
                                          + [f'{f}_flux' for f in filters])
    cat = catalog.reset_index(drop=True)
    cat['roman_source_id'] = cat['roman_source_id'].astype(str)
    xyz = _unit_vectors(cat['ra'], cat['dec'])
    tree = cKDTree(xyz)
    ids = pd.Index(pd.unique(pd.Series(ids).astype(str)))
    pos = pd.Series(np.arange(len(cat)), index=cat['roman_source_id'])
    pos = pos[~pos.index.duplicated()]
    have = ids[ids.isin(pos.index)]
    idx = pos.loc[have].to_numpy()
    chord = 2 * np.sin(np.radians(radius / 3600) / 2)
    neigh = tree.query_ball_point(xyz[idx], chord)
    out = pd.DataFrame(index=have)
    out['n_neigh'] = [len(n) - 1 for n in neigh]
    for f in filters:
        col = f'{f}_flux'
        if col not in cat:
            continue
        flux = np.nan_to_num(cat[col].to_numpy(float), nan=0.0)
        own = flux[idx]
        tot = np.array([flux[n].sum() for n in neigh]) - own
        out[f'contam_{f}'] = np.where(own > 0, tot / np.where(own > 0, own, 1), np.nan)
    return out.rename_axis('roman_source_id')


def crowding_table(within, dither, crowd, *, floor_err=0.01, faint_err=(0.02, 0.2),
                   edges=CROWD_EDGES, min_n=20):
    """Per filter and contamination bin: back-to-back (within: roman_trend
    visit_offsets) and across-dither (dither: model offsets) floor and pull
    scatter."""
    import pandas as pd
    import roman_trend
    rows = []
    if dither is None:
        dither = pd.DataFrame(columns=['filter'])
    filters = roman_trend.filter_order(set(within['filter']) | set(dither['filter']))
    for f in filters:
        col = f'contam_{f}'
        if col not in crowd:
            continue
        c = crowd[col]
        for lo, hi in zip(edges[:-1], edges[1:]):
            row = {'filter': f, 'contam_lo': lo, 'contam_hi': hi}
            for name, t in (('within', within), ('dither', dither)):
                if t is None or t.empty:
                    continue
                tf = t[t['filter'] == f]
                cv = tf['roman_source_id'].astype(str).map(c)
                b = tf[(cv >= lo) & (cv < hi)]
                hi_ = b['mean_mag_err'] < floor_err
                faint = (b['mean_mag_err'] >= faint_err[0]) & (b['mean_mag_err'] < faint_err[1])
                row[f'{name}_n_stars'] = b['roman_source_id'].nunique()
                row[f'{name}_n_floor'] = int(hi_.sum())
                row[f'{name}_floor_mmag'] = 1000 * robust_sigma(b.loc[hi_, 'dmag1']) \
                    if hi_.sum() >= min_n else np.nan
                row[f'{name}_floor_expected_mmag'] = \
                    1000 * float(np.median(b.loc[hi_, 'exp_err'])) if hi_.sum() >= min_n \
                    else np.nan
                row[f'{name}_pull_sigma'] = robust_sigma(b['pull']) if len(b) >= min_n \
                    else np.nan
                row[f'{name}_pull_sigma_faint'] = robust_sigma(b.loc[faint, 'pull']) \
                    if faint.sum() >= min_n else np.nan
            rows.append(row)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Plots (roman_catalog_plots' dark style, like roman-trend)
# ---------------------------------------------------------------------------

def _done(fig, path, title, legend):
    """roman_trend's legend + title + save, with as many legend columns as the
    figure is wide (one-filter figures are narrow)."""
    import matplotlib.pyplot as plt
    import roman_catalog_plots as cp
    ncol = max(1, min(len(legend), int(fig.get_figwidth() // 3.4)))
    cp._finish(fig, plt, path, title.lstrip(': '), legend=legend, ncol=ncol)


def _filters(t):
    import roman_trend
    return roman_trend.filter_order(t['filter'].unique())


def plot_vs_filter(within, dith, path, *, title='', crowd=None):
    """Repeatability vs filter: back-to-back floor (one detection), across-dither
    floor of one visit mean (raw and after the zeropoint model), and what the
    errors predict for each; right panel the excess over the errors and the
    SCA zeropoint rms."""
    import roman_catalog_plots as cp
    import roman_trend
    import matplotlib.pyplot as plt
    fl = roman_trend.filter_order(set(within['filter'] if len(within) else [])
                                  | set(dith['filter'] if len(dith) else []))
    x = np.arange(len(fl))
    w = within.set_index('filter').reindex(fl) if len(within) else None
    dd = dith.groupby('filter').first().reindex(fl) if len(dith) else None
    fig, axes = cp._grid(plt, 2, panel=(5.2, 3.8))
    ax, ax2 = axes
    items = []

    def line(a, y, color, ls, mk, label):
        a.plot(x, y, ls=ls, marker=mk, color=color, lw=1.5, ms=6)
        items.append((color, label, mk, ls))

    if w is not None:
        line(ax, w['floor_mmag'], cp._STAR, '-', 'o', 'back-to-back, one detection')
        line(ax, w['floor_expected_mmag'], cp._STAR, ':', '', 'back-to-back expected')
    if dd is not None:
        line(ax, dd['raw_floor_mmag'], cp._GALAXY, '-', 's',
             'across dithers, one visit mean, raw')
        line(ax, dd['model_floor_mmag'], cp._INK, '-', 'D',
             'across dithers, after the zeropoint model')
        line(ax, dd['raw_floor_expected_mmag'], cp._GALAXY, ':', '',
             'across dithers expected')
    ax.set_xticks(x)
    ax.set_xticklabels([f.upper() for f in fl])
    ax.set_ylabel('scatter of bright stars (mmag)', fontsize=9)
    ax.set_title('repeatability (stars with error < floor)', fontsize=10)
    ax.set_ylim(bottom=0)
    if w is not None:
        exc = [(np.sqrt(max(o ** 2 - e ** 2, 0)) if np.isfinite(o) and np.isfinite(e)
                else np.nan) for o, e in zip(w['floor_mmag'], w['floor_expected_mmag'])]
        ax2.plot(x, exc, '-o', color=cp._STAR, ms=6, lw=1.5)
    if dd is not None:
        ax2.plot(x, dd['raw_floor_excess_mmag'], '-s', color=cp._GALAXY, ms=6, lw=1.5)
        ax2.plot(x, dd['model_floor_excess_mmag'], '-D', color=cp._INK, ms=6, lw=1.5)
        ax2.plot(x, dd['zp_rms_mmag'], '--', marker='v', color=cp._ALL, ms=6, lw=1.2)
        items.append((cp._ALL, 'SCA zeropoint rms (model)', 'v', '--'))
    ax2.set_xticks(x)
    ax2.set_xticklabels([f.upper() for f in fl])
    ax2.set_ylabel('excess over errors (mmag, quadrature)', fontsize=9)
    ax2.set_title('systematic part', fontsize=10)
    ax2.set_ylim(bottom=0)
    legend = cp._legend(plt, items)
    return _done(fig, path, f'{title}: repeatability by filter', legend)


def plot_dither_repeat(rep, path, *, title=''):
    """Visit mean minus star mean vs magnitude (after the model), per filter, with
    the raw, model and expected scatter curves."""
    from matplotlib.colors import LogNorm
    import roman_catalog_plots as cp
    import matplotlib.pyplot as plt
    d, mag = rep['model'], rep['mag']
    st = rep['filters'].groupby('filter').first()
    filters = _filters(rep['raw'])
    fig, axes = cp._grid(plt, len(filters))
    for ax, f in zip(axes, filters):
        df_f, mf = d[d['filter'] == f], mag[mag['filter'] == f]
        ax.set_title(f.upper(), fontsize=10)
        if df_f.empty:
            continue
        lo, hi = np.nanpercentile(df_f['mean_mag'], [0.2, 99.8])
        h, xe, ye = np.histogram2d(df_f['mean_mag'], df_f['dmag1'], bins=(80, 80),
                                   range=((lo, hi), (-0.15, 0.15)))
        h = np.ma.masked_equal(h.T, 0)
        if h.count():
            ax.pcolormesh(xe, ye, h, cmap=cp._density_cmap(cp._STAR),
                          norm=LogNorm(1, max(2, h.max())), rasterized=True)
        for s in (1, -1):
            ax.plot(mf['mag'], s * mf['sigma_raw_mmag'] / 1000, color=cp._GALAXY, lw=1.5)
            ax.plot(mf['mag'], s * mf['sigma_model_mmag'] / 1000, color=cp._INK, lw=1.5)
            ax.plot(mf['mag'], s * mf['sigma_exp_mmag'] / 1000, color=cp._ALL, lw=1.2,
                    ls='--')
        ax.axhline(0, color=cp._TEXT, lw=0.6)
        ax.set_xlim(lo, hi)
        ax.set_ylim(-0.15, 0.15)
        ax.set_xlabel(f'{f.upper()} mean over visits (AB)', fontsize=9)
        ax.set_ylabel('visit mean - star mean (mag)', fontsize=9)
        if f in st.index:
            s = st.loc[f]
            cp._note(ax, f'raw {s["raw_floor_mmag"]:.1f}, model {s["model_floor_mmag"]:.1f} mmag'
                         f'\n(exp. {s["raw_floor_expected_mmag"]:.1f}, '
                         f'N={int(s["raw_n_floor"])})\n'
                         f'SCA zp rms {s["zp_rms_mmag"]:.1f} mmag')
    legend = cp._legend(plt, [(cp._GALAXY, 'raw ±1σ (one visit mean)', '', '-'),
                              (cp._INK, 'after the zeropoint model ±1σ', '', '-'),
                              (cp._ALL, 'expected from errors', '', '--')])
    return _done(fig, path, f'{title}: repeatability across dithers (stars seen '
                                        f'in several visits; density = after the model)', legend)


def plot_zp(zp, path, *, title=''):
    """Zeropoint per SCA (median over its cells with --dither-cell) per filter."""
    import roman_catalog_plots as cp
    import matplotlib.pyplot as plt
    filters = _filters(zp)
    fig, axes = cp._grid(plt, len(filters))
    cells = (zp['cell_x'] >= 0).any()
    for ax, f in zip(axes, filters):
        z = zp[(zp['filter'] == f) & zp['zp_mmag'].notna()]
        ax.set_title(f.upper(), fontsize=10)
        if z.empty:
            continue
        if cells:
            g = z.groupby('sca')['zp_mmag']
            s = g.median()
            e = g.apply(lambda v: 1.2533 * np.std(v) / np.sqrt(len(v)) if len(v) > 1
                        else np.nan)
        else:
            s = z.set_index('sca')['zp_mmag']
            e = z.set_index('sca')['zp_err_mmag']
        ax.errorbar(s.index, s.values, e.values, fmt='o', color=cp._STAR, ms=5, capsize=2)
        ax.axhline(0, color=cp._TEXT, lw=0.6)
        ax.set_xticks(range(1, 19, 2) if s.index.max() > 9 else sorted(s.index))
        ax.set_xlabel('SCA', fontsize=9)
        ax.set_ylabel('zeropoint (mmag, + = reads faint)', fontsize=9)
        cp._note(ax, f'rms {np.std(s.values):.1f} mmag')
    legend = cp._legend(plt, [(cp._STAR, 'median over cells' if cells else
                               'per SCA (bootstrap error)', 'o', '')])
    return _done(fig, path, f'{title}: SCA zeropoints from stars seen on several '
                                        f'SCAs (relative)', legend)


def plot_zp_cells(zp, f, cell, path, *, title=''):
    import matplotlib
    backend = matplotlib.get_backend()
    from roman_phot import make_bkg_mosaic_png
    if matplotlib.get_backend() != backend:
        matplotlib.use(backend)
    n = _SCA_FULL // cell
    z = zp[(zp['filter'] == f) & (zp['cell_x'] >= 0)]
    maps = {}
    for sca, g in z.groupby('sca'):
        a = np.full((n, n), np.nan)
        a[g['cell_y'].to_numpy(int), g['cell_x'].to_numpy(int)] = g['zp_mmag'].to_numpy(float)
        maps[int(sca)] = a
    vals = np.concatenate([m[np.isfinite(m)] for m in maps.values()]) if maps else []
    if not len(vals):
        return None
    with matplotlib.rc_context():
        make_bkg_mosaic_png(maps, path, superpixel=cell, stretch_mode='symmetric',
                            pct_lo=2, pct_hi=98, quiet=True,
                            title=title or f'{f.upper()} zeropoint per {cell}-px cell',
                            cbar_label='zeropoint (mmag, + = reads faint)',
                            note=f'{len(vals)} cells, rms {np.std(vals):.1f} mmag', dpi=130)
    _log(f'wrote {path}')
    return path


def plot_crowding(ct, path, *, title=''):
    """Bright-star floor and pull scatter vs contamination, per filter."""
    import roman_catalog_plots as cp
    import matplotlib.pyplot as plt
    filters = _filters(ct)
    fig, axes = cp._grid(plt, len(filters))
    for ax, f in zip(axes, filters):
        t = ct[ct['filter'] == f]
        ax.set_title(f.upper(), fontsize=10)
        x = np.arange(len(t))
        for name, color, mk in (('within', cp._STAR, 'o'), ('dither', cp._INK, 'D')):
            if f'{name}_floor_mmag' in t:
                ax.plot(x, t[f'{name}_floor_mmag'], '-', marker=mk, color=color, lw=1.5, ms=5)
                ax.plot(x, t[f'{name}_floor_expected_mmag'], ':', color=color, lw=1.2)
        ax.set_xticks(x)
        ax.set_xticklabels([f'<{h:g}' if np.isfinite(h) else f'≥{lo:g}'
                            for lo, h in zip(t['contam_lo'], t['contam_hi'])], fontsize=8)
        ax.set_xlabel(f'neighbour flux / star flux ({f.upper()})', fontsize=9)
        ax.set_ylabel('bright-star scatter (mmag)', fontsize=9)
        ax.set_ylim(bottom=0)
        if 'within_n_stars' in t:
            cp._note(ax, 'stars: ' + ' '.join(str(int(v)) for v in t['within_n_stars']),
                     loc='upper left')
    legend = cp._legend(plt, [(cp._STAR, 'back-to-back (one detection)', 'o', '-'),
                              (cp._INK, 'across dithers after model (one visit mean)', 'D', '-'),
                              (cp._TEXT, 'expected from errors', '', ':')])
    return _done(fig, path, f'{title}: repeatability vs crowding (catalogued '
                                        f'neighbours within the radius)', legend)


# ---------------------------------------------------------------------------
# Driver (called from roman_trend.main)
# ---------------------------------------------------------------------------

def run(df, rep, out, *, det_path, title, args, pointings=None):
    """The across-dither analysis and the repeatability-vs-filter summary.
    `rep`: roman-trend's back-to-back repeatability (dict of tables); `out`:
    name -> path. Returns the dither dict (empty tables when no star repeats)."""
    import roman_trend
    mode = getattr(args, 'dither', 'auto')
    dith = {'filters': rep['filters'].iloc[:0]}
    if mode != 'off' and (mode == 'on' or has_dithers(df)):
        dith = dither_repeatability(df, cell=args.dither_cell,
                                    visit_term=not args.no_dither_visit_term,
                                    floor_err=args.floor_err, min_stars=args.min_stars,
                                    n_boot=args.dither_boot)
        if dith['filters'].empty:
            _log('no star seen in two visits of one filter: no across-dither repeatability')
        else:
            if pointings is not None and len(pointings):
                p = pointings.copy()
                p['visit_id'] = p['exp_label'].str[:19]
                p = p.groupby('visit_id')[['v1_ra_deg', 'v1_dec_deg', 'pa_v3_deg']].median()
                dith['visits'] = dith['visits'].join(p, on='visit_id')
            within = rep['filters'][['filter', 'floor_mmag', 'floor_expected_mmag']] \
                .rename(columns={'floor_mmag': 'within_floor_mmag',
                                 'floor_expected_mmag': 'within_floor_expected_mmag'}) \
                if len(rep['filters']) else None
            ft = dith['filters']
            if within is not None:
                ft = ft.merge(within, on='filter', how='left')
            order = {f: i for i, f in enumerate(roman_trend.filter_order(ft['filter'].unique()))}
            ft = ft.sort_values(['filter', 'epoch_key'],
                                key=lambda c: c.map(order) if c.name == 'filter' else c)
            dith['filters'] = ft.reset_index(drop=True)
            for k in ('filters', 'mag', 'zp', 'visits'):
                dith[k].to_csv(out(f'dither_{k}.csv'), index=False, float_format='%.4f')
                _log(f'wrote {out(f"dither_{k}.csv")}')
            plot_dither_repeat(dith, out('dither_repeat.png'), title=title)
            plot_zp(dith['zp'], out('dither_zp.png'), title=title)
            if args.dither_cell:
                for f in _filters(dith['zp']):
                    plot_zp_cells(dith['zp'], f, args.dither_cell,
                                  out(f'dither_zp_cells_{f}.png'),
                                  title=f'{title}: {f.upper()} zeropoint per '
                                        f'{args.dither_cell}-px cell (+ = reads faint)')
            cols = ['filter', 'epoch', 'n_visits', 'n_stars', 'raw_floor_mmag',
                    'model_floor_mmag', 'raw_floor_expected_mmag', 'model_floor_excess_mmag',
                    'model_pull_sigma_faint', 'zp_rms_mmag', 'visit_rms_mmag']
            print(dith['filters'][[c for c in cols if c in dith['filters']]].to_string(
                index=False, float_format=lambda v: f'{v:.2f}'))
    if len(rep['filters']) or len(dith['filters']):
        plot_vs_filter(rep['filters'], dith['filters'], out('repeat_vs_filter.png'),
                       title=title)
    if args.crowd_radius and args.crowd_radius > 0:
        cat = roman_trend.catalog_path(det_path)
        if cat is None:
            _log('no catalog next to the detections table: no crowding analysis')
        else:
            ids = df['roman_source_id'].astype(str).unique()
            crowd = crowding(cat, ids, sorted(df['filter'].unique()), args.crowd_radius)
            ct = crowding_table(rep['offsets'], dith.get('model'), crowd,
                                floor_err=args.floor_err)
            if len(ct):
                ct.insert(1, 'radius_arcsec', args.crowd_radius)
                ct.to_csv(out('crowding.csv'), index=False, float_format='%.4f')
                _log(f'wrote {out("crowding.csv")}')
                plot_crowding(ct, out('crowding.png'), title=title)
    return dith
