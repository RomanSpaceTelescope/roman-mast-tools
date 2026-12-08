#!/usr/bin/env python
"""roman-ice-public: correct 1043 photometry with a public car-190 ice model release.

The car-190 ice response model (RST_commissioning activities/car-190-rcs-spectro-
trending; releases v1, v2, v3, ... in $ICE_MODEL_RELEASE_ROOT) gives, per detector
superpixel, the relative response S(d)/S(0) of the detector under an ice film of
thickness d(t) against the same detector with no ice, at any time and wavelength,
times a per-decon gray level. The L2 files are flat-fielded with a ground (no-ice)
flat, so a detection's measured flux is its true flux x P, with

    P = sum_l W_l S0_l [S(d)/S(0)]_l / sum_l W_l S0_l    x gray

W = the star's SED (photon weight) x the filter's per-SCA stpsf throughput, S0 = the
superpixel's no-ice transmission (IceResponseModel.band_response(no_ice_weight=True)).
Dividing by P is the zero-parameter correction (route R1 in
notebooks/ice_public_model_framework.md).

Subcommands
-----------
    check                       releases on the mount, and which have factors
    factors CATALOG --version v3 --out-dir DIR [--sca N] [--merge]
                                P per detection (point sources, --sources stars),
                                one part file per SCA (SLURM array: --sca $TASK)
    flatstats --version v3 --out-dir DIR [--sca N]
                                CAR-94 interim flat medians, pass times and the
                                model's LED band response per SCA x LED x pass
    reflat CATALOG --factors R1_DIR --stats DIR --out-dir DIR [--sca N] [--merge]
                                routes R2a / R2b per detection (CAR-94 re-flat)
    apply CATALOG --factors DIR --out-dir PROG/icecorr_<name>
                                the detections table with every flux column
                                divided by P (or a factor column), plus the
                                exposures table: roman-trend reads it as is

Each release is read with its own code snapshot (<release>/ice_response_model.py,
ice_response_core.py), so reader and h5 always match. Factor tables record the
release version and sha256 (factors.json).
"""

import argparse
import importlib.util
import json
import os
import sys
import time

import numpy as np

import roman_cmdlog

# Where the car-190 ice-response model releases (v1/, v2/, ...) live, and the
# CAR-94 interim flats: set these for your machine.
RELEASE_ROOT = os.environ.get('ICE_MODEL_RELEASE_ROOT', 'ice_response_model')
FLUX_COLS = ('flux', 'flux_aper', 'flux_psf', 'flux_aper_dumo', 'flux_psf_dumo')
BORDER = 4                 # science pixel + 4 = detector pixel (4088 -> 4096 grid)
LAM_STEP_NM = 2.0          # band grid for the model


def _log(msg):
    print(f'[roman_ice_public] {msg}', flush=True)


# --------------------------------------------------------------------------- #
# releases
# --------------------------------------------------------------------------- #
def releases(root=RELEASE_ROOT):
    """{version: manifest dict} of every release folder with a MANIFEST.json."""
    out = {}
    if not os.path.isdir(root):
        return out
    for v in sorted(os.listdir(root), key=lambda s: (len(s), s)):
        man = os.path.join(root, v, 'MANIFEST.json')
        if os.path.exists(man):
            with open(man) as f:
                out[v] = json.load(f)
    return out


class HybridModel:
    """Coating + optics of release A, ice thickness / validity / gray of release B
    ('A+B', e.g. 'v2+v3'). Both releases share the film code and optics (v2, v3: same
    n(lam), kappa, Snell, cos theta, 256 x 256 grid), so B's physical thickness goes
    straight into A's relative_response. the commissioning notes."""

    def __init__(self, a, core_a, b):
        self._ma, self._core, self._mb = a, core_a, b
        self.t_last_utc, self.t0_utc = b.t_last_utc, b.t0_utc

    def __getattr__(self, name):            # coating, optics, superpixel, quality: A
        if name in ('_ma', '_mb', '_core'):  # (not set yet: unpickling / copy)
            raise AttributeError(name)
        if name in ('_t_epoch', '_episode'):    # ice episodes follow the thickness: B
            return getattr(self._mb, name)
        return getattr(self._ma, name)

    def __repr__(self):
        return f'HybridModel(coating {self._ma!r}; thickness {self._mb!r})'

    def thickness(self, sca, x, y, t):
        return self._mb.thickness(sca, x, y, t)

    def gray(self, sca, x, y, t):
        return self._mb.gray(sca, x, y, t)

    def valid(self, t):
        return self._mb.valid(t)

    def response(self, sca, x, y, t, wavelength_nm=None, gray=True):
        a, core = self._ma, self._core
        sp = a.superpixel(sca, x, y)
        lam = a.wavelength_nm if wavelength_nm is None else np.atleast_1d(
            np.asarray(wavelength_nm, float))
        r = core.reflectance(a._amp[sp], a.wavelength_nm, a._mean, a._modes, lam)
        d = self._mb.thickness(sca, x, y, t)                     # (n, T), NaN where not valid
        P = core.relative_response(r, lam, d, a._cos_theta[sp], a.wavelength_nm, a._n,
                                   a._kappa, a._b, a._n_ref, a._snell)
        if gray:
            P = P * self._mb.gray(sca, x, y, t)[:, None, :]
        return np.transpose(P, (0, 2, 1))


def load_release(version, root=RELEASE_ROOT):
    """(IceResponseModel, ice_response_core module, manifest) of one release, read
    with that release's own reader code. `version`: a name under `root`, or the path
    of a release folder (MANIFEST.json + h5 + reader code). 'A+B' = HybridModel
    (A's coating, B's thickness); manifest = A's with B's last epoch."""
    if '+' in version and not os.path.exists(version):
        va, vb = version.split('+')
        b, _, man_b = load_release(vb, root)
        a, core_a, man_a = load_release(va, root)
        man = dict(man_a, hybrid=version, last_epoch_utc=man_b.get('last_epoch_utc'),
                   sha256=f"{man_a.get('sha256')}+{man_b.get('sha256')}")
        return HybridModel(a, core_a, b), core_a, man
    if os.path.isfile(os.path.join(version, 'MANIFEST.json')):
        # a release folder given as a path (e.g. a star-calibrated derived release)
        d = os.path.abspath(version)
        with open(os.path.join(d, 'MANIFEST.json')) as f:
            man = json.load(f)
    else:
        d = os.path.join(root, version)
        man = releases(root).get(version)
    if man is None:
        raise SystemExit(f'[roman_ice_public] no release {version!r} in {root}')
    for name in ('ice_response_core', 'ice_response_model'):
        sys.modules.pop(name, None)
    sys.path.insert(0, d)
    try:
        spec = importlib.util.spec_from_file_location('ice_response_model',
                                                      os.path.join(d, 'ice_response_model.py'))
        mod = importlib.util.module_from_spec(spec)
        sys.modules['ice_response_model'] = mod
        spec.loader.exec_module(mod)
        core = sys.modules['ice_response_core']
    finally:
        sys.path.remove(d)
    m = mod.IceResponseModel(os.path.join(d, man['file']))
    return m, core, man


# --------------------------------------------------------------------------- #
# inputs
# --------------------------------------------------------------------------- #
def _catalog_paths(catalog):
    import roman_trend
    det, exp, _ = roman_trend.find_inputs(catalog)
    return det, exp


def exposure_times(exp_table, exposures_root):
    """{exp_label: mid-time (numpy datetime64, UTC)}: (exp_start + exp_end) / 2 from
    each exposure's roman-phot metadata, exp_start from the catalog's exposures table
    when the metadata has no exp_end."""
    import pandas as pd
    e = pd.read_csv(exp_table, usecols=['exp_label', 'exp_start'])
    out = {}
    for lab, start in zip(e.exp_label, e.exp_start):
        t0 = np.datetime64(str(start)[:23])
        t1 = None
        meta = os.path.join(exposures_root, lab, f'{lab}_metadata.csv')
        if os.path.exists(meta):
            m = pd.read_csv(meta, nrows=1)
            if 'exp_end' in m and isinstance(m.exp_end.iloc[0], str):
                t1 = np.datetime64(m.exp_end.iloc[0][:23])
        out[lab] = t0 if t1 is None else t0 + (t1 - t0) / 2
    return out


class SEDs:
    """Per-star photon-weight SEDs from roman-seds ({prefix}_seds.npz: logfnu on
    lam_um); stars without one get the median SED of all stars (`kind` 'median'),
    or flat F_nu with no file."""

    def __init__(self, path=None):
        self.index, self.lam_nm, self.logfnu, self.median = {}, None, None, None
        if path:
            z = np.load(path, allow_pickle=True)
            self.lam_nm = z['lam_um'] * 1e3
            lf = z['logfnu'].astype(np.float64)
            bad = ~np.isfinite(lf)
            if bad.any():               # e.g. template gaps (zero flux): fill along lambda
                x = np.arange(lf.shape[1])
                for i in np.flatnonzero(bad.any(axis=1)):
                    ok = ~bad[i]
                    lf[i] = np.interp(x, x[ok], lf[i, ok]) if ok.any() else 0.0
            self.logfnu = lf
            self.index = {s: i for i, s in enumerate(z['roman_source_id'])}
            self.median = np.nanmedian(self.logfnu, axis=0)

    def weights(self, ids, lam_nm):
        """(n, L) relative F_nu on lam_nm (1 = flat) and the kind per star."""
        n = len(ids)
        if self.logfnu is None:
            return np.ones((n, lam_nm.size)), np.full(n, 'flat')
        rows = np.array([self.index.get(s, -1) for s in ids])
        kind = np.where(rows >= 0, 'star', 'median')
        lf = np.where(rows[:, None] >= 0, self.logfnu[np.maximum(rows, 0)], self.median[None, :])
        # interpolate log F_nu in log lambda; normalise at the band centre
        x = np.log(self.lam_nm)
        out = np.empty((n, lam_nm.size))
        xl = np.log(lam_nm)
        for i in range(n):
            out[i] = np.interp(xl, x, lf[i])
        out -= out[:, [lam_nm.size // 2]]
        return 10.0 ** out, kind


# --------------------------------------------------------------------------- #
# factors
# --------------------------------------------------------------------------- #
def no_ice_transmission(core, r, b):
    """S(0), the no-ice transmission (the denominator of core.film_response); the
    release's own function when it has one (v2 on), the same formula for v1."""
    if hasattr(core, 'no_ice_transmission'):
        return core.no_ice_transmission(r, b)
    rho, phi = np.abs(r), np.angle(r)
    c, psi = np.abs(b), np.angle(b)
    return (1.0 - rho ** 2) / (1.0 + c ** 2 * rho ** 2 + 2.0 * c * rho * np.cos(phi + psi))


THROUGHPUT_NPZ = None      # factors --throughput-npz: {FILTER_SCA: (2, n) lam um, T}


def band_grid(filt, sca, m):
    """(lambda nm, flat-F_nu photon weight) on a LAM_STEP_NM grid inside the model."""
    import roman_ice
    key = f'{filt.upper()}_{int(sca)}'
    if THROUGHPUT_NPZ is not None and key in THROUGHPUT_NPZ:
        lam_um, s = THROUGHPUT_NPZ[key]
    else:
        lam_um, s = roman_ice.throughput(filt, sca)
    lam = lam_um * 1e3
    on = s > 1e-4 * s.max()
    lo = max(lam[on].min(), m.wavelength_nm[0])
    hi = min(lam[on].max(), m.wavelength_nm[-1])
    grid = np.arange(lo, hi + 1e-9, LAM_STEP_NM)
    w = np.interp(grid, lam, s) / grid          # photon counting, flat F_nu
    return grid, w


class FlightQE:
    """Flight QE per 16 px superpixel (eswitzer QE2a, same 256 x 256 grid and romancal
    frame as the v3 ice model), as a band weight: qe(lam) at the star's superpixel
    over the SCA median (the stpsf throughput already has an SCA-level QE)."""

    def __init__(self, path):
        self.path = path
        self._sca = None

    def load(self, sca):
        if self._sca == sca:
            return
        import h5py
        with h5py.File(self.path, 'r') as f:
            i = list(f['sca'][:]).index(sca)
            self.lam = f['wavelength'][:]
            self.qe = f['qe'][i]                       # (L, 256, 256)
            self.med = f['qe_median'][i]               # (L,)
        self._sca = sca

    def shape(self, sca, xd, yd, lam):
        """(n, len(lam)) QE(superpixel) / QE(SCA median); 1 where not measured."""
        self.load(sca)
        r = self.qe[:, yd // 16, xd // 16] / self.med[:, None]       # (Lq, n)
        r = np.where(np.isfinite(r) & (r > 0), r, np.nan)
        out = np.empty((xd.size, lam.size))
        for j in range(xd.size):
            ok = np.isfinite(r[:, j])
            out[j] = np.interp(lam, self.lam[ok], r[ok, j]) if ok.sum() > 1 else 1.0
        return out


def _factors_at(m, core, s, xd, yd, t, lam, w0, fnu, qe=None, qe_mode='shape'):
    """Model terms at model positions (s, xd, yd) for one time; weights fixed.
    qe: (n, L) flight-QE shape weight; qe_mode 'shape' = S(0) x qe, 'noS0' = qe only
    (the measured QE already holds the coating loss: QE(t=0) x S(d)/S(0))."""
    P = m.response(s, xd, yd, t, lam, gray=False)[:, 0, :]          # (n, L): S(d)/S(0)
    sp = m.superpixel(s, xd, yd)
    r = core.reflectance(m._amp[sp], m.wavelength_nm, m._mean, m._modes, lam)
    _, _, b_l = core.optics_at(m.wavelength_nm, m._n, m._kappa, m._b, lam)
    S0 = no_ice_transmission(core, r, b_l[None, :])
    if qe is not None:
        S0 = qe if qe_mode == 'noS0' else S0 * qe
    W = w0[None, :] * fnu * S0
    ice = np.sum(W * P, axis=1) / np.sum(W, axis=1)
    gray = m.gray(s, xd, yd, t)[:, 0]
    Wf = w0[None, :] * S0                     # flat-SED version (SED sensitivity)
    ice_flat = np.sum(Wf * P, axis=1) / np.sum(Wf, axis=1)
    return dict(factor=ice * gray, factor_ice=ice, factor_gray=gray,
                factor_flat_sed=ice_flat * gray, d_nm=m.thickness(s, xd, yd, t)[:, 0])


def sca_map(m, core, sca, filt, t, n=32):
    """Flat-F_nu ice x gray factor P (S(d)/S(0), 1 = no ice) of one SCA and filter at
    time `t` on an n x n grid of science-pixel cell centres (roman-mosaic
    --ice-correction). Returns (centres px (n,), P (n, n) [y, x])."""
    lam, w0 = band_grid(filt, sca, m)
    c = (np.arange(n) + 0.5) * (4088.0 / n)
    yy, xx = np.meshgrid(c, c, indexing='ij')
    xd = np.clip(np.round(xx.ravel() + BORDER).astype(int), 0, 4095)
    yd = np.clip(np.round(yy.ravel() + BORDER).astype(int), 0, 4095)
    s = np.full(xd.size, int(sca))
    v = _factors_at(m, core, s, xd, yd, [str(t)], lam, w0, np.ones((1, lam.size)))
    return c, np.asarray(v['factor_flat_sed'], float).reshape(n, n)


def null_positions(null, sca, xd, yd):
    """[(s, x, y), ...] model positions for a spatial null / resolution test
    (notebooks/ice_public_model_framework.md, "Why the result can be trusted"):
    'sca+K' another SCA (same pixel), 'rot180', 'mirrorx', 'shift:N' (N px in x and y,
    wrapped), 'bin:N' (mean over an up to 8 x 8 grid of positions in the star's N-px
    block: the model at N px resolution; bin:4096 = one value per SCA). The factor is
    the mean over the positions."""
    s = np.full(xd.size, sca)
    if not null or null.startswith('time:'):
        return [(s, xd, yd)]
    if null.startswith('sca+'):
        return [((s - 1 + int(null[4:])) % 18 + 1, xd, yd)]
    if null == 'rot180':
        return [(s, 4095 - xd, 4095 - yd)]
    if null == 'mirrorx':
        return [(s, 4095 - xd, yd)]
    if null.startswith('shift:'):
        n = int(null[6:])
        return [(s, (xd + n) % 4096, (yd + n) % 4096)]
    if null.startswith('bin:'):
        n = int(null[4:])
        k = max(1, min(n // 16, 8))
        x0, y0 = (xd // n) * n, (yd // n) * n
        off = ((np.arange(k) + 0.5) * n / k).astype(int)
        return [(s, x0 + ox, y0 + oy) for oy in off for ox in off]
    raise SystemExit(f'[roman_ice_public] unknown --null {null!r}')


def detection_factors(m, core, det, t_mid, seds, null=None, tput_sca=None, qe=None,
                      qe_mode='shape'):
    """P per detection of one (exposure, SCA) group. det: DataFrame with
    roman_source_id, x, y (science pixels), sca, filter (all one exposure).
    `null`: evaluate the model elsewhere (null_positions); weights (SED, throughput)
    stay the star's own. `tput_sca`: that SCA's throughput instead of the star's.
    `qe`: FlightQE, the star's own superpixel QE shape in the weight (qe_mode)."""
    sca = int(det.sca.iloc[0])
    filt = det['filter'].iloc[0].upper()
    lam, w0 = band_grid(filt, tput_sca or sca, m)
    xd = np.clip(np.round(det.x.to_numpy() + BORDER).astype(int), 0, 4095)
    yd = np.clip(np.round(det.y.to_numpy() + BORDER).astype(int), 0, 4095)
    t = [str(t_mid)]
    fnu, kind = seds.weights(det.roman_source_id.to_numpy(), lam)
    pos = null_positions(null, sca, xd, yd)
    q = qe.shape(sca, xd, yd, lam) if qe is not None else None
    vals = [_factors_at(m, core, s, x, y, t, lam, w0, fnu, q, qe_mode) for s, x, y in pos]
    if len(vals) == 1:
        out = vals[0]
    else:
        with np.errstate(invalid='ignore'):
            out = {k: np.nanmean([v[k] for v in vals], axis=0) for k in vals[0]}
    s0 = np.full(xd.size, sca)
    sp = m.superpixel(s0, xd, yd)
    q = m.quality(s0, xd, yd)
    out.update(superpixel=sp, reportable=q['reportable'],
               ref_imputed=q.get('ref_imputed', np.zeros(sp.size, bool)), sed=kind)
    return out


def reverse_times(times, gap_h=12.0):
    """Time null: passes (exposures closer than gap_h) in reverse order; each exposure
    keeps its offset from its pass mean."""
    labs = sorted(times, key=lambda k: times[k])
    tt = np.array([times[k] for k in labs], dtype='datetime64[ms]')
    h = (tt - tt[0]) / np.timedelta64(1, 'h')
    grp = np.r_[0, np.cumsum(np.diff(h) > gap_h)]
    means = np.array([h[grp == g].mean() for g in range(grp.max() + 1)])
    new = h - means[grp] + means[::-1][grp]
    return {k: tt[0] + np.timedelta64(int(round(v * 3.6e6)), 'ms') for k, v in zip(labs, new)}


def run_factors(args):
    import pandas as pd
    det_path, exp_path = _catalog_paths(args.catalog)
    if exp_path is None:
        raise SystemExit('[roman_ice_public] the catalog has no exposures table')
    os.makedirs(os.path.join(args.out_dir, 'parts'), exist_ok=True)
    if args.merge:
        return merge_factors(args.out_dir)
    m, core, man = load_release(args.version)
    _log(f'{m}')
    prog = os.path.dirname(os.path.dirname(os.path.abspath(det_path)))
    times = exposure_times(exp_path, os.path.join(prog, 'exposures'))
    if args.null == 'time:reverse':
        times = reverse_times(times)
    last = np.datetime64(m.t_last_utc[:23])
    seds = SEDs(args.seds)
    qe = FlightQE(args.qe) if args.qe else None
    global THROUGHPUT_NPZ
    if args.throughput_npz:
        THROUGHPUT_NPZ = dict(np.load(args.throughput_npz))
    srcs = None
    if args.sources:
        srcs = set(pd.read_csv(args.sources, usecols=['roman_source_id']).roman_source_id)
    cols = ['roman_source_id', 'exp_label', 'filter', 'sca', 'kind', 'x', 'y']
    scas = [args.sca] if args.sca else list(range(1, 19))
    for sca in scas:
        t0 = time.time()
        parts = []
        for chunk in pd.read_csv(det_path, usecols=cols, chunksize=2_000_000):
            c = chunk[(chunk.sca == sca) & chunk.kind.isin(args.kinds)]
            if srcs is not None:
                c = c[c.roman_source_id.isin(srcs)]
            parts.append(c)
        d = pd.concat(parts, ignore_index=True)
        out = []
        for lab, g in d.groupby('exp_label', sort=True):
            tm = times.get(lab)
            if tm is None:
                continue
            f = detection_factors(m, core, g, tm, seds, null=args.null,
                                  tput_sca=args.throughput_sca, qe=qe,
                                  qe_mode=args.qe_mode)
            o = g[['roman_source_id', 'exp_label', 'filter', 'sca', 'x', 'y']].copy()
            for k, v in f.items():
                o[k] = v
            o['t_mid'] = str(tm)
            o['extrapolated'] = tm > last
            out.append(o)
        res = pd.concat(out, ignore_index=True) if out else pd.DataFrame()
        res.to_parquet(os.path.join(args.out_dir, 'parts', f'factors_sca{sca:02d}.parquet'),
                       index=False)
        _log(f'SCA {sca}: {len(res)} detections, {res.exp_label.nunique() if len(res) else 0} '
             f'exposures, {time.time() - t0:.0f} s')
    with open(os.path.join(args.out_dir, 'factors.json'), 'w') as f:
        json.dump(dict(version=args.version, sha256=man.get('sha256'),
                       release_utc=man.get('release_utc'), last_epoch_utc=m.t_last_utc,
                       catalog=os.path.abspath(det_path), seds=args.seds,
                       sources=args.sources, kinds=args.kinds, null=args.null,
                       throughput_sca=args.throughput_sca, qe=args.qe,
                       qe_mode=args.qe_mode if args.qe else None,
                       throughput_npz=args.throughput_npz), f, indent=1)
    return 0


def merge_factors(out_dir):
    import glob
    import pandas as pd
    parts = sorted(glob.glob(os.path.join(out_dir, 'parts', 'factors_sca*.parquet')))
    if len(parts) != 18:
        _log(f'warning: {len(parts)} of 18 SCA parts')
    t = pd.concat([pd.read_parquet(p) for p in parts], ignore_index=True)
    t.to_parquet(os.path.join(out_dir, 'factors.parquet'), index=False)
    _log(f'{len(t)} detections -> {out_dir}/factors.parquet')
    return 0


# --------------------------------------------------------------------------- #
# CAR-94 re-flat (routes R2a, R2b)
# --------------------------------------------------------------------------- #
CAR94_ROOT = os.environ.get('CAR94_FLAT_ROOT', 'CAR-94-Science-Monitor')
CAR94_PASSES = (11, 12, 13, 14, 16, 17)
LED_FILTERS = ('F062', 'F087', 'F106', 'F129', 'F158', 'F184')        # LED1..LED6
# LEDs whose flats stand for each filter (user, 2026-11-02): F146 = mean of LED4-6,
# F213 = LED6 (and R1 only, scored side by side)
FILTER_LEDS = {'F062': (1,), 'F087': (2,), 'F106': (3,), 'F129': (4,), 'F146': (4, 5, 6),
               'F158': (5,), 'F184': (6,), 'F213': (6,)}
CRDS_FLAT_CONTEXT = 'roman_0077.pmap'
APER_HALF = 3              # 7 x 7 px box for the flat ratio at a star


def _car94():
    """car94_flat_transfer from the v3 release snapshot (pass_times, read_flat)."""
    d = os.path.join(RELEASE_ROOT, 'v3')
    if d not in sys.path:
        sys.path.insert(0, d)
    import car94_flat_transfer
    return car94_flat_transfer


def run_flatstats(args):
    """Per SCA: median (dq == 0) of every CAR-94 flat, each LED's mid-time per pass,
    and the model's LED band response (median over a 16 x 16 superpixel sample)."""
    c = _car94()
    m, core, man = load_release(args.version)
    os.makedirs(os.path.join(args.out_dir, 'parts'), exist_ok=True)
    g = np.arange(128, 4096, 256)
    gx, gy = [v.ravel() for v in np.meshgrid(g, g)]
    for sca in ([args.sca] if args.sca else range(1, 19)):
        rows = []
        for p in CAR94_PASSES:
            times = c.pass_times(CAR94_ROOT, sca, p)
            for led in range(1, 7):
                data, dq, _ = c.read_flat(CAR94_ROOT, sca, LED_FILTERS[led - 1], p)
                ok = (dq == 0) & np.isfinite(data)
                tm = times[led]['mid_utc'][:23]
                L = m.led_band_response(np.full(gx.size, sca), gx, gy, [tm])[:, 0, led - 1]
                rows.append(dict(sca=sca, led=led, pass_=p, t_mid=tm,
                                 median=float(np.median(data[ok])), model_led=float(np.nanmedian(L))))
        with open(os.path.join(args.out_dir, 'parts', f'flatstats_sca{sca:02d}.json'), 'w') as f:
            json.dump(rows, f)
        _log(f'SCA {sca}: {len(rows)} flats')
    return 0


def _flatstats(stats_dir):
    import glob
    import pandas as pd
    rows = []
    for p in sorted(glob.glob(os.path.join(stats_dir, 'parts', 'flatstats_sca*.json'))):
        rows += json.load(open(p))
    t = pd.DataFrame(rows)
    if t.sca.nunique() != 18:
        raise SystemExit(f'[roman_ice_public] flatstats for {t.sca.nunique()} of 18 SCAs')
    # focal-plane level per LED and pass: median over SCAs (flats and model)
    fp = t.groupby(['led', 'pass_']).agg(flat_fp=('median', 'median'), model_fp=('model_led', 'median'))
    return t, fp


def _episode(m, t):
    """Model episode (decon cycle) of each time; the last one after the last epoch."""
    h = m.hours(t)
    k = np.clip(np.searchsorted(m._t_epoch, h, side='right') - 1, 0, m._t_epoch.size - 1)
    return m._episode[k]


def _crds_flat(sca, filt, start):
    import asdf
    import roman_crowdphot
    path = roman_crowdphot.crds_references(f'WFI{sca:02d}', filt, start, reftypes=('flat',),
                                           context=CRDS_FLAT_CONTEXT)['flat']
    with asdf.open(path, lazy_load=False, memmap=False) as a:
        r = a['roman']
        d = np.asarray(r['data'], np.float64)
        dq = np.asarray(r['dq'])
        pedigree = str(r['meta'].get('pedigree', ''))
    if d.shape[0] == 4096:                    # full frame -> science pixels
        d, dq = d[BORDER:-BORDER, BORDER:-BORDER], dq[BORDER:-BORDER, BORDER:-BORDER]
    return d, dq, os.path.basename(path), pedigree


def _box_mean(img, good, x, y, half=APER_HALF):
    """Mean of img over good pixels in a (2 half + 1)^2 box at each (x, y) (science px)."""
    n = img.shape[0]
    xi, yi = np.round(x).astype(int), np.round(y).astype(int)
    acc = np.zeros(x.size)
    cnt = np.zeros(x.size)
    for dy in range(-half, half + 1):
        for dx in range(-half, half + 1):
            xx, yy = np.clip(xi + dx, 0, n - 1), np.clip(yi + dy, 0, n - 1)
            g = good[yy, xx]
            acc += np.where(g, img[yy, xx], 0.0)
            cnt += g
    with np.errstate(invalid='ignore', divide='ignore'):
        return np.where(cnt > 0, acc / cnt, np.nan)


def run_reflat(args):
    import pandas as pd
    os.makedirs(os.path.join(args.out_dir, 'parts'), exist_ok=True)
    if args.merge:
        return merge_factors(args.out_dir)
    c = _car94()
    m, core, man = load_release(args.version)
    stats, fp = _flatstats(args.stats)
    for sca in ([args.sca] if args.sca else range(1, 19)):
        t0 = time.time()
        r1 = pd.read_parquet(os.path.join(args.factors, 'parts', f'factors_sca{sca:02d}.parquet'))
        r1['_t'] = r1.t_mid.astype('datetime64[ms]')
        st = stats[stats.sca == sca].set_index(['led', 'pass_'])
        pass_t = {p: np.datetime64(st.loc[(3, p), 't_mid'][:23]) for p in CAR94_PASSES}
        pass_ep = {p: int(_episode(m, [str(pass_t[p])])[0]) for p in CAR94_PASSES}
        out = []
        for filt, g in r1.groupby(r1['filter'].str.upper()):
            leds = FILTER_LEDS[filt]
            crds, cdq, crds_name, pedigree = _crds_flat(sca, filt, str(g._t.min()))
            if pedigree.lower() != 'ground':
                raise SystemExit(f'[roman_ice_public] {crds_name}: pedigree {pedigree!r}, '
                                 f'not ground: the L2 flat would carry ice (t_flat)')
            # nearest CAR-94 pass in the same decon episode, per exposure
            ep = _episode(m, [str(t) for t in g._t.unique()])
            pick = {}
            for t, e in zip(g._t.unique(), ep):
                cand = [p for p in CAR94_PASSES if pass_ep[p] == e]
                pick[t] = min(cand, key=lambda p: abs(pass_t[p] - t)) if cand else None
            g = g.assign(pass_=g._t.map(pick))
            for p, h in g.groupby('pass_'):
                x, y = h.x.to_numpy(), h.y.to_numpy()
                ratio = np.zeros(len(h))
                pj = np.zeros(len(h))
                xd = np.clip(np.round(x + BORDER).astype(int), 0, 4095)
                yd = np.clip(np.round(y + BORDER).astype(int), 0, 4095)
                for led in leds:
                    data, dq, _ = c.read_flat(CAR94_ROOT, sca, LED_FILTERS[led - 1], int(p))
                    f = fp.loc[(led, int(p))]
                    # C_true = C x <P_j(t_p)>_FP / <C>_FP: the focal-plane level from the model
                    cn = data / f.flat_fp * f.model_fp
                    good = (dq == 0) & (cdq == 0) & np.isfinite(cn) & (crds > 0)
                    ratio += _box_mean(cn / np.where(crds > 0, crds, np.nan), good, x, y)
                    tm = st.loc[(led, int(p)), 't_mid'][:23]
                    pj += m.led_band_response(np.full(xd.size, sca), xd, yd, [tm])[:, 0, led - 1]
                ratio /= len(leds)
                pj /= len(leds)
                o = h.drop(columns=['_t', 'pass_'] + [k for k in h if k.startswith('factor')]).copy()
                o['car94_pass'] = int(p)
                o['gap_h'] = ((h._t - pass_t[p]) / np.timedelta64(1, 'h')).to_numpy()
                o['crds_flat'] = crds_name
                o['factor_r2a'] = ratio
                o['factor_r2b'] = ratio * h.factor.to_numpy() / pj
                o['model_led_tp'] = pj
                o['factor_r1'] = h.factor.to_numpy()
                out.append(o)
            missing = g.pass_.isna().sum()
            if missing:
                _log(f'SCA {sca} {filt}: {missing} detections with no CAR-94 pass in their episode')
        res = pd.concat(out, ignore_index=True)
        res.to_parquet(os.path.join(args.out_dir, 'parts', f'factors_sca{sca:02d}.parquet'), index=False)
        _log(f'SCA {sca}: {len(res)} detections, {time.time() - t0:.0f} s')
    with open(os.path.join(args.out_dir, 'factors.json'), 'w') as f:
        json.dump(dict(route='R2', version=args.version, sha256=man.get('sha256'),
                       r1_factors=os.path.abspath(args.factors), stats=os.path.abspath(args.stats),
                       filter_leds=FILTER_LEDS, crds_context=CRDS_FLAT_CONTEXT,
                       aperture_box=2 * APER_HALF + 1), f, indent=1)
    return 0


# --------------------------------------------------------------------------- #
# apply
# --------------------------------------------------------------------------- #
def run_apply(args):
    import shutil
    import pandas as pd
    import roman_trend
    det_path, exp_path = _catalog_paths(args.catalog)
    prefix = roman_trend.table_layout(det_path)[0]
    fac = pd.read_parquet(os.path.join(args.factors, 'factors.parquet'),
                          columns=['roman_source_id', 'exp_label', 'x', 'y', args.column])
    fac = fac.rename(columns={args.column: '_f'})
    os.makedirs(args.out_dir, exist_ok=True)
    tmp = os.path.join(args.out_dir, f'.tmp-{prefix}_detections.parquet')
    import pyarrow as pa
    import pyarrow.parquet as pq
    writer, n_in, n_out = None, 0, 0
    keep = set(fac.exp_label)
    for chunk in pd.read_csv(det_path, chunksize=2_000_000):
        n_in += len(chunk)
        chunk = chunk[chunk.exp_label.isin(keep)]
        c = chunk.merge(fac, on=['roman_source_id', 'exp_label', 'x', 'y'], how='inner')
        for col in FLUX_COLS:
            for k in (col, f'{col}_err'):
                if k in c:
                    c[k] = c[k] / c['_f']
        if 'mag_ab' in c:
            c['mag_ab'] = c['mag_ab'] + 2.5 * np.log10(c['_f'])
        c = c.drop(columns='_f')
        tab = pa.Table.from_pandas(c, preserve_index=False)
        if writer is None:
            writer = pq.ParquetWriter(tmp, tab.schema)
        writer.write_table(tab.cast(writer.schema))
        n_out += len(c)
    writer.close()
    os.replace(tmp, os.path.join(args.out_dir, f'{prefix}_detections.parquet'))
    # roman-trend looks for {prefix}_exposures with the detections table's extension
    pd.read_csv(exp_path).to_parquet(os.path.join(args.out_dir, f'{prefix}_exposures.parquet'),
                                     index=False)
    shutil.copyfile(exp_path, os.path.join(args.out_dir, os.path.basename(exp_path)))
    with open(os.path.join(args.out_dir, 'icecorr.json'), 'w') as f:
        json.dump(dict(factors=os.path.abspath(args.factors), column=args.column,
                       catalog=os.path.abspath(det_path), rows_in=n_in, rows_out=n_out), f, indent=1)
    _log(f'{n_out} of {n_in} detections corrected ({args.column}) -> {args.out_dir}')
    return 0


# --------------------------------------------------------------------------- #
# scorecard
# --------------------------------------------------------------------------- #
TARGET_BIAS_PCT, TARGET_SCA_RMS_PCT = 0.2, 0.5       # user, 2026-11-02


def test_label(epoch, segment, segments_mode):
    """Which comparison an epoch's change is: A (time, same pixels), B (across
    decon 3, same pixels), C (across the PA change), C+B, or ref."""
    ep4 = epoch.startswith('EP4')
    n = int(epoch.split('P')[-1]) if ep4 else 0
    if segments_mode == 'none':
        if not ep4 or n == 1:
            return 'A'
        return 'C' if n == 2 else 'C+B'
    if segment == 1:
        return 'A'
    return 'ref' if n == 2 else 'B'


def scorecard(trend_csv, segments_mode, last_epoch_utc=None):
    """One row per filter x epoch: field bias, SCA / cell scatter, errors, test label."""
    import pandas as pd
    t = pd.read_csv(trend_csv)
    t = t[~t.epoch.eq(t.ref_epoch) | (t.segment > 1)] if 'segment' in t else t
    sca = t[(t.sca > 0) & (t.cell_x < 0)]
    cell = t[t.cell_x >= 0]
    field = t[(t.sca == 0) & (t.cell_x < 0)]
    rows = []
    last = (np.datetime64(last_epoch_utc[:23]) if last_epoch_utc else None)
    for (f, ep), g in field.groupby(['filter', 'epoch']):
        g = g.iloc[0]
        s = sca[(sca['filter'] == f) & (sca.epoch == ep)]
        c = cell[(cell['filter'] == f) & (cell.epoch == ep)]
        seg = int(g.get('segment', 1))
        if seg > 1 and ep == g.get('seg_ref_epoch'):
            continue
        r = dict(filter=f, epoch=ep, epoch_key=int(g.epoch_key), mjd=float(g.mjd),
                 segment=seg, test=test_label(ep, seg, segments_mode),
                 field_bias_pct=float(g.pct), field_bias_err_pct=float(g.pct_err),
                 n_stars=int(g.n_stars), n_sca=len(s),
                 sca_rms_pct=float(np.sqrt(np.mean(s.pct ** 2))) if len(s) else np.nan,
                 sca_std_pct=float(s.pct.std()) if len(s) > 1 else np.nan,
                 sca_err_med_pct=float(s.pct_err.median()) if len(s) else np.nan,
                 cell_rms_pct=float(np.sqrt(np.mean(c.pct ** 2))) if len(c) else np.nan,
                 cell_std_pct=float(c.pct.std()) if len(c) > 1 else np.nan,
                 cell_err_med_pct=float(c.pct_err.median()) if len(c) else np.nan)
        for k in ('sca', 'cell'):
            ex = r[f'{k}_std_pct'] ** 2 - r[f'{k}_err_med_pct'] ** 2
            r[f'{k}_excess_pct'] = float(np.sqrt(ex)) if ex > 0 else 0.0
        if last is not None and np.isfinite(r['mjd']):
            mjd0 = np.datetime64('1858-11-17T00:00:00')
            r['forecast'] = bool(mjd0 + np.timedelta64(int(r['mjd'] * 86400e3), 'ms') > last)
        r['pass_bias'] = abs(r['field_bias_pct']) < TARGET_BIAS_PCT
        r['pass_sca'] = r['sca_rms_pct'] < TARGET_SCA_RMS_PCT
        rows.append(r)
    return pd.DataFrame(rows).sort_values(['filter', 'epoch_key'])


def run_score(args):
    import pandas as pd
    out = []
    for spec in args.runs:
        name, path = spec.split('=', 1) if '=' in spec else (os.path.basename(spec.rstrip('/')), spec)
        csv = path if path.endswith('.csv') else sorted(
            __import__('glob').glob(os.path.join(path, '*_trend.csv')))[0]
        mode = 'none' if name.endswith('_none') else 'auto'
        last = None
        for v in ('v1', 'v2', 'v3', 'v4', 'v5'):
            if f'_{v}_' in f'_{name}_':
                last = releases().get(v, {}).get('last_epoch_utc')
        sc = scorecard(csv, mode, last)
        sc.insert(0, 'run', name)
        out.append(sc)
    t = pd.concat(out, ignore_index=True)
    os.makedirs(args.out_dir, exist_ok=True)
    t.to_csv(os.path.join(args.out_dir, 'scorecard.csv'), index=False)
    summ = t[t.test != 'ref'].groupby(['run', 'filter']).agg(
        bias_rms=('field_bias_pct', lambda x: float(np.sqrt(np.mean(x ** 2)))),
        bias_max=('field_bias_pct', lambda x: float(np.abs(x).max())),
        sca_rms_med=('sca_rms_pct', 'median'), sca_rms_max=('sca_rms_pct', 'max'),
        cell_rms_med=('cell_rms_pct', 'median'), pass_all=('pass_sca', 'all')).reset_index()
    summ.to_csv(os.path.join(args.out_dir, 'scorecard_summary.csv'), index=False)
    print(summ.round(3).to_string(index=False))
    return 0


# --------------------------------------------------------------------------- #
# check
# --------------------------------------------------------------------------- #
def run_check(args):
    rel = releases()
    if not rel:
        _log(f'no releases under {RELEASE_ROOT}')
        return 1
    for v, man in rel.items():
        done = os.path.exists(os.path.join(args.results, v, 'factors', 'factors.parquet'))
        print(f'{v:5s} released {man.get("release_utc", "?")[:16]}  last epoch '
              f'{str(man.get("last_epoch_utc", "?"))[:16]}  n_bin {man.get("n_bin", "?")}  '
              f'modes {man.get("n_modes", "?")}  factors: {"yes" if done else "NO"}')
    return 0


def _plots(args):
    import roman_ice_public_plots
    return roman_ice_public_plots.run_plots(args)


def _stars(args):
    import roman_ice_public_plots
    return roman_ice_public_plots.run_stars(args)


def _spectrum(args):
    import roman_ice_public_plots
    return roman_ice_public_plots.run_spectrum(args)


@roman_cmdlog.logged('roman-ice-public')
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    c = sub.add_parser('check', help='releases on the mount and which have results')
    c.add_argument('--results', default=os.path.join(os.environ.get('ROMAN_PHOT_OUTPUT_ROOT', '.'),
                                                     '01043', 'analysis', 'ice_public'),
                   help='results root (<root>/<version>/factors/)')
    f = sub.add_parser('factors', help='ice response factor per detection')
    f.add_argument('catalog', help='catalog folder or *_detections table')
    f.add_argument('--version', required=True, help='release, e.g. v3')
    f.add_argument('--out-dir', required=True)
    f.add_argument('--sca', type=int, help='one SCA (SLURM array task)')
    f.add_argument('--merge', action='store_true', help='join the 18 SCA parts')
    f.add_argument('--seds', help='roman-seds {prefix}_seds.npz (else flat F_nu)')
    f.add_argument('--sources', help='CSV with roman_source_id: only these stars')
    f.add_argument('--kinds', nargs='+', default=['point'])
    f.add_argument('--null', help='null test: sca+K, rot180, mirrorx, shift:N, bin:N, time:reverse')
    f.add_argument('--throughput-sca', type=int, help="this SCA's throughput for every star")
    f.add_argument('--qe', help='flight QE per superpixel (QE2a h5) in the band weight')
    f.add_argument('--throughput-npz', help='per filter x SCA throughputs (FILTER_SCA keys) '
                   'instead of stpsf (the commissioning notes)')
    f.add_argument('--qe-mode', choices=['shape', 'noS0'], default='shape',
                   help="shape: S(0) x QE/QE_median; noS0: QE/QE_median replaces S(0)")
    fs = sub.add_parser('flatstats', help='CAR-94 flat medians + model LED response')
    fs.add_argument('--version', default='v3')
    fs.add_argument('--out-dir', required=True)
    fs.add_argument('--sca', type=int)
    rf = sub.add_parser('reflat', help='routes R2a / R2b per detection (CAR-94 re-flat)')
    rf.add_argument('catalog')
    rf.add_argument('--factors', required=True, help='R1 factors folder (same version)')
    rf.add_argument('--stats', required=True, help='flatstats folder')
    rf.add_argument('--version', default='v3')
    rf.add_argument('--out-dir', required=True)
    rf.add_argument('--sca', type=int)
    rf.add_argument('--merge', action='store_true')
    sc = sub.add_parser('score', help='scorecard from roman-trend runs')
    sc.add_argument('runs', nargs='+', help='NAME=TREND_DIR_or_CSV (name ending _none = '
                                            'one-segment run; containing _vN_ = that release)')
    sc.add_argument('--out-dir', required=True)
    pl = sub.add_parser('plots', help='money plots from trend tables + scorecard')
    pl.add_argument('--raw', required=True, help='trend folder/CSV of the uncorrected table')
    pl.add_argument('--corr', required=True, help='trend folder/CSV of the corrected table')
    pl.add_argument('--scorecard', help='scorecard.csv (for the tests / versions figures)')
    pl.add_argument('--runs', nargs='+', help='scorecard runs for money_tests')
    pl.add_argument('--version-runs', nargs='+', help='scorecard runs for money_versions')
    pl.add_argument('--model-last-utc', help='shade the forecast from here on')
    pl.add_argument('--until', metavar='UTC', help='leave out epochs after this time (e.g. to drop a bad reduction)')
    pl.add_argument('--label', default='1043')
    pl.add_argument('--no-maps', action='store_true')
    pl.add_argument('--out-dir', required=True)
    sp = sub.add_parser('spectrum', help='money plots: change vs wavelength (needs the model)')
    sp.add_argument('--raw', required=True)
    sp.add_argument('--corr', required=True)
    sp.add_argument('--version', required=True, help='release the corrected trend used')
    sp.add_argument('--compare', help='another release drawn dashed')
    sp.add_argument('--epochs', nargs='+', default=['EP4 P1', 'EP4 P3', 'EP4 P5'])
    sp.add_argument('--label', default='1043')
    sp.add_argument('--out-dir', required=True)
    st = sub.add_parser('stars', help='per-star residual histograms per SCA (focal-plane mosaic)')
    st.add_argument('--corr-table', required=True, help='icecorr_<...> folder (corrected detections)')
    st.add_argument('--factors', required=True, help='factors folder used for that table')
    st.add_argument('--flux', default='aper_dumo')
    st.add_argument('--epochs', nargs='+', default=['EP3 P5', 'EP4 P1', 'EP4 P5'])
    st.add_argument('--bright-err', type=float, default=0.5, help='%% error cut for the histograms')
    st.add_argument('--label', default='1043')
    st.add_argument('--out-dir', required=True)
    a = sub.add_parser('apply', help='corrected detections table for roman-trend')
    a.add_argument('catalog')
    a.add_argument('--factors', required=True, help='factors folder (factors.parquet)')
    a.add_argument('--column', default='factor',
                   help='factor, factor_ice, factor_gray, factor_flat_sed; R2: factor_r2a, factor_r2b')
    a.add_argument('--out-dir', required=True,
                   help='a folder directly under the program folder (so --ee-correct '
                        'finds <program>/exposures)')
    args = ap.parse_args(argv)
    return {'check': run_check, 'factors': run_factors, 'flatstats': run_flatstats,
            'reflat': run_reflat, 'score': run_score, 'apply': run_apply,
            'plots': _plots, 'spectrum': _spectrum, 'stars': _stars}[args.cmd](args)


if __name__ == '__main__':
    sys.exit(main())
