#!/usr/bin/env python
"""Bright-star PSF subtraction and faint-companion search (issue #181).

A saturated star hides everything within a few hundred pixels under its
halo, spikes and grating streaks. This tool removes the star with an
empirical model built from *other* bright stars (reference differential
imaging, RDI) and searches what is left for faint point sources.
Saturation is handled by masking: the saturated core and every bad pixel
are simply missing data, in the target and in the references, and the
model is only fitted where both have pixels. No PSF model is assumed.

Two steps, like roman-epsf-lib:

    add  LIB  selection flags   saturated-star stamps (data - sky, bad = NaN)
                                + an ePSF of the unsaturated stars of each SCA
                                file, saved to LIB/stamps/FILTER/scaNN/LABEL.npz
    run  LIB --filter F         for each target star: pick, align and clean
                                references from the library, subtract them
                                (KLIP / PCA in annular zones), S/N map,
                                companion candidates, 5σ contrast curve from
                                injected fake companions
    status LIB                  stars per filter and SCA

The library is the reference pool. Stars of every SCA, exposure and program
of a filter can go in; the references for a target are the ones whose wings
correlate best with it, so the field dependence of the PSF is handled by
choosing (and the KLIP basis absorbs what is left). The same star in another
exposure is never used (`--min-ref-sep`): a real companion would be in the
reference too and subtract itself.

    # library from local L2 files of one exposure (all 18 SCAs, one filter)
    roman-psfsub add lib --l2-dir /data/roman/01043/l2 --program 1043 \\
        --exposure 2 --filters F158

    # straight from MAST
    roman-psfsub add lib --program 1043 --execution-plan 3 --pass 1 --exposure 2 \\
        --filters F158 --scas 1-18

    # subtract the 20 brightest stars and search for companions
    roman-psfsub run lib --filter F158 --top 20 --out-dir psfsub_f158

Method per target (details in docs/reference/psf-subtraction.md):

  1. Candidates: library stars of the same filter, at least --min-ref-sep
     arcsec from the target on the sky. Ranked by the correlation of their
     relative structure, image / own ring median - 1 (spikes, streaks, halo
     asymmetry), with the target's over r_in ... r_in + 40 px; the best
     3 x --n-refs are aligned to the target's sub-pixel centre (cubic
     spline), re-ranked, and the best --n-refs kept.
  2. Clean references: each reference is scaled to the target and compared
     with the median of all of them; compact > 6σ excesses (field stars and
     galaxies in the reference) are masked.
  3. Subtraction per annular zone (r_in to --r-out, width max(--dr, 0.2 r)):
     the zone's pixels that are good in the target and in every reference
     that covers >= 90 % of them; KLIP with K = --kl modes (and two
     baselines: the scaled median reference, and the target's own ring
     median = no reference at all).
  4. Detection: aperture sums (radius = ePSF FWHM, 1.5-3 px) on the
     residual; noise per separation = robust spread of the aperture sums in
     the ring; Student-t small-sample correction (Mawet et al. 2014) gives a
     false-alarm probability; candidates = local maxima above --snr.
  5. Throughput and contrast: fake companions (the SCA file's ePSF) at
     --n-inject angles per separation, ~10σ, subtracted again with the same
     references; the recovered fraction (injected - not injected residual,
     so noise cancels) corrects the candidate fluxes and the 5σ limit.

Outputs in --out-dir:
    psfsub_targets.csv      one row per target: position, saturated px, refs,
                            residual noise vs the no-reference baseline
    psfsub_refs.csv         references used per target (SCA, label, correlation)
    psfsub_contrast.csv     per target x separation x method: noise, throughput,
                            5σ limiting flux (MJy/sr x px) and AB magnitude
    psfsub_candidates.csv   local maxima above --snr: detector x, y, RA, Dec,
                            separation, angle, S/N, FPF, flux, AB mag, flags
    targets/<tag>.fits      target, residual per method, S/N map (stamp
                            pixels, header: star position, linear WCS)
    pages/<tag>.png         target, residual, S/N map, contrast curve
    psfsub_contrast.png     5σ limit vs separation for all targets
    psfsub_gain.png         residual noise / no-reference noise vs separation
"""

import argparse
import csv
import glob
import json
import os
import sys
import time
import warnings

import numpy as np

import roman_cmdlog

HALF = 128                  # stamp half size (px): stamps are 2 HALF + 1 square
CORE_HALF = 12              # ePSF stamp half size (25 px, roman_epsf.EPSF_SIZE)
MAX_STARS = 40              # saturated stars saved per SCA file (largest first)
MIN_SAT = 4                 # saturated px for a star
SATURATED = 2
N_REFS = 30
KL_MODES = (5, 10, 20)
KL_DETECT = 10
DR = 6.0                    # minimum zone width (px)
DR_FRAC = 0.2               # zone width = max(DR, DR_FRAC x r)
RANK_WIDTH = 40             # px: width of the ranking annulus
MIN_REF_SEP = 3.0           # arcsec: closer library stars are the target itself
CLEAN_NSIG = 20.0          # σ: only strong compact excesses (6σ also cut PSF structure: gain 10.4 → 8.8)
SPIKE_MAX = 24              # spike directions looked for (12 struts, often doubled)
SPIKE_DIST = 5.0            # px from a spike line: candidate flagged on_spike
CLEAN_MAX_AREA = 400        # px: larger excesses are PSF structure, not sources
COMPACT_LEN = 4.0           # px: major-axis sigma of a source blob
COMPACT_ELONG = 2.5         # major / minor axis of a source blob
ZONE_COVER = 0.9
RAY_IN, RAY_OUT = 2, 6      # px along the radial ray used by the self-model (both sides)
NOISE_RAY_IN, NOISE_RAY_OUT = 3, 15   # px along the ray for the local S/N background + noise
MAX_REF_NOISE = 0.0         # off (> 0: per-zone pixel-noise cut on the references; 2 halved the gain)
MIN_ZONE_REFS = 5
SNR_MIN = 5.0
N_INJECT = 6
INJECT_SNR = 10.0
GAUSS_5SIG_FPF = 2.866515718791939e-07   # one-sided 5σ
EPSF_MIN_STARS = 10
WING_MIN = 20.0             # sky σ: median just outside the core (r_sat + 2 ... + 6 px) of a real star
EPSF_MAX_STARS = 80



def _log(msg):
    print(f'[psfsub] {msg}', file=sys.stderr, flush=True)


def _bad_bits():
    from roman_fits import STACK_BAD_BITS
    return int(STACK_BAD_BITS) | SATURATED


# ---------------------------------------------------------------------------
# Reading one SCA file
# ---------------------------------------------------------------------------

def read_sca(missions, filename, retries=2):
    """(data float32, dq uint32, meta dict, wcs or None) of one L2 file."""
    last = None
    for attempt in range(retries + 1):
        try:
            af = missions.read_product(filename)
            try:
                r = af.tree['roman']
                m = r['meta']
                meta = {'filter': str(m['instrument']['optical_element']).upper(),
                        'detector': str(m['instrument']['detector']),
                        'pixel_area': float(m['photometry']['pixel_area'] or np.nan),
                        'photmjsr': float(m['photometry']['conversion_megajanskys'] or np.nan)}
                try:
                    meta['pa_aperture'] = float(m['pointing']['pa_aperture'])
                except Exception:       # noqa: BLE001 — old files
                    meta['pa_aperture'] = np.nan
                try:
                    wcs = m['wcs']
                except Exception:       # noqa: BLE001
                    wcs = None
                data = np.array(r['data'], dtype=np.float32)
                dq = np.array(r['dq'], dtype=np.uint32)
            finally:
                af.close()
            return data, dq, meta, wcs
        except Exception as e:      # expired URL, dropped connection, 5xx
            last = e
            if attempt < retries:
                _log(f'{filename}: {type(e).__name__}: {e}; retrying')
                time.sleep(5.0 * (attempt + 1))
    raise RuntimeError(f'could not read {filename}: {last}')


def local_wcs(wcs, x, y):
    """(ra, dec, cd 2x2 deg/px) at detector (x, y), from the gwcs by finite
    differences; NaNs without a WCS."""
    if wcs is None:
        return np.nan, np.nan, np.full((2, 2), np.nan)
    try:
        r0, d0 = wcs(x, y)
        r1, d1 = wcs(x + 1.0, y)
        r2, d2 = wcs(x, y + 1.0)
        c = np.cos(np.radians(d0))
        cd = np.array([[(r1 - r0) * c, (r2 - r0) * c], [d1 - d0, d2 - d0]])
        return float(r0), float(d0), cd
    except Exception:       # noqa: BLE001
        return np.nan, np.nan, np.full((2, 2), np.nan)


def sky_level(data, bad, step=7):
    """Clipped median and robust sigma of the good pixels (every step-th)."""
    v = data[::step, ::step][~bad[::step, ::step]]
    v = v[np.isfinite(v)]
    med = np.median(v)
    for _ in range(3):
        s = 1.4826 * np.median(np.abs(v - med))
        v = v[np.abs(v - med) < 3 * s]
        med = np.median(v)
    return float(med), float(1.4826 * np.median(np.abs(v - med)))


# ---------------------------------------------------------------------------
# Stars and stamps
# ---------------------------------------------------------------------------

def find_bright_stars(data, dq, bad, min_sat=MIN_SAT, spike_min=200):
    """Saturated stars (roman_psf_grating.find_saturated) with centres from
    point symmetry of the wings, or from the spikes for >= spike_min px."""
    import roman_psf_grating as pg
    good = (~bad).astype(np.float32)
    out = []
    for y, x, n in pg.find_saturated(dq, min_sat=min_sat):
        r_sat = np.sqrt(n / np.pi)
        yc, xc, how = y, x, 'blob'
        if spike_min and n >= spike_min:
            sc = pg.spike_center(data, good, y, x, r_sat)
            if sc is not None:
                yc, xc, how = sc[0], sc[1], 'spikes'
        if how == 'blob':
            yy, xx, ok = pg.refine_center(data, good, y, x, r_in=r_sat + 2,
                                          r_out=r_sat + 17, max_shift=3.0)
            if ok:
                yc, xc, how = yy, xx, 'symmetry'
        out.append(dict(y=float(yc), x=float(xc), n_sat=int(n), r_sat=float(r_sat),
                        centre=how))
    return out


def cut_stamp(img, y, x, half, fill=np.nan):
    """(2 half + 1)^2 stamp centred on pixel (round(y), round(x)); off-SCA = fill."""
    H, W = img.shape
    iy, ix = int(round(y)), int(round(x))
    s = np.full((2 * half + 1, 2 * half + 1), fill, dtype=np.float32)
    y0, y1 = max(0, iy - half), min(H, iy + half + 1)
    x0, x1 = max(0, ix - half), min(W, ix + half + 1)
    if y0 < y1 and x0 < x1:
        s[y0 - (iy - half):y1 - (iy - half), x0 - (ix - half):x1 - (ix - half)] = img[y0:y1, x0:x1]
    return s, iy, ix


def wing_snr(stamp, fy, fx, r_sat, sky_rms):
    """Median of the stamp at r_sat + 2 ... r_sat + 6 px in sky σ. A
    saturated star's wings are bright there (> 80σ on 1043 F158); saturated
    detector blobs (1043 SCA 8: 637 px, no halo, no spikes) are at ~0."""
    half = (stamp.shape[0] - 1) // 2
    rr, _ = radius_map(half, fy, fx)
    m = (rr >= r_sat + 2) & (rr <= r_sat + 6) & np.isfinite(stamp)
    return float(np.median(stamp[m]) / sky_rms) if m.sum() > 5 and sky_rms > 0 else np.nan


def epsf_stars(data_sub, bad, sky_rms, sat_stars, max_stars=EPSF_MAX_STARS):
    """(x, y) of bright, isolated, unsaturated stars for the file's ePSF:
    local maxima > 50 sky σ, no bad pixel within 3 px, no brighter pixel
    within 10 px, a 3x3 sum >= 1.8 x the peak (not a lone hot pixel), and
    clear of the saturated stars' halos (6 r_sat + 30 px)."""
    from scipy import ndimage
    d = np.where(bad | ~np.isfinite(data_sub), 0.0, data_sub)
    mx = ndimage.maximum_filter(d, size=21)
    pk = (d == mx) & (d > 50 * sky_rms)
    near_bad = ndimage.maximum_filter(bad.astype(np.uint8), size=7) > 0
    pk &= ~near_bad
    ys, xs = np.nonzero(pk)
    H, W = d.shape
    edge = (ys > CORE_HALF + 2) & (ys < H - CORE_HALF - 3) & (xs > CORE_HALF + 2) & (xs < W - CORE_HALF - 3)
    ys, xs = ys[edge], xs[edge]
    if ys.size == 0:
        return np.zeros(0), np.zeros(0)
    s3 = ndimage.uniform_filter(d, 3)[ys, xs] * 9
    keep = s3 >= 1.8 * d[ys, xs]
    for st in sat_stars:
        keep &= np.hypot(ys - st['y'], xs - st['x']) > 6 * st['r_sat'] + 30
    ys, xs = ys[keep], xs[keep]
    order = np.argsort(-d[ys, xs])[:max_stars]
    return xs[order].astype(float), ys[order].astype(float)


def add_file(lib, data, dq, meta, wcs, *, sca, label, cfg):
    """Stamps of one SCA file -> LIB/stamps/FILTER/scaNN/LABEL.npz."""
    filt = meta['filter']
    bad = ((dq & cfg['bad_bits']) > 0) | ~np.isfinite(data)
    sky, sky_rms = sky_level(data, bad)
    stars = find_bright_stars(data, dq, bad, min_sat=cfg['min_sat'],
                              spike_min=cfg['spike_center_min'])
    sub = (data - sky).astype(np.float32)
    sub[bad] = np.nan
    for st in stars:
        s, iy, ix = cut_stamp(sub, st['y'], st['x'], int(st['r_sat']) + 10)
        st['wing_snr'] = wing_snr(s, st['y'] - iy, st['x'] - ix, st['r_sat'], sky_rms)
    n_nowing = sum(not st['wing_snr'] >= WING_MIN for st in stars)
    stars = [st for st in stars if st['wing_snr'] >= WING_MIN][:cfg['max_stars']]
    half = cfg['half']
    stamps, rows = [], []
    for i, st in enumerate(stars):
        s, iy, ix = cut_stamp(sub, st['y'], st['x'], half)
        # other saturated stars' cores (their halos stay: KLIP sees them as
        # structure; the cleaning step masks the compact ones)
        yy, xx = np.mgrid[-half:half + 1, -half:half + 1]
        for j, o in enumerate(stars):
            if j == i:
                continue
            rm = 2.5 * np.sqrt(o['n_sat']) + 6
            dy, dx = o['y'] - iy, o['x'] - ix
            if abs(dy) < half + rm and abs(dx) < half + rm:
                s[np.hypot(yy - dy, xx - dx) <= rm] = np.nan
        ra, dec, cd = local_wcs(wcs, st['x'], st['y'])
        stamps.append(s)
        rows.append(dict(star=i, x=st['x'], y=st['y'], iy=iy, ix=ix, n_sat=st['n_sat'],
                         r_sat=st['r_sat'], centre=st['centre'], wing_snr=round(st['wing_snr'], 1),
                         ra=ra, dec=dec,
                         cd11=cd[0, 0], cd12=cd[0, 1], cd21=cd[1, 0], cd22=cd[1, 1]))
    # ePSF of the unsaturated stars: the fake companions of `run`
    epsf, einfo = None, {}
    xs, ys = epsf_stars(sub, bad, sky_rms, stars)
    if xs.size >= EPSF_MIN_STARS:
        try:
            import roman_epsf
            epsf, einfo = roman_epsf.build_epsf(sub, xs, ys, bad=bad)
        except Exception as e:      # noqa: BLE001 — no ePSF, `run` borrows one
            _log(f'{label} SCA {sca:02d}: ePSF failed ({type(e).__name__}: {e})')
    out_dir = os.path.join(lib, 'stamps', filt, f'sca{sca:02d}')
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, f'{label}.npz')
    info = dict(label=label, sca=int(sca), filter=filt, sky=sky, sky_rms=sky_rms, half=half,
                n_epsf_stars=int(xs.size), epsf_info=einfo, **{k: meta[k] for k in
                                                                ('pixel_area', 'photmjsr',
                                                                 'pa_aperture', 'detector')})
    tmp = path + '.tmp.npz'
    cols = list(rows[0]) if rows else []
    np.savez_compressed(tmp, stamps=np.array(stamps, np.float32).reshape(-1, 2 * half + 1, 2 * half + 1),
                        table=json.dumps(rows), info=json.dumps(info),
                        epsf=np.zeros((0, 0)) if epsf is None else epsf.astype(np.float32))
    os.replace(tmp, path)
    _log(f'{label} SCA {sca:02d} {filt}: {len(rows)} saturated stars '
         f'({n_nowing} saturated groups without wings dropped), '
         f'ePSF from {xs.size if epsf is not None else 0} stars -> {path}')
    return path, len(rows), cols


def cmd_add(args):
    import roman_psf_grating as pg
    res, files = pg.list_files(args)
    if not files:
        sys.exit('no L2 SCA files matched')
    cfg = dict(bad_bits=_bad_bits(), min_sat=args.min_sat, max_stars=args.max_stars,
               half=args.half, spike_center_min=args.spike_center_min)
    n = 0
    for k, (fn, filt, sca, label) in enumerate(sorted(files, key=lambda f: (f[3], f[2]))):
        path = os.path.join(args.lib, 'stamps', filt, f'sca{sca:02d}', f'{label}.npz')
        if os.path.exists(path) and not args.overwrite:
            _log(f'[{k + 1}/{len(files)}] {path} exists (--overwrite to redo)')
            continue
        try:
            data, dq, meta, wcs = read_sca(res.missions, fn)
            _, m, _ = add_file(args.lib, data, dq, meta, wcs, sca=sca, label=label, cfg=cfg)
            n += m
        except Exception as e:      # noqa: BLE001 — one bad file doesn't stop the run
            _log(f'[{k + 1}/{len(files)}] {fn}: FAILED {type(e).__name__}: {e}')
    _log(f'added {n} stars from {len(files)} file(s)')


# ---------------------------------------------------------------------------
# Library
# ---------------------------------------------------------------------------

class Pool:
    """Every star of one filter in the library: stamps (n, S, S), a table
    (dict of arrays) and per-file info / ePSF."""

    def __init__(self, lib, filt):
        paths = sorted(glob.glob(os.path.join(lib, 'stamps', filt.upper(), 'sca*', '*.npz')))
        if not paths:
            sys.exit(f'no stamps for {filt} in {lib}/stamps (run `roman-psfsub add` first)')
        stamps, rows, self.files = [], [], []
        for fi, p in enumerate(paths):
            z = np.load(p, allow_pickle=False)
            info = json.loads(str(z['info']))
            tab = json.loads(str(z['table']))
            e = z['epsf']
            info['epsf'] = e if e.size else None
            self.files.append(info)
            if not tab:
                continue
            stamps.append(z['stamps'])
            for r in tab:
                r.update(file=fi, label=info['label'], sca=info['sca'])
                rows.append(r)
            if 'wing_snr' not in tab[0]:        # libraries made before the check
                st = stamps[-1]
                for j, r in enumerate(tab):
                    r['wing_snr'] = wing_snr(st[j], r['y'] - r['iy'], r['x'] - r['ix'],
                                             r['r_sat'], info['sky_rms'])
        self.stamps = np.concatenate(stamps) if stamps else np.zeros((0, 1, 1), np.float32)
        star = np.array([r['wing_snr'] >= WING_MIN for r in rows], bool)
        if not star.all():
            _log(f'{filt}: {int((~star).sum())} saturated groups without wings left out')
            self.stamps = self.stamps[star]
            rows = [r for r, ok in zip(rows, star) if ok]
        self.half = (self.stamps.shape[1] - 1) // 2
        keys = rows[0].keys() if rows else ()
        self.t = {k: np.array([r[k] for r in rows]) for k in keys}
        self.n = len(rows)
        self.filter = filt.upper()

    def rel(self, k):
        """Star k's relative structure (relative() on its own centre),
        cached: the first ranking pass compares every target with every
        star."""
        if not hasattr(self, '_rel'):
            self._rel = {}
        if k not in self._rel:
            fy, fx = self.frac(k)
            rr, _ = radius_map(self.half, fy, fx)
            self._rel[k] = relative(self.stamps[k], rr, self.half).astype(np.float32)
        return self._rel[k]

    def tag(self, i):
        return f'{self.t["label"][i]}_sca{int(self.t["sca"][i]):02d}_s{int(self.t["star"][i]):02d}'

    def frac(self, i):
        return self.t['y'][i] - self.t['iy'][i], self.t['x'][i] - self.t['ix'][i]

    def epsf(self, i):
        """The star's file ePSF, else one from the same SCA, else any."""
        f = self.files[int(self.t['file'][i])]
        if f['epsf'] is not None:
            return f['epsf'], f['epsf_info']
        same = [g for g in self.files if g['epsf'] is not None and g['sca'] == f['sca']]
        anyf = [g for g in self.files if g['epsf'] is not None]
        g = (same or anyf or [None])[0]
        if g is None:
            sys.exit(f'no ePSF in the library for {self.filter} (each file needs >= '
                     f'{EPSF_MIN_STARS} unsaturated stars)')
        return g['epsf'], g['epsf_info']

    def sky_sep(self, i):
        """Arcsec from star i to every star (inf without a WCS)."""
        ra, dec = np.radians(self.t['ra'].astype(float)), np.radians(self.t['dec'].astype(float))
        c = (np.sin(dec[i]) * np.sin(dec) + np.cos(dec[i]) * np.cos(dec) * np.cos(ra - ra[i]))
        sep = np.degrees(np.arccos(np.clip(c, -1, 1))) * 3600
        return np.where(np.isfinite(sep), sep, np.inf)

    def pixscale(self, i):
        cd = np.array([[self.t['cd11'][i], self.t['cd12'][i]], [self.t['cd21'][i], self.t['cd22'][i]]])
        s = np.sqrt(abs(np.linalg.det(cd))) * 3600
        return float(s) if np.isfinite(s) and s > 0 else 0.11


def cmd_status(args):
    for fdir in sorted(glob.glob(os.path.join(args.lib, 'stamps', '*'))):
        filt = os.path.basename(fdir)
        p = Pool(args.lib, filt)
        scas = np.bincount(p.t['sca'].astype(int), minlength=19)[1:] if p.n else np.zeros(18, int)
        n_epsf = sum(f['epsf'] is not None for f in p.files)
        print(f'{filt}: {p.n} stars in {len(p.files)} files ({n_epsf} with an ePSF), '
              f'stamp {2 * p.half + 1} px')
        print('   per SCA: ' + ' '.join(f'{k + 1}:{v}' for k, v in enumerate(scas) if v))


# ---------------------------------------------------------------------------
# Geometry helpers
# ---------------------------------------------------------------------------

def radius_map(half, fy, fx):
    yy, xx = np.mgrid[-half:half + 1, -half:half + 1].astype(float)
    return np.hypot(yy - fy, xx - fx), np.degrees(np.arctan2(yy - fy, xx - fx)) % 360


def ring_median(img, rr, r_max):
    """Median and robust σ of the finite pixels per 1-px ring; (rmax+1,)."""
    ri = np.floor(rr).astype(int)
    ok = np.isfinite(img) & (ri <= r_max)
    ri, v = ri[ok], img[ok]
    order = np.lexsort((v, ri))
    ri, v = ri[order], v[order]
    med = np.full(r_max + 1, np.nan)
    sig = np.full(r_max + 1, np.nan)
    bounds = np.searchsorted(ri, np.arange(r_max + 2))
    for r in range(r_max + 1):
        a, b = bounds[r], bounds[r + 1]
        if b - a >= 5:
            seg = v[a:b]
            m = seg[(b - a) // 2] if (b - a) % 2 else 0.5 * (seg[(b - a) // 2 - 1] + seg[(b - a) // 2])
            med[r] = m
            sig[r] = 1.4826 * np.median(np.abs(seg - m))
    return med, sig


def ring_model(img, rr, r_max):
    """The image's own ring-median image (the no-reference model)."""
    med, _ = ring_median(img, rr, r_max)
    ri = np.clip(np.floor(rr).astype(int), 0, r_max)
    return np.where(rr <= r_max, med[ri], np.nan)


def ray_stack(img, fy, fx, k_in, k_out):
    """(n, S, S): for every pixel, the pixels along its radial ray from the
    star at k_in..k_out px inwards and outwards (nearest pixel, no
    interpolation; NaN off the stamp)."""
    half = (img.shape[0] - 1) // 2
    S = img.shape[0]
    _, tt = radius_map(half, fy, fx)
    uy, ux = np.sin(np.radians(tt)), np.cos(np.radians(tt))
    yy, xx = np.mgrid[0:S, 0:S].astype(float)
    ks = [k for k in range(-k_out, k_out + 1) if abs(k) >= k_in]
    stack = np.full((len(ks), S, S), np.nan, np.float32)
    for q, k in enumerate(ks):
        iy = np.rint(yy + k * uy).astype(int)
        ix = np.rint(xx + k * ux).astype(int)
        ok = (iy >= 0) & (iy < S) & (ix >= 0) & (ix < S)
        stack[q][ok] = img[iy[ok], ix[ok]]
    return stack


def polar_model(img, fy, fx, r_max, k_in=RAY_IN, k_out=RAY_OUT):
    """The image's own spike-aware model: at every pixel, the median of the
    pixels along its radial ray (ray_stack, k_in..k_out px; the pixel and its
    immediate neighbours are left out so a companion barely models itself).
    Spikes, streaks and halo lobes are radial, so they stay in the model; a
    point source is rejected. A polar resample + radial median (roman-halo,
    PR #173) blurred the 2 px spikes and left lines along them."""
    half = (img.shape[0] - 1) // 2
    rr, _ = radius_map(half, fy, fx)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        out = np.nanmedian(ray_stack(img, fy, fx, k_in, k_out), axis=0)
    return np.where(np.isfinite(img) & (rr <= r_max), out, np.nan).astype(np.float32)


def local_background(apm, sig_ring, rr, fy, fx, k_in=NOISE_RAY_IN, k_out=NOISE_RAY_OUT):
    """(value, noise) of the aperture sums with a local background and noise
    along each pixel's radial ray: value = ap - ray median, noise = max(ring
    σ, ray robust σ). Spike and streak residuals are coherent along the ray
    (taken out by the median) and noisier than the ring (the max); with the
    ring σ alone every spike was a line of 5σ candidates."""
    st = ray_stack(apm, fy, fx, k_in, k_out)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        med = np.nanmedian(st, axis=0)
        sig = 1.4826 * np.nanmedian(np.abs(st - med[None]), axis=0)
    ri = np.clip(np.floor(rr).astype(int), 0, len(sig_ring) - 1)
    return apm - np.where(np.isfinite(med), med, 0.0), np.fmax(sig_ring[ri], sig)


def shift_stamp(s, dy, dx):
    """Sub-pixel shift (cubic spline) with the NaN mask carried (grown by
    the interpolation footprint)."""
    from scipy import ndimage
    bad = ~np.isfinite(s)
    if abs(dy) < 1e-3 and abs(dx) < 1e-3:
        return s.copy()
    f = np.where(bad, 0.0, s).astype(np.float64)
    out = ndimage.shift(f, (dy, dx), order=3, mode='constant', cval=0.0)
    b = ndimage.shift(bad.astype(np.float64), (dy, dx), order=1, mode='constant', cval=1.0)
    b = ndimage.binary_dilation(b > 0.01)
    out[b] = np.nan
    return out.astype(np.float32)


def zone_edges(r_in, r_out, dr=DR, frac=DR_FRAC):
    e = [float(r_in)]
    while e[-1] < r_out:
        e.append(min(r_out, e[-1] + max(dr, frac * e[-1])))
    if len(e) > 2 and e[-1] - e[-2] < 0.5 * dr:
        e.pop(-2)
    return np.array(e)


# ---------------------------------------------------------------------------
# Subtraction
# ---------------------------------------------------------------------------

def klip(t, R, modes):
    """KLIP (Soummer et al. 2012) on one zone: t (p,), R (n, p) without NaN.
    Returns {K: residual (p,)}; the zone means are removed."""
    t0 = t - t.mean()
    Z = R - R.mean(axis=1, keepdims=True)
    C = Z @ Z.T
    w, V = np.linalg.eigh(C)
    order = np.argsort(w)[::-1]
    w, V = w[order], V[:, order]
    keep = w > w[0] * 1e-10
    w, V = w[keep], V[:, keep]
    basis = (V.T @ Z) / np.sqrt(w)[:, None]
    coef = basis @ t0
    out = {}
    for K in modes:
        k = min(int(K), basis.shape[0])
        out[K] = t0 - coef[:k] @ basis[:k]
    return out


def scaled_median(t, R):
    """t - a x median(R normalised to t), least squares a, zone means removed."""
    t0 = t - t.mean()
    sc = (R @ t) / np.maximum((R * R).sum(axis=1), 1e-30)
    m = np.median(R * sc[:, None], axis=0)
    m = m - m.mean()
    a = (m @ t0) / max(m @ m, 1e-30)
    return t0 - a * m


def relative(img, rr, r_max):
    """image / its ring median - 1 (structure independent of brightness)."""
    mod = ring_model(img, rr, r_max)
    with np.errstate(invalid='ignore', divide='ignore'):
        return np.where(mod > 0, img / mod - 1.0, np.nan)


def rank_refs(T, refs, rr, r_in, r_rank, rel_t=None, rels=None):
    """Correlation of relative structure over r_in..r_rank, and coverage of
    the target's good pixels there. rels = the references' relative images
    when already known (Pool.rel), else computed on the target's centre."""
    sel = (rr >= r_in) & (rr <= r_rank)
    rel_t = relative(T, rr, int(r_rank) + 1) if rel_t is None else rel_t
    a = rel_t[sel]
    ga = np.isfinite(a)
    corr = np.full(len(refs), -1.0)
    cover = np.zeros(len(refs))
    for k, s in enumerate(refs):
        b = (rels[k] if rels is not None else relative(s, rr, int(r_rank) + 1))[sel]
        ok = ga & np.isfinite(b)
        cover[k] = ok.sum() / max(ga.sum(), 1)
        if ok.sum() < 50:
            continue
        x, y = a[ok] - a[ok].mean(), b[ok] - b[ok].mean()
        d = np.sqrt((x * x).sum() * (y * y).sum())
        corr[k] = (x * y).sum() / d if d > 0 else -1
    return corr, cover


def compact_labels(lab, n, max_area=CLEAN_MAX_AREA, max_len=COMPACT_LEN, max_elong=COMPACT_ELONG):
    """Labels of the round, compact blobs (sources) among lab's 1..n: area
    2..max_area, second-moment major axis sigma <= max_len px and major /
    minor <= max_elong. Spike pieces (a spike at a slightly different angle
    in another SCA's star stands out against the median) are long and thin."""
    from scipy import ndimage
    idx = np.arange(1, n + 1)
    area = ndimage.sum_labels(np.ones(lab.shape), lab, idx)
    yy, xx = np.indices(lab.shape, dtype=float)
    my = ndimage.mean(yy, lab, idx)
    mx = ndimage.mean(xx, lab, idx)
    syy = ndimage.mean(yy * yy, lab, idx) - my * my
    sxx = ndimage.mean(xx * xx, lab, idx) - mx * mx
    sxy = ndimage.mean(xx * yy, lab, idx) - mx * my
    tr, det = syy + sxx, syy * sxx - sxy * sxy
    disc = np.sqrt(np.maximum(tr * tr / 4 - det, 0))
    l1 = tr / 2 + disc
    l2 = np.maximum(tr / 2 - disc, 1 / 12.0)
    ok = (area >= 2) & (area <= max_area) & (np.sqrt(l1) <= max_len) & (np.sqrt(l1 / l2) <= max_elong)
    return idx[ok]


def clean_refs(T, refs, rr, r_in, r_out, nsig=CLEAN_NSIG, max_area=CLEAN_MAX_AREA):
    """Scale each aligned reference to the target per zone (same zones as
    `subtract`) and mask its compact excesses (field sources) against the
    median of all of them. Returns (scaled cleaned refs, their median, masked
    px per ref); the median fills each reference's few missing pixels in
    `subtract` (2 % of L2 pixels are bad: intersecting 30 references would
    lose half the zone)."""
    from scipy import ndimage
    R = np.array(refs, dtype=np.float32)
    edges = zone_edges(r_in, r_out)
    scaled = np.full_like(R, np.nan)
    for a, b in zip(edges[:-1], edges[1:]):
        z = (rr >= a) & (rr < b)
        tz = T[z]
        for k in range(len(R)):
            rz = R[k][z]
            ok = np.isfinite(tz) & np.isfinite(rz)
            if ok.sum() < 20:
                continue
            sc = (rz[ok] @ tz[ok]) / max((rz[ok] ** 2).sum(), 1e-30)
            scaled[k][z] = rz * sc
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        med = np.nanmedian(scaled, axis=0)
    n_masked = np.zeros(len(R), int)
    for k in range(len(R)):
        d = scaled[k] - med
        _, sig = ring_median(d, rr, int(r_out) + 1)
        ri = np.clip(np.floor(rr).astype(int), 0, int(r_out) + 1)
        hi = (d > nsig * sig[ri]) & (rr >= r_in) & (rr <= r_out)
        hi &= np.isfinite(d)
        lab, n = ndimage.label(hi, structure=np.ones((3, 3), bool))
        if n == 0:
            continue
        src = np.isin(lab, compact_labels(lab, n, max_area))
        src = ndimage.binary_dilation(src, iterations=2)
        scaled[k][src] = np.nan
        n_masked[k] = int(src.sum())
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        med = np.nanmedian(scaled, axis=0)
    return list(scaled), med, n_masked


def pixel_noise(img):
    """Pixel-to-pixel noise image: |x - right neighbour| / sqrt 2 (NaN-safe);
    its median over a zone is proportional to the pixel σ."""
    d = np.full(img.shape, np.nan, np.float32)
    d[:, :-1] = np.abs(img[:, 1:] - img[:, :-1]) / np.sqrt(2)
    return d


def subtract(T, refs, fill, rr, r_in, r_out, modes, zone_cover=ZONE_COVER,
             min_refs=MIN_ZONE_REFS, max_noise=MAX_REF_NOISE, noise=None, self_model=None,
             self_in_klip=False):
    """Residual images {method: (S, S)} for methods 'radial', 'polar', 'median', K in
    modes; NaN outside the subtracted zones. refs = clean_refs' scaled
    references, fill = their median (stands in for a reference's missing
    pixels). Per zone, only references whose pixel noise (scaled to the
    target) is <= max_noise x the target's are used (at least min_refs, the
    quietest): a faint reference scaled up 20x brings 20x its sky noise.
    noise = (target, refs) pixel_noise images, computed when None. Also
    (r0, r1, n refs, n px, median noise ratio of the refs used) per zone.
    self_model (polar_model of the target) = the 'polar' baseline, and one
    more KLIP reference (always kept) with self_in_klip."""
    S = T.shape
    out = {m: np.full(S, np.nan, np.float32) for m in ['radial', 'polar', 'median', *modes]}
    rad = T - ring_model(T, rr, int(np.ceil(r_out)) + 1)
    pol = T - self_model if self_model is not None else None
    R = np.array(refs)
    good_r = np.isfinite(R)
    nT, nR = noise if noise is not None else (pixel_noise(T), np.array([pixel_noise(r) for r in R]))
    used = []
    for a, b in zip(zone_edges(r_in, r_out)[:-1], zone_edges(r_in, r_out)[1:]):
        pix = (rr >= a) & (rr < b) & np.isfinite(T) & np.isfinite(fill)
        if pix.sum() < 30:
            continue
        cov = good_r[:, pix].mean(axis=1)
        keep = np.flatnonzero(cov >= zone_cover)
        if keep.size < min_refs:
            continue
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)
            ratio = np.nanmedian(nR[keep][:, pix], axis=1) / np.nanmedian(nT[pix])
        quiet = ratio <= max_noise if max_noise and max_noise > 0 else np.ones(keep.size, bool)
        if quiet.sum() < min_refs:
            quiet = np.zeros(keep.size, bool)
            quiet[np.argsort(ratio)[:min_refs]] = True
        keep, ratio = keep[quiet], ratio[quiet]
        t = T[pix].astype(np.float64)
        Rz = R[keep][:, pix].astype(np.float64)
        Rz = np.where(np.isfinite(Rz), Rz, fill[pix][None, :])
        out['median'][pix] = scaled_median(t, Rz)
        if pol is not None:
            sm = self_model[pix].astype(np.float64)
            out['polar'][pix] = pol[pix] - np.nanmean(pol[pix])
            if self_in_klip and np.isfinite(sm).all():
                Rz = np.vstack([Rz, sm[None, :]])
        for K, res in klip(t, Rz, modes).items():
            out[K][pix] = res
        rz = rad[pix]
        out['radial'][pix] = rz - np.nanmean(rz)
        used.append((float(a), float(b), int(keep.size), int(pix.sum()), float(np.median(ratio))))
    return out, used


# ---------------------------------------------------------------------------
# Detection and contrast
# ---------------------------------------------------------------------------

def aperture_map(res, r_ap):
    """Aperture sums of radius r_ap at every pixel, scaled up for missing
    pixels (NaN where < 80 % of the aperture is covered)."""
    from scipy import ndimage
    h = int(np.ceil(r_ap))
    yy, xx = np.mgrid[-h:h + 1, -h:h + 1]
    k = (np.hypot(yy, xx) <= r_ap).astype(float)
    ok = np.isfinite(res)
    s = ndimage.convolve(np.where(ok, res, 0.0).astype(float), k, mode='constant')
    c = ndimage.convolve(ok.astype(float), k, mode='constant') / k.sum()
    with np.errstate(invalid='ignore', divide='ignore'):
        return np.where(c >= 0.8, s / c, np.nan)


def noise_curve(apm, rr, r_max):
    """Robust σ of the aperture sums per 1-px ring."""
    _, sig = ring_median(apm, rr, r_max)
    return sig


def rms_curve(apm, rr, r_max, width=3, trim=0.01):
    """rms of the aperture sums in rings r ± width, 1 % trimmed at each end:
    unlike the robust σ, it counts spike and streak residuals (a few % of a
    ring) as noise. Used for the subtraction gain."""
    ri = np.floor(rr).astype(int)
    out = np.full(r_max + 1, np.nan)
    for r in range(r_max + 1):
        v = apm[(np.abs(ri - r) <= width) & np.isfinite(apm)]
        if v.size < 30:
            continue
        lo, hi = np.quantile(v, [trim, 1 - trim])
        out[r] = np.std(v[(v >= lo) & (v <= hi)])
    return out


def t_threshold(r, r_ap, fpf=GAUSS_5SIG_FPF):
    """Student-t threshold (in σ) with the same false-alarm probability as a
    Gaussian 5σ, for n = 2πr / 2r_ap resolution elements at r (Mawet et al.
    2014), including the sqrt(1 + 1/n) term."""
    from scipy import stats
    n = np.maximum(2 * np.pi * np.asarray(r, float) / (2 * r_ap), 2.0)
    return stats.t.isf(fpf, n - 1) * np.sqrt(1 + 1 / n)


def t_fpf(snr, r, r_ap):
    from scipy import stats
    n = np.maximum(2 * np.pi * np.asarray(r, float) / (2 * r_ap), 2.0)
    return stats.t.sf(np.asarray(snr) / np.sqrt(1 + 1 / n), n - 1)


def fake_image(shape, half, y, x, epsf, osamp, flux, box=CORE_HALF):
    """flux x ePSF at stamp offset (y, x) from the stamp centre."""
    import roman_epsf
    f = roman_epsf.epsf_sampler(epsf, osamp)
    img = np.zeros(shape, np.float32)
    cy, cx = half + y, half + x
    iy, ix = int(round(cy)), int(round(cx))
    y0, y1 = max(0, iy - box), min(shape[0], iy + box + 1)
    x0, x1 = max(0, ix - box), min(shape[1], ix + box + 1)
    yy, xx = np.mgrid[y0:y1, x0:x1].astype(float)
    img[y0:y1, x0:x1] = flux * f(xx - cx, yy - cy)
    return img


def spike_angles(T, rr, th, r1, r2, n=SPIKE_MAX, nsig=5.0):
    """Angles (deg) of the azimuthal peaks of the target's relative structure
    over r1..r2 that stand > nsig robust σ above a running median (at most
    n: real spikes are often doubled): the spike directions, for the
    candidates' on_spike flag."""
    from scipy.signal import find_peaks
    from scipy import ndimage
    sel = (rr >= r1) & (rr <= r2) & np.isfinite(T)
    if sel.sum() < 100:
        return np.zeros(0)
    rel = relative(T, rr, int(r2) + 1)
    b = np.floor(th[sel]).astype(int) % 360
    v = rel[sel]
    ok = np.isfinite(v)
    prof = np.zeros(360)
    cnt = np.bincount(b[ok], minlength=360)
    np.add.at(prof, b[ok], v[ok])
    prof = np.where(cnt > 0, prof / np.maximum(cnt, 1), 0.0)
    base = ndimage.median_filter(prof, 31, mode='wrap')
    pk, _ = find_peaks(np.concatenate([prof - base] * 2), distance=8, prominence=0)
    pp = np.concatenate([prof - base] * 2)
    pk = pk[(pk >= 180) & (pk < 540)]
    noise = 1.4826 * np.median(np.abs(prof - base - np.median(prof - base)))
    pk = pk[pp[pk] > nsig * noise]
    pk = pk[np.argsort(-pp[pk])[:n]] % 360
    return np.unique(pk.astype(float))


def mag_ab(flux, pixel_area):
    """AB magnitude of a sum of MJy/sr pixel values (x pixel solid angle)."""
    with np.errstate(invalid='ignore', divide='ignore'):
        jy = np.asarray(flux, float) * 1e6 * pixel_area
        return np.where(jy > 0, -2.5 * np.log10(jy / 3631.0), np.nan)


def process_target(pool, i, cfg):
    """Everything for one target star; returns rows for the CSVs + arrays."""
    half = pool.half
    T = pool.stamps[i].astype(np.float32)
    fy, fx = pool.frac(i)
    rr, th = radius_map(half, fy, fx)
    r_sat = float(pool.t['r_sat'][i])
    r_in = cfg['r_in'] if cfg['r_in'] else np.ceil(r_sat) + 3
    r_out = min(cfg['r_out'], half - 2)
    r_rank = min(r_in + RANK_WIDTH, r_out)
    scale = pool.pixscale(i)

    # 1. candidates: same filter, not the target star
    sep = pool.sky_sep(i)
    cand = np.flatnonzero(sep > cfg['min_ref_sep'])
    if cfg['ref_scas'] == 'same':
        cand = cand[pool.t['sca'][cand] == pool.t['sca'][i]]
    cand = cand[cand != i]
    if cand.size < MIN_ZONE_REFS:
        return None
    rel_t = relative(T, rr, int(r_rank) + 1)
    c0, cov0 = rank_refs(T, cand, rr, r_in, r_rank, rel_t, rels=[pool.rel(k) for k in cand])
    ok = cov0 >= 0.5
    pre = cand[ok][np.argsort(-c0[ok])[:3 * cfg['n_refs']]]
    if pre.size < MIN_ZONE_REFS:
        return None
    aligned = []
    for k in pre:
        ky, kx = pool.frac(k)
        aligned.append(shift_stamp(pool.stamps[k], fy - ky, fx - kx))
    c1, cov1 = rank_refs(T, aligned, rr, r_in, r_rank, rel_t)
    order = np.argsort(-c1)[:cfg['n_refs']]
    refs = [aligned[k] for k in order]
    ref_ids = pre[order]
    ref_corr = c1[order]

    # 2. clean, 3. subtract
    refs, fill, n_masked = clean_refs(T, refs, rr, r_in, r_out)
    modes = cfg['kl']
    noise = (pixel_noise(T), np.array([pixel_noise(r) for r in refs]))
    sub_kw = dict(max_noise=cfg['max_ref_noise'], noise=noise, self_in_klip=cfg['self_model'])
    r_pol = int(np.ceil(r_out)) + 2
    res, zones = subtract(T, refs, fill, rr, r_in, r_out, modes,
                          self_model=polar_model(T, fy, fx, r_pol), **sub_kw)
    if not zones:
        return None

    # 4. detection
    epsf, einfo = pool.epsf(i)
    osamp = int(einfo.get('oversampling', 2))
    fwhm = float(einfo.get('fwhm_pix', 1.8) or 1.8)
    r_ap = float(np.clip(fwhm, 1.5, 3.0))
    ee = fake_image(T.shape, half, fy, fx, epsf, osamp, 1.0)
    ee_ap = float(ee[rr <= r_ap].sum())
    rmax = int(np.ceil(r_out)) + 1
    methods = ['radial', 'polar', 'median', *modes]
    apms = {m: aperture_map(res[m], r_ap) for m in methods}
    sig = {m: noise_curve(apms[m], rr, rmax) for m in methods}
    rms = {m: rms_curve(apms[m], rr, rmax) for m in methods}
    loc = {m: local_background(apms[m], sig[m], rr, fy, fx) for m in methods}
    sig_eff = {m: ring_median(loc[m][1], rr, rmax)[0] for m in methods}
    kd = cfg['kl_detect'] if cfg['kl_detect'] in modes else modes[len(modes) // 2]
    ri = np.clip(np.floor(rr).astype(int), 0, rmax)

    # 5. throughput from injected fakes (noise cancels: injected - not)
    seps = np.arange(r_in + max(3.0, r_ap + 1), r_out - CORE_HALF / 2, max(8.0, 4 * r_ap))
    seps = seps[seps < r_out - 3]
    flux_inj = INJECT_SNR * np.interp(seps, np.arange(rmax + 1),
                                      np.nan_to_num(sig[kd], nan=np.nanmedian(sig[kd]))) / max(ee_ap, 0.05)
    thr = {m: np.full((cfg['n_inject'], seps.size), np.nan) for m in methods}
    golden = 137.50776
    for j in range(cfg['n_inject']):
        angs = (j * 360.0 / cfg['n_inject'] + golden * np.arange(seps.size)) % 360
        fake = np.zeros(T.shape, np.float32)
        pos = []
        for s, a, f in zip(seps, angs, flux_inj):
            py, px = fy + s * np.sin(np.radians(a)), fx + s * np.cos(np.radians(a))
            fake += fake_image(T.shape, half, py, px, epsf, osamp, f)
            pos.append((py, px))
        rj, _ = subtract(T + fake, refs, fill, rr, r_in, r_out, modes,
                         self_model=polar_model(T + fake, fy, fx, r_pol), **sub_kw)
        fk = aperture_map(np.where(np.isfinite(T), fake, np.nan), r_ap)
        for m in thr:
            d = local_background(aperture_map(rj[m], r_ap), sig[m], rr, fy, fx)[0] - loc[m][0]
            for q, (py, px) in enumerate(pos):
                cy, cx = int(round(half + py)), int(round(half + px))
                if 0 <= cy < T.shape[0] and 0 <= cx < T.shape[1] and np.isfinite(fk[cy, cx]) \
                        and fk[cy, cx] > 0:
                    thr[m][j, q] = d[cy, cx] / fk[cy, cx]
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        tput = {m: np.nanmedian(v, axis=0) for m, v in thr.items()}

    # rows
    pixel_area = float(pool.files[int(pool.t['file'][i])]['pixel_area'])
    tag = pool.tag(i)
    base = dict(target=tag, label=pool.t['label'][i], sca=int(pool.t['sca'][i]),
                star=int(pool.t['star'][i]), x=round(float(pool.t['x'][i]), 3),
                y=round(float(pool.t['y'][i]), 3))
    contrast = []
    thr_sig = t_threshold(seps, r_ap)
    for m in methods:
        s_r = np.interp(seps, np.arange(rmax + 1), sig[m])
        e_r = np.interp(seps, np.arange(rmax + 1), sig_eff[m])
        rms_r = np.interp(seps, np.arange(rmax + 1), rms[m])
        lim = thr_sig * e_r / np.maximum(tput[m], 0.05) / max(ee_ap, 0.05)
        for q, s in enumerate(seps):
            contrast.append(dict(base, method=str(m), sep_px=round(float(s), 2),
                                 sep_arcsec=round(float(s * scale), 4),
                                 noise_ap=float(s_r[q]), noise_local=float(e_r[q]),
                                 rms_ap=float(rms_r[q]), throughput=float(tput[m][q]),
                                 threshold_sigma=float(thr_sig[q]), lim5_flux=float(lim[q]),
                                 lim5_mag=float(mag_ab(lim[q], pixel_area))))

    # detection map: per separation the method with the deepest 5σ limit
    # (chosen from noise + injected fakes only, so not from the candidates)
    det = [m for m in methods if m != 'radial']
    if cfg['detect'] != 'auto':
        det = [cfg['detect'] if cfg['detect'] in ('polar', 'median') else int(cfg['detect'])]
    lims = {str(r['method']): [] for r in contrast}
    for r in contrast:
        lims[str(r['method'])].append(r['lim5_mag'])
    if seps.size:
        L = np.array([np.nan_to_num(lims[str(m)], nan=-99.0) for m in det])
        best_sep = L.argmax(axis=0)
        ring_best = best_sep[np.abs(np.arange(rmax + 1)[:, None] - seps[None, :]).argmin(axis=1)]
    else:
        ring_best = np.zeros(rmax + 1, int)
    pick = ring_best[ri]
    snr = np.full(T.shape, np.nan)
    apb = np.full(T.shape, np.nan)
    tpb = np.full(T.shape, np.nan)
    for q, m in enumerate(det):
        w = pick == q
        if not w.any():
            continue
        with np.errstate(invalid='ignore', divide='ignore'):
            snr[w] = (loc[m][0] / loc[m][1])[w]
        apb[w] = loc[m][0][w]
        tpb[w] = np.interp(rr[w], seps, tput[m]) if seps.size else np.nan

    # candidates: local maxima of the S/N map
    from scipy import ndimage
    sm = np.where(np.isfinite(snr), snr, -np.inf)
    mx = ndimage.maximum_filter(sm, size=int(2 * np.ceil(r_ap) + 1))
    pk = (sm == mx) & (sm >= cfg['snr']) & (rr >= r_in + 1) & (rr <= r_out - 1)
    spikes = spike_angles(T, rr, th, r_in + 5, min(r_in + 60, r_out))
    cd = np.array([[pool.t['cd11'][i], pool.t['cd12'][i]], [pool.t['cd21'][i], pool.t['cd22'][i]]])
    cands = []
    for cy, cx in zip(*np.nonzero(pk)):
        r = float(rr[cy, cx])
        tp = float(tpb[cy, cx])
        flux = apb[cy, cx] / max(tp, 0.05) / max(ee_ap, 0.05)
        dy, dx = cy - half, cx - half
        x_det, y_det = float(pool.t['ix'][i] + dx), float(pool.t['iy'][i] + dy)
        ox, oy = x_det - pool.t['x'][i], y_det - pool.t['y'][i]
        dra, ddec = cd @ np.array([ox, oy])
        ra = pool.t['ra'][i] + dra / np.cos(np.radians(pool.t['dec'][i]))
        dec = pool.t['dec'][i] + ddec
        ang = float(th[cy, cx])
        dsp = np.min(np.abs((spikes - ang + 180) % 360 - 180)) if spikes.size else 90.0
        dsp_px = r * np.sin(np.radians(min(dsp, 90.0)))
        cands.append(dict(base, x_det=round(x_det, 2), y_det=round(y_det, 2),
                          ra=float(ra), dec=float(dec), sep_px=round(r, 2),
                          sep_arcsec=round(r * scale, 4), angle_det=round(ang, 1),
                          method=str(det[pick[cy, cx]]), snr=round(float(snr[cy, cx]), 2),
                          fpf=float(t_fpf(snr[cy, cx], r, r_ap)),
                          significant=bool(snr[cy, cx] >= t_threshold(r, r_ap)),
                          **{f'snr_{m}': round(float(loc[m][0][cy, cx] / loc[m][1][cy, cx]), 2)
                             for m in ('radial', 'polar', 'median', kd)},
                          throughput=round(tp, 3), flux=float(flux),
                          mag_ab=float(mag_ab(flux, pixel_area)),
                          on_spike=bool(dsp_px <= SPIKE_DIST), spike_dist_px=round(float(dsp_px), 1)))
    cands.sort(key=lambda c: -c['snr'])

    # summary row: noise vs the no-reference baseline in three zones
    trow = dict(base, n_sat=int(pool.t['n_sat'][i]), r_sat=round(r_sat, 2), centre=pool.t['centre'][i],
                ra=float(pool.t['ra'][i]), dec=float(pool.t['dec'][i]), r_in=float(r_in),
                r_out=float(r_out), r_ap=round(r_ap, 2), ee_ap=round(ee_ap, 3),
                n_refs=len(refs), ref_corr_med=round(float(np.median(ref_corr)), 3),
                ref_same_sca=int((pool.t['sca'][ref_ids] == pool.t['sca'][i]).sum()),
                ref_masked_px=int(np.median(n_masked)),
                detect_methods=' '.join(str(det[q]) for q in np.unique(ring_best[int(r_in):]))
                if seps.size else '',
                n_candidates=len(cands), n_significant=sum(c['significant'] for c in cands),
                n_significant_off_spike=sum(c['significant'] and not c['on_spike'] for c in cands))
    for lo, hi in ((r_in, 2 * r_in + 5), (2 * r_in + 5, 4 * r_in + 20), (4 * r_in + 20, r_out)):
        sl = slice(int(lo), int(min(hi, r_out)) + 1)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)
            base_n = np.nanmedian(rms['radial'][sl])
            for m in methods[1:]:
                trow[f'gain_{m}_{int(lo)}_{int(min(hi, r_out))}'] = round(
                    float(base_n / np.nanmedian(rms[m][sl])), 3)
    refrows = [dict(target=tag, rank=q, ref=pool.tag(k), ref_sca=int(pool.t['sca'][k]),
                    ref_n_sat=int(pool.t['n_sat'][k]), corr=round(float(c), 4),
                    sep_arcsec=round(float(sep[k]), 1), masked_px=int(nm))
               for q, (k, c, nm) in enumerate(zip(ref_ids, ref_corr, n_masked))]
    arrays = dict(target=T, res=res, snr=snr, rr=rr, sig=sig, rms=rms, zones=zones, seps=seps, tput=tput,
                  thr_sig=thr_sig, ring_best=ring_best, det=det, r_in=r_in, r_out=r_out, r_ap=r_ap, ee_ap=ee_ap, kd=kd,
                  scale=scale, pixel_area=pixel_area, fy=fy, fx=fx, half=half)
    return dict(target=trow, refs=refrows, contrast=contrast, candidates=cands, arrays=arrays)


# ---------------------------------------------------------------------------
# Outputs
# ---------------------------------------------------------------------------

def write_csv(path, rows):
    if not rows:
        return
    keys = []
    for r in rows:
        keys += [k for k in r if k not in keys]
    with open(path, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


def write_fits(path, out, pool, i):
    from astropy.io import fits
    a = out['arrays']
    hdr = fits.Header()
    hdr['TARGET'] = out['target']['target']
    hdr['XSTAR'] = (float(pool.t['x'][i]), 'star x on the SCA (0-based px)')
    hdr['YSTAR'] = (float(pool.t['y'][i]), 'star y on the SCA (0-based px)')
    hdr['XSTAMP'] = (a['half'] + a['fx'], 'star x in this stamp (0-based)')
    hdr['YSTAMP'] = (a['half'] + a['fy'], 'star y in this stamp (0-based)')
    hdr['X0'] = (int(pool.t['ix'][i]) - a['half'], 'SCA x of stamp pixel 0')
    hdr['Y0'] = (int(pool.t['iy'][i]) - a['half'], 'SCA y of stamp pixel 0')
    hdr['NSAT'] = int(pool.t['n_sat'][i])
    hdr['BUNIT'] = 'MJy/sr'
    if np.isfinite(pool.t['ra'][i]):
        hdr['CTYPE1'], hdr['CTYPE2'] = 'RA---TAN', 'DEC--TAN'
        hdr['CRVAL1'], hdr['CRVAL2'] = float(pool.t['ra'][i]), float(pool.t['dec'][i])
        hdr['CRPIX1'], hdr['CRPIX2'] = a['half'] + a['fx'] + 1, a['half'] + a['fy'] + 1
        for k in ('cd11', 'cd12', 'cd21', 'cd22'):
            hdr['CD' + k[2] + '_' + k[3]] = float(pool.t[k][i])
    hl = [fits.PrimaryHDU(a['target'], header=hdr)]
    for m, img in a['res'].items():
        name = f'RES_KL{m}' if not isinstance(m, str) else f'RES_{m.upper()}'
        hl.append(fits.ImageHDU(img, header=hdr, name=name))
    hl.append(fits.ImageHDU(a['snr'].astype(np.float32), header=hdr, name=f'SNR_KL{a["kd"]}'))
    fits.HDUList(hl).writeto(path, overwrite=True)


def _dark(fig):
    fig.patch.set_facecolor('#111')
    for ax in fig.axes:
        ax.set_facecolor('#111')
        ax.tick_params(colors='#ccc', labelsize=7)
        for s in ax.spines.values():
            s.set_color('#666')
        ax.xaxis.label.set_color('#ccc')
        ax.yaxis.label.set_color('#ccc')
        ax.title.set_color('#eee')


def plot_page(path, out, cfg):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    a = out['arrays']
    t = out['target']
    kd = a['kd']
    h, ro = a['half'], a['r_out']
    w = int(min(h, ro + 4))
    sl = slice(h - w, h + w + 1)
    ext = [-w - 0.5 - a['fx'], w + 0.5 - a['fx'], -w - 0.5 - a['fy'], w + 0.5 - a['fy']]
    fig, axs = plt.subplots(1, 5, figsize=(17, 3.9))
    T = a['target'][sl, sl]
    pos = T[np.isfinite(T) & (T > 0)]
    lo = np.percentile(pos, 5) if pos.size else 1e-3
    axs[0].imshow(np.log10(np.clip(np.where(np.isfinite(T), T, np.nan), lo, None)),
                  origin='lower', cmap='magma', extent=ext)
    axs[0].set_title(f'{t["target"]}\nlog data (n_sat {t["n_sat"]})', fontsize=8)
    for ax, m, ttl in ((axs[1], 'polar', 'minus own polar model'),
                       (axs[2], kd, f'KLIP K={kd} ({t["n_refs"]} refs)')):
        im = a['res'][m][sl, sl]
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)
            s = 1.4826 * np.nanmedian(np.abs(a['res'][kd] - np.nanmedian(a['res'][kd])))
        ax.imshow(im, origin='lower', cmap='gray', vmin=-5 * s, vmax=5 * s, extent=ext)
        ax.set_title(ttl + '  (±5σ px)', fontsize=8)
    axs[3].imshow(a['snr'][sl, sl], origin='lower', cmap='RdBu_r', vmin=-6, vmax=6, extent=ext)
    for c in out['candidates']:
        dx, dy = c['x_det'] - t['x'], c['y_det'] - t['y']
        axs[3].add_patch(plt.Circle((dx, dy), 4, fill=False,
                                    color='#7f7' if c['significant'] else '#ff7', lw=0.8))
    axs[3].set_title(f'S/N ({t["detect_methods"]}); circles = S/N ≥ {cfg["snr"]:g}\n'
                     '(green: FPF below Gaussian 5σ)', fontsize=8)
    for ax in axs[:4]:
        ax.set_xlabel('Δx (px)', fontsize=7)
    ax = axs[4]
    seps = a['seps'] * a['scale']
    rows = [r for r in out['contrast']]
    names = {'radial': 'own ring median', 'polar': 'own polar model', 'median': 'median reference'}
    for m, col in (('radial', '#888'), ('polar', '#fff'), ('median', '#5ab'),
                   *zip(cfg['kl'], ('#e94', '#d5d', '#7c4', '#fd5'))):
        y = [r['lim5_mag'] for r in rows if r['method'] == str(m)]
        ax.plot(seps, y, '-o', ms=2.5, lw=1.2, color=col, label=names.get(m, f'KLIP K={m}'))
    ax.set_xlabel('separation (arcsec)')
    ax.set_ylabel('5σ limit (AB mag)')
    ax.legend(fontsize=6, facecolor='#222', labelcolor='#ddd')
    ax.set_title('point-source 5σ limit (throughput + t-corrected)', fontsize=8)
    ax.grid(alpha=0.2)
    _dark(fig)
    fig.tight_layout()
    fig.savefig(path, dpi=100, facecolor=fig.get_facecolor())
    plt.close(fig)


def plot_summary(out_dir, results, cfg):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.2))
    for o in results:
        a = o['arrays']
        L = np.array([[r['lim5_mag'] for r in o['contrast'] if r['method'] == str(m)] for m in a['det']])
        if L.size:
            axs[0].plot(a['seps'] * a['scale'], np.nanmax(L, axis=0), '-', lw=0.6, alpha=0.6, color='#e94')
        yb = [r['lim5_mag'] for r in o['contrast'] if r['method'] == 'radial']
        axs[0].plot(a['seps'] * a['scale'], yb, '-', lw=0.6, alpha=0.5, color='#888')
        rmax = len(a['rms']['radial'])
        r = np.arange(rmax) * a['scale']
        with np.errstate(invalid='ignore', divide='ignore'):
            axs[1].plot(r, a['rms'][a['kd']] / a['rms']['radial'], lw=0.5, alpha=0.5, color='#e94')
            axs[1].plot(r, a['rms']['median'] / a['rms']['radial'], lw=0.5, alpha=0.5, color='#5ab')
            axs[1].plot(r, a['rms']['polar'] / a['rms']['radial'], lw=0.5, alpha=0.5, color='#ddd')
    axs[0].plot([], [], color='#e94', label='best method per separation')
    axs[0].plot([], [], color='#888', label='own ring median')
    axs[0].set_xlabel('separation (arcsec)')
    axs[0].set_ylabel('5σ limit (AB mag)')
    axs[0].legend(fontsize=7, facecolor='#222', labelcolor='#ddd')
    axs[1].axhline(1, color='#666', lw=0.8)
    axs[1].plot([], [], color='#e94', label=f'KLIP K={cfg["kl_detect"]}')
    axs[1].plot([], [], color='#5ab', label='scaled median reference')
    axs[1].plot([], [], color='#ddd', label='own polar model (no reference)')
    axs[1].set_yscale('log')
    axs[1].set_ylim(0.02, 3)
    axs[1].set_xlabel('separation (arcsec)')
    axs[1].set_ylabel('residual rms / own-ring-median rms')
    axs[1].legend(fontsize=7, facecolor='#222', labelcolor='#ddd')
    for ax in axs:
        ax.grid(alpha=0.2)
    fig.suptitle(f'{len(results)} targets', color='#eee', fontsize=9)
    _dark(fig)
    fig.tight_layout()
    fig.savefig(os.path.join(out_dir, 'psfsub_contrast.png'), dpi=110, facecolor=fig.get_facecolor())
    plt.close(fig)


def select_targets(pool, args):
    idx = np.arange(pool.n)
    if args.target_scas:
        import roman_psf_grating as pg
        idx = idx[np.isin(pool.t['sca'][idx], sorted(pg.parse_scas(args.target_scas)))]
    if args.label:
        idx = idx[np.isin(pool.t['label'][idx], args.label.split(','))]
    idx = idx[pool.t['n_sat'][idx] >= args.target_min_sat]
    if args.target_at:
        pick = []
        for spec in args.target_at:
            sca, xy = spec.split(':')
            x, y = (float(v) for v in xy.split(','))
            m = idx[pool.t['sca'][idx] == int(sca)]
            if m.size:
                d = np.hypot(pool.t['x'][m] - x, pool.t['y'][m] - y)
                if d.min() < 30:
                    pick.append(m[np.argmin(d)])
        idx = np.array(pick, int)
    idx = idx[np.argsort(-pool.t['n_sat'][idx], kind='stable')]
    if args.top:
        idx = idx[:args.top]
    return idx


def cmd_run(args):
    pool = Pool(args.lib, args.filter)
    targets = select_targets(pool, args)
    _log(f'{pool.filter}: {pool.n} stars in the library, {targets.size} target(s)')
    if not targets.size:
        sys.exit('no targets matched')
    cfg = dict(r_in=args.r_in, r_out=args.r_out, n_refs=args.n_refs, kl=args.kl,
               kl_detect=args.kl_detect, min_ref_sep=args.min_ref_sep, snr=args.snr,
               n_inject=args.n_inject, ref_scas=args.ref_scas, max_ref_noise=args.max_ref_noise,
               self_model=args.self_model, detect=args.detect)
    os.makedirs(os.path.join(args.out_dir, 'targets'), exist_ok=True)
    os.makedirs(os.path.join(args.out_dir, 'pages'), exist_ok=True)
    results = []
    T, R, C, K = [], [], [], []
    for n, i in enumerate(targets):
        t0 = time.time()
        try:
            out = process_target(pool, i, cfg)
        except Exception as e:      # noqa: BLE001 — one bad target doesn't stop the run
            _log(f'[{n + 1}/{targets.size}] {pool.tag(i)}: FAILED {type(e).__name__}: {e}')
            continue
        if out is None:
            _log(f'[{n + 1}/{targets.size}] {pool.tag(i)}: too few references, skipped')
            continue
        tag = out['target']['target']
        write_fits(os.path.join(args.out_dir, 'targets', f'{tag}.fits'), out, pool, i)
        if args.pages:
            plot_page(os.path.join(args.out_dir, 'pages', f'{tag}.png'), out, cfg)
        T.append(out['target'])
        R += out['refs']
        C += out['contrast']
        K += out['candidates']
        out['arrays'] = {k: v for k, v in out['arrays'].items() if k not in ('target', 'res', 'snr', 'rr')}
        results.append(out)
        tr = out['target']
        _log(f'[{n + 1}/{targets.size}] {tag}: n_sat {tr["n_sat"]}, {tr["n_refs"]} refs '
             f'(corr {tr["ref_corr_med"]}), {tr["n_candidates"]} candidates '
             f'({tr["n_significant"]} significant), {time.time() - t0:.1f} s')
    write_csv(os.path.join(args.out_dir, 'psfsub_targets.csv'), T)
    write_csv(os.path.join(args.out_dir, 'psfsub_refs.csv'), R)
    write_csv(os.path.join(args.out_dir, 'psfsub_contrast.csv'), C)
    write_csv(os.path.join(args.out_dir, 'psfsub_candidates.csv'), K)
    if results:
        plot_summary(args.out_dir, results, cfg)
    _log(f'wrote {args.out_dir}: {len(T)} targets, {len(K)} candidates')


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

@roman_cmdlog.logged('roman-psfsub')
def main(argv=None):
    import roman_mast
    ap = argparse.ArgumentParser(
        description=__doc__.split('\n\n')[0],
        formatter_class=argparse.RawDescriptionHelpFormatter, epilog=__doc__)
    sub = ap.add_subparsers(dest='cmd', required=True)

    a = sub.add_parser('add', help='save saturated-star stamps + an ePSF per SCA file')
    a.add_argument('lib', help='library folder')
    roman_mast.add_list_data_args(a)
    a.add_argument('--scas', default=None, help='SCAs, e.g. 1,10 or 1-6 (default all)')
    a.add_argument('--filters', default=None, help='Comma-separated filters to keep, e.g. F158')
    a.add_argument('--min-sat', type=int, default=MIN_SAT,
                   help=f'Minimum SATURATED pixels for a star (default {MIN_SAT})')
    a.add_argument('--max-stars', type=int, default=MAX_STARS,
                   help=f'Saturated stars saved per SCA file, largest first (default {MAX_STARS})')
    a.add_argument('--half', type=int, default=HALF,
                   help=f'Stamp half size in px (default {HALF}: 257 px stamps, ~0.26 MB each)')
    a.add_argument('--spike-center-min', type=int, default=200,
                   help='Stars with at least this many saturated px are centred on their '
                        'diffraction spikes (default 200; 0 = off)')
    a.add_argument('--overwrite', action='store_true', help='Redo files already in the library')

    r = sub.add_parser('run', help='subtract target stars and search for companions')
    r.add_argument('lib', help='library folder')
    r.add_argument('--filter', required=True, help='Filter, e.g. F158')
    r.add_argument('--out-dir', required=True, help='Output folder')
    r.add_argument('--top', type=int, default=None, help='Only the N largest targets')
    r.add_argument('--label', default=None,
                   help='Targets only from these exposures (comma-separated <visit>_<exp>_<filter>)')
    r.add_argument('--target-scas', default=None, help='Targets only on these SCAs, e.g. 1-6')
    r.add_argument('--target-min-sat', type=int, default=MIN_SAT,
                   help='Targets need at least this many saturated px (default all)')
    r.add_argument('--target-at', action='append', metavar='SCA:X,Y',
                   help='The library star nearest detector (x, y) on that SCA (repeatable)')
    r.add_argument('--n-refs', type=int, default=N_REFS,
                   help=f'References per target (default {N_REFS})')
    r.add_argument('--ref-scas', choices=('all', 'same'), default='all',
                   help="Reference pool: every SCA (default) or the target's SCA only")
    r.add_argument('--min-ref-sep', type=float, default=MIN_REF_SEP,
                   help=f'arcsec: closer library stars count as the target (default {MIN_REF_SEP}); '
                        '0 = allow the same star in other exposures (testing only: a real '
                        'companion subtracts itself)')
    r.add_argument('--max-ref-noise', type=float, default=MAX_REF_NOISE,
                   help='Per zone, only references whose pixel noise scaled to the target is at '
                        'most this x the target\'s (default 0 = off: on 1043 F158 a cut at 2 halved the '
                        'gain; the KLIP truncation already averages reference noise down)')
    r.add_argument('--self-model', action='store_true',
                   help="Also add the target's own polar model (radial median along each "
                        'direction: spikes kept, point sources rejected) to the KLIP references '
                        '(off: on 1043 F158 it lowered the rms but cost throughput, and was never '
                        'the deepest method)')
    r.add_argument('--kl', default=','.join(str(k) for k in KL_MODES),
                   help=f'KLIP modes (default {",".join(str(k) for k in KL_MODES)})')
    r.add_argument('--kl-detect', type=int, default=KL_DETECT,
                   help=f'KLIP modes shown on the pages and in the summary (default {KL_DETECT})')
    r.add_argument('--detect', default='auto',
                   help="Residual used for the S/N map and candidates: 'auto' (default) = per "
                        "separation the method with the deepest 5σ limit (polar, median or a "
                        "KLIP K), or one of polar / median / a K from --kl"),
    r.add_argument('--r-in', type=float, default=None,
                   help='Inner radius (px; default saturated radius + 3)')
    r.add_argument('--r-out', type=float, default=100.0, help='Outer radius (px; default 100)')
    r.add_argument('--snr', type=float, default=SNR_MIN,
                   help=f'Candidates: local S/N maxima above this (default {SNR_MIN}); '
                        '`significant` = above the small-sample 5σ-equivalent threshold')
    r.add_argument('--n-inject', type=int, default=N_INJECT,
                   help=f'Fake-companion angles per separation (default {N_INJECT})')
    r.add_argument('--no-pages', dest='pages', action='store_false', help='Skip the PNG pages')

    s = sub.add_parser('status', help='stars per filter and SCA')
    s.add_argument('lib')
    args = ap.parse_args(argv)
    if args.cmd == 'add':
        if args.filters:
            args.filters = {f.strip().upper() for f in args.filters.split(',') if f.strip()}
        if args.program is None and not args.visit_id and not args.l2_dir:
            a.error('give --program / --visit-id (MAST) or --l2-dir')
        cmd_add(args)
    elif args.cmd == 'run':
        args.kl = [int(k) for k in str(args.kl).split(',') if k.strip()]
        cmd_run(args)
    else:
        cmd_status(args)


if __name__ == '__main__':
    main()
