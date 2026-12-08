#!/usr/bin/env python
"""Clean grating spectrum of one bright star, from a roman-psf-grating run.

roman-psf-grating measures the two grating streaks (A at 60°/240°, B at
0°/180°) in every saturated star and averages them; this tool takes one
star (by default the brightest on the SCA, i.e. the most saturated pixels)
in every file of a roman-psf-grating output folder and extracts the cleanest
spectrum it can, then compares it with a stellar template.

Why a second extraction: roman-psf-grating's strip sum is the mean of the
good pixels times the strip width. The streak is only ~1.4 px wide (σ), and
an undithered star sits on the same pixels in every exposure, so a hot/warm
pixel in the strip makes a step (wing pixel lost) or a notch (core pixel
lost) at the same radius in every trace, and < 60 % coverage leaves a gap
(1028 EP14 P17 SCA01 F129: a third of the radii have a masked strip pixel).
The streak also sits 0.3-2.3 px off the nominal strip line. Here, per arm:

1. the trace line d = c0 + c1·r is fitted to the median of all exposures
   (in-band centroid, iterated) and the strip is sampled along it;
2. background = median of the side strips (`--bg-in`…`--bg-out` px),
   running median over `--bg-smooth` radii;
3. a cross-strip template P(d) is the median of the fully covered in-band
   rows; each radius is the least-squares amplitude of P on its good pixels
   (optimal extraction), NaN below `--min-cov` of P's weight;
4. divided by the star's halo level (from the run), the traces of both arms
   of a feature are combined by a median per radius, error 1.25·MAD/√N.

Comparison: template F_λ (IRTF library name via `--irtf`, or `--template`
FILE with λ µm, F_λ columns) × λ (photon counting) × λ^`--efficiency-power`
(default −2: a phase ripple of height h diffracts ∝ (h/λ)²) × the WFI
throughput of the filter and SCA, blurred to the trace width along r and
scaled to the data in band. Downloads are kept in
$ROMAN_GRATING_TEMPLATES (default ~/.cache/roman-grating-spec). Telluric bands of ground-based templates are
interpolated over (`--telluric`). data/model is fitted as a power law
λ^p per arm: p = 0 means the efficiency law is right.

    # brightest star of a roman-psf-grating run, vs an IRTF K4 III spectrum
    roman-grating-spec $ROMAN_PHOT_OUTPUT_ROOT/01028/analysis/psf_grating_p17_sca01_side \\
        --irtf K4-III_HD207991

The star's files are re-read (data + dq) from MAST or `--l2-dir`;
`--cache DIR` keeps them as .npy (~130 MB per SCA file) for reruns.
"""
import argparse
import glob
import json
import os
import sys
import warnings

import numpy as np

import roman_cmdlog
import roman_psf_grating as g

IRTF_URL = 'http://irtfweb.ifa.hawaii.edu/~spex/IRTF_Spectral_Library/Data/{}.txt'
TELLURIC_DEFAULT = '1.345-1.42,1.80-1.95'   # µm: SpeX water bands, NaN or noisy
TEMPLATE_CACHE = os.environ.get('ROMAN_GRATING_TEMPLATES',
                                os.path.expanduser('~/.cache/roman-grating-spec'))
EDGE_MARGIN = 0.015                          # µm inside the half-max band edges for fits
TEMPLATE_HALF = 25                           # px: cross-strip half range of --bg-mode template


def _log(msg):
    print(msg, file=sys.stderr, flush=True)


# ---------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------

def load_run(run_dir, filt):
    """(rows, files, cfg, k per feature) of one filter of a roman-psf-grating
    folder; k = the run's measured k for the filter (grating_dispersion.csv),
    else the starting value from its config."""
    d = np.load(os.path.join(run_dir, f'spectra_{filt}.npz'))
    rows = json.loads(str(d['rows']))
    files = json.loads(str(d['files']))
    cfg = json.loads(str(d['cfg']))
    k = {'A': float(cfg['k']), 'B': float(cfg.get('k_b', g.K_DEFAULT_B))}
    path = os.path.join(run_dir, 'grating_dispersion.csv')
    if os.path.exists(path):
        import csv
        with open(path) as fh:
            for rw in csv.DictReader(fh):
                if rw['filter'] == filt and rw['k_px_per_um']:
                    k[rw['feature']] = float(rw['k_px_per_um'])
    return rows, files, cfg, k


def pick_stars(rows, files, sca=None, at=None, tol=5.0):
    """One row per file: the star nearest `at` (x, y; within `tol` px), else
    the one with the most saturated pixels. Files of other SCAs are skipped."""
    out = []
    for f in files:
        if sca is not None and int(f['sca']) != sca:
            continue
        cand = [r for r in rows if r['label'] == f['label'] and r['sca'] == f['sca']
                and np.isfinite(r['halo']) and r['halo'] > 0]
        if not cand:
            continue
        if at is not None:
            dist = [np.hypot(r['x'] - at[0], r['y'] - at[1]) for r in cand]
            if min(dist) > tol:
                continue
            out.append(cand[int(np.argmin(dist))])
        else:
            out.append(max(cand, key=lambda r: r['n_sat']))
    return out


def sca_filename(label, sca):
    """r{visit}_{exp}_wfi{NN}_{filter}_cal.asdf from a roman-psf-grating label."""
    visit, exp, filt = label.split('_')
    return f'r{visit}_{exp}_wfi{int(sca):02d}_{filt}_cal.asdf'


class _Reader:
    """data + dq of an SCA file: --cache, else --l2-dir, else MAST."""

    def __init__(self, l2_dir=None, cache=None, server=None):
        self.cache, self.server, self._m = cache, server, None
        self.local = {}
        if l2_dir:
            for p in glob.glob(os.path.join(l2_dir, '**', '*_cal.asdf'), recursive=True):
                if '.tmp-' not in p:
                    self.local[os.path.basename(p)] = p
        if cache:
            os.makedirs(cache, exist_ok=True)

    def __call__(self, fn):
        base = os.path.join(self.cache, fn[:-5]) if self.cache else None
        if base and os.path.exists(base + '_dq.npy'):
            return np.load(base + '_data.npy'), np.load(base + '_dq.npy')
        if fn in self.local:
            import roman_mast
            missions = roman_mast.LocalMissions({fn: self.local[fn]})
        else:
            if self._m is None:
                import roman_mast
                self._m = roman_mast.connect(server=self.server)
            missions = self._m
        data, dq, _ = g.read_arrays(missions, fn)
        if base:
            np.save(base + '_data.npy', data)
            np.save(base + '_dq.npy', dq)
        return data, dq


# ---------------------------------------------------------------------------
# Extraction
# ---------------------------------------------------------------------------

def sample_trace(img, good, y, x, phi, r, d, c):
    """Bilinear samples on (r, d) with d measured from the line c0 + c1·r
    (np.polyval order: c = [c1, c0]); NaN where a neighbour is bad."""
    from scipy import ndimage
    ph = np.radians(phi)
    ux, uy = np.cos(ph), np.sin(ph)
    R, D = np.meshgrid(r, d, indexing='ij')
    D = D + np.polyval(c, R)
    X = x + R * ux - D * uy
    Y = y + R * uy + D * ux
    pts = np.array([Y.ravel(), X.ravel()])
    v = ndimage.map_coordinates(img, pts, order=1, mode='constant', cval=0.0)
    w = ndimage.map_coordinates(good, pts, order=1, mode='constant', cval=0.0)
    return np.where(w > 0.999, v, np.nan).reshape(R.shape)


def extract_arm(images, stars, phi, r, ib, *, width=4, bg_in=8, bg_out=12,
                bg_smooth=15, min_cov=0.6, fit_trace=True, iters=4,
                bg_mode='side', band_windows=(), band_half=TEMPLATE_HALF):
    """Optimal extraction of one arm in every exposure. Returns dict with
    flux (n_exp, n_r) in halo units, the trace line, the template P(d) and
    its rms width.

    bg_mode='template': the trace and P(d) come from the side-strip pass as
    usual, then the background is refitted per radius over ±band_half px as
    a + b·d + Σ c_j·B_j(d), with P(d) fitted alongside (clipped at 3σ, on a
    running median over bg_smooth radii); B_j = the cross-strip profile in
    each (r0, r1) of band_windows (out of band), minus a line through its
    outer 20 %. For broad star-centred light along the arm (1028 F087 SCA 18
    B: a 23 px band off-centre to one side) that side strips can't see under
    the trace."""
    d = np.arange(-bg_out, bg_out + 1, dtype=float)
    on, side = np.abs(d) <= width, np.abs(d) >= bg_in
    c = np.zeros(2)

    def strips(c):
        out = []
        for (img, good), s in zip(images, stars):
            v = sample_trace(img, good, s['y'], s['x'], phi, r, d, c)
            with warnings.catch_warnings():
                warnings.simplefilter('ignore', RuntimeWarning)
                bg = g._running_nanmedian(np.nanmedian(v[:, side], axis=1), bg_smooth)
            out.append((v - bg[:, None]) / s['halo'])
        return np.array(out)

    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        for _ in range(iters if fit_trace else 1):
            V = strips(c)
            if not fit_trace:
                break
            med = np.nanmedian(V, axis=0)
            core = np.abs(d) <= 3
            w = np.clip(med[:, core], 0, None)
            cen = np.nansum(w * d[core], axis=1) / np.nansum(w, axis=1)
            m = ib & np.isfinite(cen)
            if m.sum() < 10:
                break
            dc = np.polyfit(r[m], cen[m], 1)
            c = c + dc
            if np.abs(np.polyval(dc, r[ib])).max() < 0.03:
                V = strips(c)
                break
        v = V[:, :, on]
        full = np.isfinite(v).all(axis=2) & ib[None]
        if full.sum() < 5:
            raise RuntimeError('fewer than 5 fully covered in-band rows for the template')
        rows = v[full]
        P = np.clip(np.nanmedian(rows / rows.sum(axis=1, keepdims=True), axis=0), 0, None)
        P /= P.sum()
        ok = np.isfinite(v)
        num = (np.where(ok, v, 0.0) * P).sum(axis=2)
        den = (ok * P ** 2).sum(axis=2)
        cov = (ok * P).sum(axis=2)
        flux = np.where(cov >= min_cov, num / np.where(den > 0, den, 1.0), np.nan)
    sig = float(np.sqrt((P * d[on] ** 2).sum()))
    out = {'flux': flux, 'trace': c, 'template': P, 'sigma_px': sig, 'd': d[on]}
    if bg_mode == 'template':
        out.update(_template_background(images, stars, phi, r, c, P, width, band_windows,
                                        band_half, bg_smooth, min_cov))
    elif bg_mode != 'side':
        raise ValueError(f'bg_mode must be side or template, not {bg_mode!r}')
    return out


def _clipped_lstsq(X, y, nsig=3.0, iters=5):
    ok = np.isfinite(y)
    c = None
    for _ in range(iters):
        if ok.sum() < X.shape[1] + 4:
            return None
        c, *_ = np.linalg.lstsq(X[ok], y[ok], rcond=None)
        res = y - X @ c
        s = 1.4826 * np.nanmedian(np.abs(res[ok]))
        new = np.isfinite(y) & (np.abs(res) <= nsig * max(s, 1e-12))
        if (new == ok).all():
            break
        ok = new
    return c


def _template_background(images, stars, phi, r, c, P, width, windows, half, smooth, min_cov):
    """Flux with the band-template background (see extract_arm), plus the
    templates (n_d, n_windows) and their d."""
    d = np.arange(-half, half + 1, dtype=float)
    on = np.abs(d) <= width
    Pf = np.zeros_like(d)
    Pf[on] = P
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        V = np.array([sample_trace(img, good, s['y'], s['x'], phi, r, d, c) / s['halo']
                      for (img, good), s in zip(images, stars)])
        outer = np.abs(d) >= 0.8 * half
        B = []
        for r0, r1 in windows:
            sel = (r >= r0) & (r <= r1)
            if sel.sum() < 10:
                continue
            t = np.nanmedian(V[:, sel], axis=(0, 1))
            ok = outer & np.isfinite(t)
            if ok.sum() < 4:
                continue
            t = t - np.polyval(np.polyfit(d[ok], t[ok], 1), d)
            B.append(np.where(np.isfinite(t), t, 0.0))
        B = np.array(B).T.reshape(d.size, -1)
        X = np.c_[Pf, B, np.ones_like(d), d]
        flux = []
        for v in V:
            vs = np.array([g._running_nanmedian(v[:, j], smooth) for j in range(d.size)]).T
            bg = np.full(v.shape, np.nan)
            for i in range(v.shape[0]):
                cc = _clipped_lstsq(X, vs[i])
                if cc is not None:
                    bg[i] = X[:, 1:] @ cc[1:]
            w = (v - bg)[:, on]
            ok = np.isfinite(w)
            num = (np.where(ok, w, 0.0) * P).sum(axis=1)
            den = (ok * P ** 2).sum(axis=1)
            cov = (ok * P).sum(axis=1)
            flux.append(np.where(cov >= min_cov, num / np.where(den > 0, den, 1.0), np.nan))
    return {'flux': np.array(flux), 'band_templates': B, 'band_d': d}


def band_windows(k, filt):
    """(r0, r1) windows for the band templates, out of the feature's band:
    λ = blue edge − 0.13 … − 0.02 µm and red edge + 0.03 … + 0.18 µm."""
    lo, hi, _ = g.band(filt)
    return ((k * (lo - 0.13), k * (lo - 0.02)), (k * (hi + 0.03), k * (hi + 0.18)))


def dark_rows_mask(images, stars, half, thresh=0.85, min_len=30, grow=2):
    """Pixels on dark, row-like lines in the median of the star frames:
    image ÷ its 41-px running median along y below `thresh`, connected pieces
    longer than `min_len` px in x and flatter than 0.3 in y/x, grown `grow`
    px, inside ±half px of the median star position. 1028 F087 SCA 18: two
    rows 35 % low under the star's light only (not in sky frames)."""
    from scipy import ndimage
    ny, nx = images[0][0].shape
    x0 = float(np.median([s['x'] for s in stars]))
    y0 = float(np.median([s['y'] for s in stars]))
    X0, X1 = max(0, int(x0 - half)), min(nx, int(x0 + half))
    Y0, Y1 = max(0, int(y0 - half)), min(ny, int(y0 + half))
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        R = []
        for img, good in images:
            a = np.where(good[Y0:Y1, X0:X1] > 0, img[Y0:Y1, X0:X1], np.nan)
            fill = np.where(np.isfinite(a), a, np.nanmedian(a))
            R.append(a / ndimage.median_filter(fill, size=(41, 1), mode='nearest'))
        M = np.nanmedian(R, axis=0)
    lab, n = ndimage.label(np.nan_to_num(M, nan=1.0) < thresh)
    keep = np.zeros(M.shape, bool)
    for i, sl in enumerate(ndimage.find_objects(lab), start=1):
        h, w = sl[0].stop - sl[0].start, sl[1].stop - sl[1].start
        if w > min_len and h < 0.3 * w:
            keep[sl] |= lab[sl] == i
    if grow:
        keep = ndimage.binary_dilation(keep, iterations=grow)
    full = np.zeros((ny, nx), bool)
    full[Y0:Y1, X0:X1] = keep
    return full


def robust_median(F, min_n=8):
    """Median, 1.25·MAD/√N error and N per radius over traces (axis 0)."""
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        n = np.isfinite(F).sum(axis=0)
        med = np.nanmedian(F, axis=0)
        mad = 1.4826 * np.nanmedian(np.abs(F - med), axis=0)
    err = 1.2533 * mad / np.sqrt(np.maximum(n, 1))
    bad = n < min_n
    med[bad] = err[bad] = np.nan
    return med, err, n


# ---------------------------------------------------------------------------
# Template
# ---------------------------------------------------------------------------

def parse_ranges(s):
    out = []
    for part in (s or '').split(','):
        if part.strip():
            a, b = part.split('-')
            out.append((float(a), float(b)))
    return out


def load_template(path=None, irtf=None, cache_dir='.', telluric=TELLURIC_DEFAULT):
    """(λ µm, F_λ) with non-finite/≤0 points and telluric ranges removed."""
    if irtf:
        path = os.path.join(cache_dir, f'{irtf}.txt')
        if not os.path.exists(path):
            import urllib.request
            os.makedirs(cache_dir, exist_ok=True)
            _log(f'downloading IRTF {irtf}')
            urllib.request.urlretrieve(IRTF_URL.format(irtf), path + '.part')
            os.replace(path + '.part', path)
    t = np.loadtxt(path, comments='#', usecols=(0, 1))
    keep = np.isfinite(t[:, 1]) & (t[:, 1] > 0)
    for a, b in parse_ranges(telluric):
        keep &= ~((t[:, 0] > a) & (t[:, 0] < b))
    return t[keep, 0], t[keep, 1], path


def model_trace(lam, tl, tf, filt, sca, power, sigma_um, step=0.0005):
    """F_λ·λ·λ^power × throughput, blurred by sigma_um, on lam."""
    from scipy.ndimage import gaussian_filter1d
    from roman_ice import throughput
    lt, tt = throughput(filt, sca)
    fine = np.arange(max(tl.min(), lam.min() - 0.05), min(tl.max(), lam.max() + 0.05), step)
    m = np.interp(fine, tl, tf) * fine ** (1.0 + power) * np.interp(fine, lt, tt, left=0, right=0)
    m = gaussian_filter1d(m, sigma_um / step)
    return np.interp(lam, fine, m, left=0, right=0)


def fit_scale(y, m, ib):
    ok = ib & np.isfinite(y) & (m > 0)
    return float(np.sum(y[ok] * m[ok]) / np.sum(m[ok] ** 2)) if ok.sum() > 5 else np.nan


def powerlaw_index(lam, ratio, ib):
    ok = ib & np.isfinite(ratio) & (ratio > 0)
    if ok.sum() < 10:
        return np.nan, np.nan
    p, cov = np.polyfit(np.log(lam[ok]), np.log(ratio[ok]), 1, cov=True)
    return float(p[0]), float(np.sqrt(cov[0, 0]))


# ---------------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------------

def plot(path, res, title, tmpl_label, power, lo, hi, xlim):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(4, 1, figsize=(11, 13), sharex=True,
                            gridspec_kw=dict(height_ratios=[3, 1.3, 3, 1.3]))
    for j, feat in enumerate('AB'):
        ax, axr = axs[2 * j], axs[2 * j + 1]
        f = res[feat]
        lam = f['lam']
        nexp = f['traces'].shape[0] // 2
        for i, tr in enumerate(f['traces']):
            ax.plot(lam, tr, color='C0' if i < nexp else 'C1', lw=0.4, alpha=0.25)
        ax.fill_between(lam, f['median'] - f['err'], f['median'] + f['err'],
                        color='k', alpha=0.3, lw=0)
        ax.plot(lam, f['median'], 'k', lw=1.3,
                label=f'robust median of {len(f["traces"])} traces ({feat}1 blue, {feat}2 orange; '
                      'grey = 1.25 MAD/√N)')
        if f.get('model') is not None:
            ax.plot(lam, f['model'], 'r', lw=1.1,
                    label=f'{tmpl_label} F$_\\lambda$·λ·λ$^{{{power:g}}}$ × throughput, blurred, scaled')
            axr.plot(lam, f['ratio'], 'k', lw=1)
            axr.axhline(1, color='r', lw=0.6)
            txt = ', '.join(f'{a}: λ^{f["p"][a][0]:+.2f}±{f["p"][a][1]:.2f}' for a in f['p'])
            axr.text(0.01, 0.95, f'data/model per arm {txt}', transform=axr.transAxes,
                     va='top', fontsize=8)
            axr.set_ylim(0.5, 1.5)
        axr.set_ylabel('data / model')
        ib = f['ib']
        top = np.nanpercentile(f['median'][ib], 99) * 1.5 if ib.any() else 1
        ax.set_ylim(-0.12 * top, top)
        ax.axhline(0, color='0.5', lw=0.5)
        ax.set_ylabel(f'{feat} flux / halo per radial px')
        ax.legend(fontsize=7.5, loc='upper right')
        ax.set_title(f'feature {feat}: k = {f["k"]:.1f} px/µm, trace σ = {f["sigma_px"]:.2f} px',
                     fontsize=9)
    for a in axs:
        a.axvspan(lo, hi, color='0.93', zorder=-5)
    axs[-1].set_xlim(*xlim)
    axs[-1].set_xlabel('λ = r / k (µm)')
    fig.suptitle(title, fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def run_filter(args, filt, read):
    rows, files, cfg, k = load_run(args.run_dir, filt)
    at = tuple(float(v) for v in args.star_at.split(',')) if args.star_at else None
    scas = sorted({int(f['sca']) for f in files})
    sca = args.sca if args.sca is not None else (scas[0] if len(scas) == 1 else None)
    if sca is None:
        sys.exit(f'{filt}: the run has SCAs {scas}; pick one with --sca')
    stars = pick_stars(rows, files, sca, at, args.star_tol)
    if not stars:
        sys.exit(f'{filt} SCA {sca}: no star found')
    _log(f'{filt} SCA {sca:02d}: {len(stars)} exposures, star near '
         f'({np.median([s["x"] for s in stars]):.1f}, {np.median([s["y"] for s in stars]):.1f}), '
         f'n_sat {int(np.median([s["n_sat"] for s in stars]))}')
    images = []
    bad_bits = cfg.get('bad_bits', g._bad_bits())
    for i, s in enumerate(stars):
        data, dq = read(sca_filename(s['label'], sca))
        good = (np.isfinite(data) & ((dq & bad_bits) == 0)).astype(np.float32)
        images.append((np.where(good > 0, data, 0.0).astype(np.float32), good))
        _log(f'  read {i + 1}/{len(stars)} {s["label"]}')
    lo, hi, _ = g.band(filt)
    n_dark = 0
    if args.mask_dark_rows:
        dark = dark_rows_mask(images, stars, half=max(k.values()) * (hi + 0.25))
        n_dark = int(dark.sum())
        images = [(img, np.where(dark, 0.0, good).astype(np.float32)) for img, good in images]
        _log(f'  dark-row mask: {n_dark} px')
    angles = cfg.get('angles', g.ARMS)
    angles = {**angles, **(cfg.get('angles_by_sca') or {}).get(str(sca), {})}   # run made with --angles-file
    r_max = args.r_max or max(k.values()) * (hi + 0.25)
    r = np.arange(args.r_min, r_max, 1.0)
    tmpl = None
    if args.irtf or args.template:
        tl, tf, tpath = load_template(args.template, args.irtf, TEMPLATE_CACHE, args.telluric)
        tmpl = (tl, tf, args.irtf or os.path.basename(tpath))
    res, fit = {}, {'filter': filt, 'sca': sca, 'run_dir': os.path.abspath(args.run_dir),
                    'labels': [s['label'] for s in stars],
                    'star_xy': [[s['x'], s['y']] for s in stars],
                    'efficiency_power': args.efficiency_power,
                    'bg_mode': args.bg_mode, 'mask_dark_rows': bool(args.mask_dark_rows), 'n_dark_masked': n_dark,
                    'template': tmpl[2] if tmpl else None, 'arms': {}, 'features': {}}
    for feat in 'AB':
        lam = r / k[feat]
        ib = (lam > lo + EDGE_MARGIN) & (lam < hi - EDGE_MARGIN)
        arms = [a for a in angles if a.startswith(feat)]
        ex = {}
        for arm in arms:
            ex[arm] = extract_arm(images, stars, float(angles[arm]), r, ib, width=args.width,
                                  bg_in=args.bg_in, bg_out=args.bg_out, bg_smooth=args.bg_smooth,
                                  min_cov=args.min_cov, fit_trace=not args.no_fit_trace,
                                  bg_mode=args.bg_mode, band_windows=band_windows(k[feat], filt))
            e = ex[arm]
            _log(f'  {arm}: trace offset {e["trace"][1]:+.2f} px {e["trace"][0]:+.4f} px/px, '
                 f'σ {e["sigma_px"]:.2f} px, radii lost in every exposure '
                 f'{int((~np.isfinite(e["flux"])).all(axis=0).sum())}')
        F = np.vstack([ex[a]['flux'] for a in arms])
        med, err, n = robust_median(F, args.min_traces)
        sig = float(np.mean([ex[a]['sigma_px'] for a in arms]))
        f = {'lam': lam, 'traces': F, 'median': med, 'err': err, 'n': n, 'ib': ib,
             'k': k[feat], 'sigma_px': sig, 'model': None, 'ratio': None, 'p': {}}
        if tmpl:
            m = model_trace(lam, tmpl[0], tmpl[1], filt, sca, args.efficiency_power, sig / k[feat])
            a = fit_scale(med, m, ib)
            f['model'] = a * m
            with np.errstate(invalid='ignore', divide='ignore'):
                f['ratio'] = np.where(m > 0.3 * np.nanmax(m), med / f['model'], np.nan)
                for arm in arms:
                    am, _, _ = robust_median(ex[arm]['flux'], max(2, args.min_traces // 2))
                    f['p'][arm] = powerlaw_index(lam, am / f['model'], ib)
            f['p'][feat] = powerlaw_index(lam, f['ratio'], ib)
            fit['features'][feat] = {'k': k[feat], 'scale': a, 'p': f['p'][feat][0],
                                     'p_err': f['p'][feat][1],
                                     'resid_rms': float(np.nanstd((f['ratio'] - 1)[ib]))}
        else:
            fit['features'][feat] = {'k': k[feat]}
        for arm in arms:
            fit['arms'][arm] = {'angle': float(angles[arm]), 'trace_offset_px': float(ex[arm]['trace'][1]),
                                'trace_slope': float(ex[arm]['trace'][0]),
                                'sigma_px': ex[arm]['sigma_px'],
                                'template': [round(float(v), 4) for v in ex[arm]['template']],
                                'p': f['p'].get(arm, (np.nan, np.nan))[0],
                                'p_err': f['p'].get(arm, (np.nan, np.nan))[1]}
        res[feat] = f
        res[feat]['arm_flux'] = {a: ex[a]['flux'] for a in arms}
    tag = f'{filt}_sca{sca:02d}' + (f'_{args.tag}' if args.tag else '')
    os.makedirs(args.out_dir, exist_ok=True)
    base = os.path.join(args.out_dir, f'grating_spec_{tag}')
    np.savez(base + '_traces.npz', r=r, labels=np.array(fit['labels']),
             **{a: res[feat]['arm_flux'][a] for feat in 'AB' for a in res[feat]['arm_flux']})
    with open(base + '_spectrum.csv', 'w') as fh:
        fh.write('feature,r_px,lam_um,median,err,n,model,ratio\n')
        for feat in 'AB':
            f = res[feat]
            for i in range(r.size):
                mv = f['model'][i] if f['model'] is not None else np.nan
                rv = f['ratio'][i] if f['ratio'] is not None else np.nan
                fh.write(f'{feat},{r[i]:.0f},{f["lam"][i]:.5f},{f["median"][i]:.6g},'
                         f'{f["err"][i]:.3g},{f["n"][i]},{mv:.6g},{rv:.5g}\n')
    with open(base + '_fit.json', 'w') as fh:
        json.dump(fit, fh, indent=1, default=float)
    title = (f'{filt} SCA{sca:02d}: star at ({fit["star_xy"][0][0]:.0f}, {fit["star_xy"][0][1]:.0f}), '
             f'{len(stars)} exposures × 2 arms, optimal extraction along the fitted trace')
    plot(base + '.png', res, title, tmpl[2] if tmpl else '', args.efficiency_power, lo, hi,
         (lo - 0.13, hi + 0.15))
    for feat in 'AB':
        ff = fit['features'][feat]
        if 'p' in ff:
            _log(f'{feat}: data/model ∝ λ^{ff["p"]:+.2f} ± {ff["p_err"]:.2f} '
                 f'(efficiency λ^{args.efficiency_power:g} assumed), rms {ff["resid_rms"]:.3f}')
    _log(f'wrote {base}.png, _spectrum.csv, _fit.json, _traces.npz')


@roman_cmdlog.logged('roman-grating-spec')
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0], epilog=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('run_dir', help='roman-psf-grating output folder (spectra_*.npz)')
    ap.add_argument('--filters', default=None,
                    help='Filters (default: every spectra_*.npz in the folder)')
    ap.add_argument('--sca', type=int, default=None, help='SCA (needed when the run has several)')
    ap.add_argument('--star-at', default=None, metavar='X,Y',
                    help='Star nearest this pixel (default: most saturated pixels)')
    ap.add_argument('--star-tol', type=float, default=5.0, help='Match radius for --star-at (px)')
    ap.add_argument('--out-dir', default=None, help='Output folder (default RUN_DIR/spec)')
    ap.add_argument('--tag', default='', help='Suffix for the output names')
    ap.add_argument('--l2-dir', default=None, help='Local *_cal.asdf instead of MAST')
    ap.add_argument('--cache', default=None, metavar='DIR',
                    help='Keep data/dq as .npy here (~130 MB per file) for reruns')
    ap.add_argument('--server', default=None, help='MAST base URL override (default production)')
    ap.add_argument('--width', type=int, default=4, help='Strip half width, px (default 4)')
    ap.add_argument('--bg-in', type=float, default=8, help='Side-strip inner offset, px (8)')
    ap.add_argument('--bg-out', type=float, default=12, help='Side-strip outer offset, px (12)')
    ap.add_argument('--bg-smooth', type=int, default=15,
                    help='Running median of the background over radii (15)')
    ap.add_argument('--bg-mode', choices=('side', 'template'), default='side',
                    help='Background: side-strip median (side, default), or a per-radius fit of '
                         'line + band templates measured out of band (template; see extract_arm)')
    ap.add_argument('--mask-dark-rows', action='store_true',
                    help='Mask dark row-like lines found in the median of the star frames '
                         '(1028 F087 SCA 18: rows 35 %% low under the star light only)')
    ap.add_argument('--min-cov', type=float, default=0.6,
                    help="Minimum good fraction of the template's weight per radius (0.6)")
    ap.add_argument('--min-traces', type=int, default=8,
                    help='Minimum traces for the median at a radius (8)')
    ap.add_argument('--no-fit-trace', action='store_true',
                    help='Strip on the nominal arm line (no trace fit)')
    ap.add_argument('--r-min', type=float, default=100.0, help='Inner radius, px (100)')
    ap.add_argument('--r-max', type=float, default=None,
                    help='Outer radius, px (default k_max × (red edge + 0.25 µm))')
    ap.add_argument('--irtf', default=None, metavar='NAME',
                    help='IRTF spectral library file stem, e.g. K4-III_HD207991 (downloaded)')
    ap.add_argument('--template', default=None, metavar='FILE',
                    help='Template spectrum: columns λ (µm), F_λ (any units)')
    ap.add_argument('--telluric', default=TELLURIC_DEFAULT,
                    help=f'λ ranges (µm) dropped from the template ({TELLURIC_DEFAULT}; "" = none)')
    ap.add_argument('--efficiency-power', type=float, default=-2.0,
                    help='Grating efficiency ∝ λ^this (default −2: phase ripple)')
    args = ap.parse_args(argv)
    args.out_dir = args.out_dir or os.path.join(args.run_dir, 'spec')
    if args.filters:
        filters = [f.strip().upper() for f in args.filters.split(',') if f.strip()]
    else:
        filters = sorted(os.path.basename(p)[8:-4]
                         for p in glob.glob(os.path.join(args.run_dir, 'spectra_*.npz')))
    if not filters:
        sys.exit(f'no spectra_*.npz in {args.run_dir}')
    read = _Reader(args.l2_dir, args.cache, args.server)
    for filt in filters:
        run_filter(args, filt, read)


if __name__ == '__main__':
    main()
