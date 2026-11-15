"""M13 (1055) F146 SCA02 light curves: viewer (cutout + light curve) and a transit/eclipse search.

Inputs are the step 4/5 products in s3-nexus/01055/analysis/m13_work (see
notebooks/m13_timeseries_next_steps.md): ``<work>/lightcurves.npz`` (F, E: stars x exposures, already
divided by the exposure zeropoints; mjd; exps), the master list of the box, the 720 ×4 drizzle and,
for per-exposure cutouts, the L2 files (data + dumo).

    import m13_lc_tools as lct
    lc = lct.load()                       # default: step4_dumo if finished, else step4_all
    lct.show(lc, 1234)                    # cutout + light curve + per-dither + neighbours
    cand = lct.search(lc)                 # one row per star: best dip, control, vetting columns
    lct.show(lc, i, event=cand[i])        # event shaded, folded panel if periodic
"""
from pathlib import Path
import os
import numpy as np
import matplotlib.pyplot as plt
from astropy.io import fits
from astropy.table import Table
from scipy.spatial import cKDTree

ROOT = Path(os.environ.get('ROMAN_PHOT_OUTPUT_ROOT', '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/'))
ANALYSIS = Path('/home/mrizzo/roman-mast-tools/s3-nexus/01055/analysis')
MASTER = ANALYSIS / 'm13_timeseries_sca02' / 'master_box_x2300-2812_y1800-2312.csv'
DRIZZLE = (ROOT / '01055/exposures/v0105501001001004001_prog01055_filter_F146_dither01_stack720'
           / 'drizzle_x4/sca_02.fits')
L2 = ROOT / '01055/l2_mast/F146_wfi02'
IMAGE_OS = 4                               # image px per reference native px (4 = drizzle, 1 = native stack)
SCA = 2
EXPOSURE_S = 66.0


def configure(sca, image, oversample=1, l2=None):
    """Other SCAs (m13_allsca_plan.md): cutouts from `image` (e.g. scaNN/stack/.../sca_NN.fits, `oversample`
    image px per native px) and L2 cutouts from `l2` (local folder) or, if None, streamed from MAST."""
    global DRIZZLE, IMAGE_OS, SCA, L2
    DRIZZLE, IMAGE_OS, SCA, L2 = Path(image), int(oversample), int(sca), (Path(l2) if l2 else None)
DURATIONS_MIN = (15, 30, 60, 120, 240)     # box widths of the single-event search


class LC:
    """Normalised light curves + bookkeeping. R = F / per-star median (NaN = missing)."""

    def __init__(self, work, dither_correct=True, master=None):
        self.work = Path(work)
        d = np.load(self.work / 'lightcurves.npz')
        self.F, self.E, self.mjd, self.exps = d['F'], d['E'], d['mjd'], d['exps'].astype(str)
        self.t_h = (self.mjd - self.mjd[0]) * 24
        m = Table.read(MASTER if master is None else master)
        for c in ('saturated', 'near_saturated'):
            m[c] = np.array([str(v) == 'True' for v in m[c]])
        self.m = m
        self.x, self.y = np.asarray(m['x_nat'], float), np.asarray(m['y_nat'], float)
        self.clean = ~m['saturated'] & ~m['near_saturated']
        self.tree = cKDTree(np.c_[self.x, self.y])
        self.obs = np.array([e[13:16] for e in self.exps])          # observation 004..013 (~1.75 h each)
        self.pos = np.array([e[16:19] for e in self.exps])          # visit 001..012 = dither position
        self.pos_exp = np.array([e[16:25] for e in self.exps])      # visit + exposure: 72 pointings
        self.med = np.nanmedian(self.F, 1)
        self.R = self.F / self.med[:, None]
        self.dither_correct = dither_correct
        if dither_correct:
            self.R = self.R / self._dither_terms(self.R)
        self.nobs = np.isfinite(self.R).sum(1)
        self.mag = -2.5 * np.log10(self.med)
        self.sig = self._robust_rms(self.R)
        self.floor = self._floor()

    def _dither_terms(self, R):
        """Per star and pointing (72, repeated in all 10 observations): median over the observations.
        Static detector effects (defects, flat errors under a star) live here; a real event shows up in
        one observation only, which the median over 10 ignores. Signals with a period of one observation
        (1.75 h) or its harmonics are removed too."""
        T = np.ones_like(R)
        for p in np.unique(self.pos_exp):
            k = self.pos_exp == p
            T[:, k] = np.nanmedian(R[:, k], 1)[:, None]
        return np.where(np.isfinite(T) & (T > 0), T, 1.0)

    @staticmethod
    def _robust_rms(R):
        return 1.4826 * np.nanmedian(np.abs(R - np.nanmedian(R, 1)[:, None]), 1)

    def _floor(self):
        """Typical robust rms at each star's magnitude (median of clean stars in 0.25-mag bins)."""
        bins = np.arange(np.nanpercentile(self.mag, .5), np.nanpercentile(self.mag, 99.5) + .25, .25)
        ib = np.digitize(self.mag, bins)
        fl = np.full(len(self.mag), np.nan)
        good = self.clean & (self.nobs > 0.8 * len(self.exps))
        for b in np.unique(ib):
            s = (ib == b) & good
            if s.sum() > 10:
                fl[ib == b] = np.nanmedian(self.sig[s])
        return fl

    def neighbours(self, i, r=4.0):
        """Master-list stars within r native px, nearest first, with their flux ratio to star i."""
        j = [k for k in self.tree.query_ball_point((self.x[i], self.y[i]), r) if k != i]
        j = np.array(sorted(j, key=lambda k: np.hypot(self.x[k] - self.x[i], self.y[k] - self.y[i])), int)
        return j, np.hypot(self.x[j] - self.x[i], self.y[j] - self.y[i]), self.med[j] / self.med[i]


def load(work=None, **kw):
    """kw: dither_correct, master (master-list CSV whose rows are the light-curve rows; default the box)."""
    if work is None:
        w = ANALYSIS / 'm13_work'
        work = w / 'step4_dumo' if (w / 'step4_dumo' / 'lightcurves.npz').exists() else w / 'step4_all'
    print('light curves from', work)
    return LC(work, **kw)


# ---------------------------------------------------------------- cutouts
def drizzle_cutout(x, y, half=12):
    """×4 drizzle around reference native (x, y); returns image (drz px) and its extent in native px."""
    k = IMAGE_OS
    xd, yd = k * (x + .5) - .5, k * (y + .5) - .5
    h = k * half
    x0, y0 = int(round(xd)) - h, int(round(yd)) - h
    with fits.open(DRIZZLE, memmap=True) as hd:
        sci = hd['SCI'] if 'SCI' in hd else hd[0]
        im = np.array(sci.section[max(y0, 0):y0 + 2 * h + 1, max(x0, 0):x0 + 2 * h + 1], float)
    if im.shape != (2 * h + 1, 2 * h + 1):          # SCA edge: pad with NaN
        pad = np.full((2 * h + 1, 2 * h + 1), np.nan)
        pad[max(-y0, 0):max(-y0, 0) + im.shape[0], max(-x0, 0):max(-x0, 0) + im.shape[1]] = im
        im = pad
    to_nat = lambda v: (v + .5) / k - .5
    return im, (to_nat(x0 - .5), to_nat(x0 + 2 * h + .5), to_nat(y0 - .5), to_nat(y0 + 2 * h + .5))


def exposure_cutout(name, x, y, half=12, dumo=True):
    """L2 data (+ dumo) around this exposure's native (x, y): image, extent, DQ."""
    import asdf
    fn = f'r{name}_wfi{SCA:02d}_f146_cal.asdf'
    x0, y0 = int(round(x)) - half, int(round(y)) - half
    s = np.s_[y0:y0 + 2 * half + 1, x0:x0 + 2 * half + 1]
    if L2 is None:                                   # stream (configure(l2=None))
        import roman_mast as rm
        global _MISSIONS
        if '_MISSIONS' not in globals():
            _MISSIONS = rm.connect()
        opened = _MISSIONS.read_product(fn)          # an open AsdfFile
    else:
        opened = asdf.open(L2 / fn, lazy_load=True, memmap=False)
    with opened as af:
        r = af['roman']
        im = np.array(r['data'][s], float)
        if dumo:
            im += np.array(r['dumo'][s], float)
        dq = np.array(r['dq'][s])
    return im, (x0 - .5, x0 + 2 * half + .5, y0 - .5, y0 + 2 * half + .5), dq


def exposure_positions(lc, i):
    """Star i's refined native position in every exposure (step-4 parts tables, cached once in
    <work>/positions.npz)."""
    if not hasattr(lc, 'X'):
        f = lc.work / 'positions.npz'
        if f.exists():
            d = np.load(f); lc.X, lc.Y = d['X'], d['Y']
        else:
            lc.X = np.full(lc.F.shape, np.nan); lc.Y = lc.X.copy()
            for k, e in enumerate(lc.exps):
                t = Table.read(lc.work / 'parts' / f'{e}.csv')
                ids = np.asarray(t['id'])
                lc.X[ids, k], lc.Y[ids, k] = t['x'], t['y']
            np.savez_compressed(f, X=lc.X, Y=lc.Y)
    return {e: (lc.X[i, k], lc.Y[i, k]) for k, e in enumerate(lc.exps) if np.isfinite(lc.X[i, k])}


def difference_image(lc, i, in_event, half=12, max_per_side=24):
    """Mean of in-event minus mean of out-of-event L2 cutouts at the same pointings (other
    observations), shifted to whole pixels around the star. A real dip on the target puts a negative
    star-shaped residual on the target; a dip that comes from a neighbour puts it on the neighbour."""
    pos = exposure_positions(lc, i)
    ins = [e for e, k in zip(lc.exps, in_event) if k and e in pos][:max_per_side]
    same = set(lc.pos_exp[np.isin(lc.exps, ins)])
    outs = [e for e, k in zip(lc.exps, in_event) if not k and e in pos and e[16:25] in same][:max_per_side]
    stack = lambda names: np.nanmean([exposure_cutout(e, *pos[e], half)[0] for e in names], 0)
    return stack(ins) - stack(outs), len(ins), len(outs)


# ---------------------------------------------------------------- search
def _box_scan(r, t, w, dur_h):
    """Weighted mean of r in a running box of width dur_h (hours) centred on each sample."""
    n = len(t)
    lo = np.searchsorted(t, t - dur_h / 2)
    hi = np.searchsorted(t, t + dur_h / 2, side='right')
    cw = np.r_[0, np.cumsum(w)]
    cwr = np.r_[0, np.cumsum(w * r)]
    sw = cw[hi] - cw[lo]
    return np.where(sw > 0, (cwr[hi] - cwr[lo]) / np.where(sw > 0, sw, 1), np.nan), hi - lo


def search(lc, durations_min=DURATIONS_MIN, min_points=6, periodic=True, stars=None):
    """Single-event box search on every star (dip and, as a control, the same search for a
    brightening), plus BLS for periods of 0.5-8.75 h (≥ 2 events in 17.5 h).

    SNR = box depth / (σ_white/√n ⊕ σ_red(duration)), with σ_red measured on the star's own light
    curve binned to that duration, so correlated noise counts. The same scan on −(R−1) gives the
    brightening SNR: for a symmetric noise process dips and brightenings are equally common, so the
    brightening distribution at each magnitude is the empirical false-alarm rate."""
    t = lc.t_h
    stars = np.arange(len(lc.med)) if stars is None else np.asarray(stars)
    rows = []
    for i in stars:
        r = lc.R[i]
        ok = np.isfinite(r)
        if ok.sum() < 0.5 * len(r):
            continue
        tt, rr = t[ok], r[ok] - 1.0
        s_w = 1.4826 * np.median(np.abs(rr - np.median(rr)))
        if not np.isfinite(s_w) or s_w <= 0:
            continue
        # isolated outliers (cosmic-ray/jump leftovers, a dropped neighbour in one exposure) make the
        # brightening tail heavier than the dip tail; an event of >= 15 min spans >= 6 exposures, so
        # clipping points > 4σ off a 7-point running median can't remove one
        from scipy.ndimage import median_filter
        keep = np.abs(rr - median_filter(rr, 7, mode='nearest')) < 4 * s_w
        tt, rr = tt[keep], rr[keep]
        w = np.ones_like(rr)
        best = dict(snr=-np.inf)
        best_up = -np.inf
        for d in durations_min:
            dh = d / 60
            b, n = _box_scan(rr, tt, w, dh)
            # red noise at this duration: robust rms of non-overlapping bins of width dh
            edges = np.arange(tt[0], tt[-1] + dh, dh)
            idx = np.digitize(tt, edges)
            bm = np.array([np.mean(rr[idx == k]) for k in np.unique(idx) if (idx == k).sum() >= min_points])
            s_bin = 1.4826 * np.median(np.abs(bm - np.median(bm))) if len(bm) > 5 else np.nan
            nn = np.maximum(n, 1)
            sig = np.sqrt(np.maximum(s_bin**2, (s_w / np.sqrt(nn))**2)) if np.isfinite(s_bin) else s_w / np.sqrt(nn)
            snr = np.where(n >= min_points, -b / sig, np.nan)
            snr_up = np.where(n >= min_points, b / sig, np.nan)
            k = np.nanargmax(snr)
            if snr[k] > best['snr']:
                best = dict(snr=float(snr[k]), t0_h=float(tt[k]), dur_min=d, depth=float(-b[k]), n_in=int(n[k]),
                            beta=float(sig[k] / (s_w / np.sqrt(n[k]))))
            best_up = max(best_up, float(np.nanmax(snr_up)))
        row = dict(n_clipped=int((~keep).sum()), id=int(i), x_nat=lc.x[i], y_nat=lc.y[i], flux=lc.med[i], mag_inst=lc.mag[i],
                   clean=bool(lc.clean[i]), n_obs=int(lc.nobs[i]), rms=float(s_w), rms_expected=float(lc.floor[i]),
                   snr_up=best_up, **best)
        rows.append(row)
    cand = Table(rows)
    _vet(lc, cand)
    if periodic:
        _bls(lc, cand)
    return cand


def in_event(lc, row, pad=1.0):
    """Exposures inside the event box (pad × duration)."""
    return np.abs(lc.t_h - row['t0_h']) <= pad * row['dur_min'] / 120


def _vet(lc, cand):
    """Columns that tell a star's own dip from systematics:
    n_pos_in        distinct dither pointings among the in-event exposures (a defect hits one)
    common_mode     fraction of all stars with a ≥ 3σ box dip at the same time and duration that is
                    also ≥ 30 % of the target's depth
    nb_dip_ratio    largest neighbour (< 4 px) flux loss (DN/s) in the event / the target's:
                    > 1 → the neighbour is the star that dims (blend), < 1 → the target
    depth_true      depth corrected for the light of master-list neighbours in a 1.5 px radius"""
    t = lc.t_h
    n = len(cand)
    for c in ('n_pos_in', 'common_mode', 'nb_dip_ratio', 'nb_id', 'depth_true'):
        cand[c] = np.full(n, np.nan)
    # common mode: box dips of all clean stars at each (t0, duration) used
    cache = {}
    good = lc.clean & (lc.nobs > 0.8 * len(t))
    for k, row in enumerate(cand):
        if not np.isfinite(row['snr']):
            continue
        ev = in_event(lc, row, .5)
        cand['n_pos_in'][k] = len(set(lc.pos_exp[ev & np.isfinite(lc.R[row['id']])]))
        key = (round(row['t0_h'], 2), row['dur_min'])
        if key not in cache:
            dip = 1 - np.nanmean(lc.R[good][:, ev], 1)
            err = lc.sig[good] / np.sqrt(max(ev.sum(), 1))
            cache[key] = dip, dip > 3 * err
        # a 3σ cut alone counts red noise on long boxes (median 0.07 over the whole SCA): a systematic dims
        # stars by a similar fraction, so also require 30 % of the target's depth
        dip, sig3 = cache[key]
        cand['common_mode'][k] = np.nanmean(sig3 & (dip > 0.3 * row['depth']))
        j, dist, fr = lc.neighbours(row['id'], 4.0)
        if len(j) and row['depth'] > 0:
            # lost flux (DN/s) of each neighbour over that of the target: light leaking between two
            # stars loses part of it either way, so the star that loses more DN/s is the one that dims
            ratio = (1 - np.nanmean(lc.R[j][:, ev], 1)) * fr / row['depth']
            if np.isfinite(ratio).any():
                q = np.nanargmax(ratio)
                cand['nb_dip_ratio'][k], cand['nb_id'][k] = ratio[q], j[q]
        jj, _, frr = lc.neighbours(row['id'], 1.5)
        cand['depth_true'][k] = row['depth'] * (1 + frr.sum())


def _bls(lc, cand, pmin_h=0.5, pmax_h=8.75):
    from astropy.timeseries import BoxLeastSquares
    periods = np.exp(np.linspace(np.log(pmin_h), np.log(pmax_h), 3000))
    durs = np.array([d / 60 for d in DURATIONS_MIN if d / 60 < pmin_h])
    for c in ('bls_period_h', 'bls_t0_h', 'bls_depth', 'bls_snr', 'bls_odd_even'):
        cand[c] = np.full(len(cand), np.nan)
    for k, row in enumerate(cand):
        r = lc.R[row['id']]
        ok = np.isfinite(r)
        if ok.sum() < 100:
            continue
        b = BoxLeastSquares(lc.t_h[ok], r[ok], dy=np.full(ok.sum(), row['rms']))
        res = b.power(periods, durs, objective='snr')
        q = np.argmax(res.power)
        st = b.compute_stats(res.period[q], res.duration[q], res.transit_time[q])
        cand['bls_period_h'][k], cand['bls_t0_h'][k] = res.period[q], res.transit_time[q]
        cand['bls_depth'][k], cand['bls_snr'][k] = res.depth[q], res.depth_snr[q]
        do, de = st['depth_odd'], st['depth_even']
        cand['bls_odd_even'][k] = abs(do[0] - de[0]) / np.hypot(do[1], de[1])


def false_alarm_threshold(cand, frac=1e-3, nbins=8):
    """Per-magnitude SNR above which only `frac` of the brightening (control) searches land.
    Returns the bin edges and thresholds; use with `candidates`."""
    m = np.asarray(cand['mag_inst'])
    edges = np.nanpercentile(m, np.linspace(0, 100, nbins + 1))
    thr = np.array([np.nanquantile(np.asarray(cand['snr_up'])[(m >= a) & (m <= b)], 1 - frac)
                    for a, b in zip(edges[:-1], edges[1:])])
    return edges, thr


def candidates(cand, frac=1e-3, max_common=0.02, min_pos=3, max_nb=0.8, max_odd_even=3):
    """Dips above the brightening false-alarm threshold that pass the vetting cuts."""
    edges, thr = false_alarm_threshold(cand, frac)
    ib = np.clip(np.digitize(cand['mag_inst'], edges) - 1, 0, len(thr) - 1)
    clean = np.array([str(v) == 'True' for v in cand['clean']])     # bool, or str after a CSV round trip
    keep = (cand['snr'] > thr[ib]) & clean & (cand['common_mode'] < max_common) \
        & (cand['n_pos_in'] >= min_pos) & ~(cand['nb_dip_ratio'] > max_nb)
    oe = np.asarray(cand['bls_odd_even']) if 'bls_odd_even' in cand.colnames else np.zeros(len(cand))
    out = cand[keep]
    out['odd_even_flag'] = oe[keep] > max_odd_even
    out['snr_threshold'] = thr[ib][keep]
    out.sort('snr', reverse=True)
    return out


def inject(lc, stars, depth, dur_min=60, t0_h=None, seed=0):
    """Copy of lc with a box dip of `depth` (fraction) injected into `stars` (completeness tests)."""
    import copy
    rng = np.random.default_rng(seed)
    new = copy.copy(lc)
    new.R = lc.R.copy()
    t0 = {}
    for i in stars:
        c = rng.uniform(lc.t_h[0] + 1, lc.t_h[-1] - 1) if t0_h is None else t0_h
        t0[i] = c
        new.R[i, np.abs(lc.t_h - c) <= dur_min / 120] *= 1 - depth
    return new, t0


# ---------------------------------------------------------------- viewer
NB_COLORS = ('C1', 'C2', 'C4', 'C5', 'C6')


def _stretch(im, ref_peak):
    """log stretch from 1 % to 2× the target's peak above the local sky, so the target shows whatever
    its neighbours are like."""
    sky = np.nanpercentile(im, 10)
    pk = max(ref_peak - sky, 1e-6)
    return np.log10(np.clip((im - sky) / pk, 1e-2, 2))


def show(lc, i, event=None, half=12, bin_n=6, exposure=None, n_neighbours=3, save=None):
    """Cutout of star i (×4 drizzle, master list marked) next to its light curve.

    Panels: drizzle cutout | light curve (points + per-visit bins of `bin_n`, event shaded) /
    flux per dither pointing in each observation (systematics: a defect follows the pointing,
    a real signal follows time) / the nearest neighbours' light curves on the same time axis.
    `exposure` (name) adds the L2+dumo cutout of that exposure under the drizzle one.
    `event` is a row of `search()`; with a BLS period a folded panel is added."""
    periodic = event is not None and 'bls_period_h' in event.colnames and np.isfinite(event['bls_period_h']) \
        and event['bls_snr'] > event['snr']
    fig = plt.figure(figsize=(15, 8.5))
    gs = fig.add_gridspec(4 if periodic else 3, 2, width_ratios=(1, 2.6), hspace=.6, wspace=.12)
    r = lc.R[i]
    th = lc.t_h

    # --- cutouts
    im, ext = drizzle_cutout(lc.x[i], lc.y[i], half)
    ax = fig.add_subplot(gs[:2, 0])
    c = im.shape[0] // 2
    ax.imshow(_stretch(im, np.nanmax(im[c - 3:c + 4, c - 3:c + 4])), origin='lower', extent=ext, cmap='gray')
    j = np.array(lc.tree.query_ball_point((lc.x[i], lc.y[i]), half * 1.4), int)
    j = j[j != i]
    ax.scatter(lc.x[j], lc.y[j], s=12 * np.clip(lc.med[j] / lc.med[i], .1, 4), facecolors='none',
               edgecolors='C0', lw=.6)                          # master list, area ∝ flux ratio
    ax.plot(lc.x[i], lc.y[i], '+', c='r', ms=14, mew=1.2)
    jn, dist, fr = lc.neighbours(i, 4.0)
    for k, (jj, f) in enumerate(zip(jn[:n_neighbours], fr[:n_neighbours])):
        ax.annotate(f'#{jj}\n{f:.2f}×', (lc.x[jj], lc.y[jj]), color=NB_COLORS[k % 5], fontsize=7,
                    xytext=(4, 4), textcoords='offset points')
    ax.set(xlim=ext[:2], ylim=ext[2:], title=f'#{i}  ×4 drizzle (native px)')
    ax.tick_params(labelsize=7)
    if exposure is not None:
        pos = exposure_positions(lc, i)
        ax2 = fig.add_subplot(gs[2:, 0])
        e_im, e_ext, dq = exposure_cutout(exposure, *pos[exposure], half)
        cx, cy = int(round(pos[exposure][0])) - int(e_ext[0] + .5), int(round(pos[exposure][1])) - int(e_ext[2] + .5)
        ax2.imshow(_stretch(e_im, np.nanmax(e_im[cy - 1:cy + 2, cx - 1:cx + 2])), origin='lower', extent=e_ext, cmap='gray')
        ax2.plot(*pos[exposure], '+', c='r', ms=14, mew=1.2)
        ax2.set_title(f'{exposure} (L2 + dumo)', fontsize=8); ax2.tick_params(labelsize=7)
    else:
        ax2 = fig.add_subplot(gs[2:, 0]); ax2.axis('off')
        txt = (f'x {lc.x[i]:.1f}  y {lc.y[i]:.1f}\nflux {lc.med[i]:.0f} DN/s  mag_inst {lc.mag[i]:.2f}\n'
               f'robust rms {100 * lc.sig[i]:.2f} %  (typical {100 * lc.floor[i]:.2f} %)\n'
               f'{lc.nobs[i]}/{len(th)} exposures\n'
               f'saturated {bool(lc.m["saturated"][i])}  near_sat {bool(lc.m["near_saturated"][i])}\n'
               f'dither-corrected {lc.dither_correct}\nneighbours < 4 px: ' +
               ', '.join(f'#{a} ({d:.1f} px, {f:.2f}×)' for a, d, f in zip(jn, dist, fr)))
        if event is not None:
            txt += (f'\n\nevent: t0 {event["t0_h"]:.2f} h, {event["dur_min"]} min, depth {100 * event["depth"]:.2f} %'
                    f'\nSNR {event["snr"]:.1f} (brightening control {event["snr_up"]:.1f}), β {event["beta"]:.2f}'
                    f'\ncommon mode {event["common_mode"]:.3f}, pointings in event {event["n_pos_in"]:.0f}')
        ax2.text(0, 1, txt, va='top', fontsize=8, family='monospace', transform=ax2.transAxes)

    # --- light curve
    a = fig.add_subplot(gs[0, 1])
    a.plot(th, r, '.', ms=2, c='0.6')
    vk = np.array([e[13:19] for e in lc.exps])
    for k in np.unique(vk):
        s = vk == k
        a.plot(th[s].mean(), np.nanmean(r[s]), 'o', ms=3.5, c='C3')
    if event is not None and np.isfinite(event['t0_h']):
        a.axvspan(event['t0_h'] - event['dur_min'] / 120, event['t0_h'] + event['dur_min'] / 120, color='C1', alpha=.2)
    for o in np.unique(lc.obs)[1:]:
        a.axvline(th[lc.obs == o][0], c='0.85', lw=.6, zorder=0)
    yl = np.nanpercentile(r, [.5, 99.5]); pad = .3 * (yl[1] - yl[0])
    a.set(ylim=(yl[0] - pad, yl[1] + pad), ylabel='flux / median', xlim=(th[0] - .2, th[-1] + .2))
    a.set_title(f'light curve (grey: {EXPOSURE_S:.0f} s exposures; red: mean per visit of {bin_n})', fontsize=9)

    # --- per dither pointing
    a = fig.add_subplot(gs[1, 1])
    raw = lc.F[i] / lc.med[i]
    P = np.unique(lc.pos); O = np.unique(lc.obs)
    M = np.array([[np.nanmedian(raw[(lc.pos == p) & (lc.obs == o)]) for p in P] for o in O])
    for k, o in enumerate(O):
        a.plot(np.arange(len(P)) + (k - 4.5) * .03, M[k], '.-', lw=.5, ms=4, color=plt.cm.viridis(k / len(O)))
    a.set(xticks=range(len(P)), xticklabels=P, ylabel='flux / median', xlabel='dither position (visit)')
    a.set_title('before the dither correction: one line per observation (parallel lines = detector, '
                'spread between lines = time)', fontsize=9)

    # --- neighbours
    a = fig.add_subplot(gs[2, 1])
    a.plot(th, r, '.', ms=1.5, c='k', label=f'#{i}')
    sp = 6 * np.nanmedian(np.r_[lc.sig[i], lc.sig[jn[:n_neighbours]]]) if len(jn) else 0.05
    for k, (jj, d) in enumerate(zip(jn[:n_neighbours], dist[:n_neighbours])):
        a.plot(th, lc.R[jj] - (k + 1) * sp, '.', ms=1.5, c=NB_COLORS[k % 5], label=f'#{jj} ({d:.1f} px)')
    if event is not None and np.isfinite(event['t0_h']):
        a.axvspan(event['t0_h'] - event['dur_min'] / 120, event['t0_h'] + event['dur_min'] / 120, color='C1', alpha=.2)
    a.set(ylabel='flux / median (offset)', xlim=(th[0] - .2, th[-1] + .2),
          xlabel='hours since first exposure' if not periodic else None,
          ylim=(1 - (n_neighbours + .7) * sp, 1 + .8 * sp))
    a.legend(fontsize=7, ncol=4, loc='upper right'); a.set_title('nearest neighbours (< 4 px)', fontsize=9)

    if periodic:
        a = fig.add_subplot(gs[3, 1])
        P_h, t0 = event['bls_period_h'], event['bls_t0_h']
        ph = ((th - t0) / P_h + .5) % 1 - .5
        a.plot(ph * P_h, r, '.', ms=2, c='0.5')
        bins = np.linspace(-P_h / 2, P_h / 2, 41)
        idx = np.digitize(ph * P_h, bins)
        a.plot([(bins[k - 1] + bins[k]) / 2 for k in range(1, len(bins))],
               [np.nanmean(r[idx == k]) for k in range(1, len(bins))], 'o-', ms=3, c='C3')
        a.set(xlabel='hours from mid-event (folded)', ylabel='flux / median', ylim=(yl[0] - pad, yl[1] + pad))
        a.set_title(f'BLS P = {P_h:.3f} h, depth {100 * event["bls_depth"]:.2f} %, SNR {event["bls_snr"]:.1f}, '
                    f'odd/even {event["bls_odd_even"]:.1f}σ', fontsize=9)
    if save:
        fig.savefig(save, dpi=100, bbox_inches='tight')
    return fig
