"""Star aperture photometry in every consecutive difference of the pass 27 ramps.

  extract: python scripts/lolo34/diffs_stars.py extract INVENTORY DIFFS_ROOT SCA OUTDIR
  plot:    python scripts/lolo34/diffs_stars.py plot OUTDIR FIGDIR

INVENTORY = roman-lolo's lolo_files.csv (columns key, exposure, sca, counts, start, lamp); the
key is the L2 path, mapped to DIFFS_ROOT/<exp folder>/<name>_diffs.asdf.

extract, per SCA:
  1. isolated stars from lamp-off exposure 1's L2 (data): local maxima, brightest within 12 px,
     no other peak > 5 % of it within 12 px, no bad DQ in the 7x7 core, 15 px from the edge;
     F_l2 = 3 px radius aperture sum (DN/s, flat-fielded).
  2. for every exposure (LED 1200 = every 2nd read, 6.3 s diffs, 98 s; the others every 3rd, 9.5 s, 145 s) (2 off + 2 per LED level): 25x25 cutouts of each of the 15 differences;
     cosmic rays: per pixel, values > median + 5 sigma_MAD (over the 15 diffs) -> median;
     sky_i = median of the 8-12 px annulus of difference i (takes out the lamp, the dark and the per-read
     offset seen in the faint pixels); A_i = sum(r <= 3 px) - npix * sky_i (DN/s, no flat).
     A difference with SATURATED / DO_NOT_USE in the aperture -> NaN (earlier differences are kept).
  -> OUTDIR/sca_NN.npz
plot: money plots in FIGDIR + summary.json.
"""
import sys, os, json, glob
import numpy as np

H = 12                       # cutout half size (25x25)
R_AP, R_IN, R_OUT = 3.0, 8.0, 12.0
yy, xx = np.mgrid[-H:H + 1, -H:H + 1]
rr = np.hypot(xx, yy)
AP, ANN = rr <= R_AP, (rr >= R_IN) & (rr <= R_OUT)
OK_BITS = 4 | 128            # JUMP_DET, OUTLIER: allowed in the L2 (we clip CRs ourselves)


def diffs_path(key, root):
    exp = os.path.basename(os.path.dirname(key))
    return os.path.join(root, exp, os.path.basename(key).replace('_cal.asdf', '_diffs.asdf'))


def find_stars(data, dq):
    from scipy import ndimage
    from scipy.spatial import cKDTree
    d = np.nan_to_num(data, nan=0.0)
    sm = ndimage.uniform_filter(d, 3)
    bkg = np.median(d)
    mad = 1.4826 * np.median(np.abs(d - bkg))
    pk = (sm == ndimage.maximum_filter(sm, 2 * H + 1)) & (sm > bkg + 5 * mad)
    y, x = np.nonzero(pk)
    # every local max (3x3) above 3 sigma, for the neighbour test
    allpk = (sm == ndimage.maximum_filter(sm, 3)) & (sm > bkg + 3 * mad)
    ay, ax = np.nonzero(allpk)
    tree = cKDTree(np.c_[ax, ay])
    ny, nx = d.shape
    keep = []
    for xi, yi in zip(x, y):
        if not (15 <= xi < nx - 15 and 15 <= yi < ny - 15):
            continue
        idx = tree.query_ball_point([xi, yi], 12)
        nb = [j for j in idx if (ax[j], ay[j]) != (xi, yi)]
        if nb and sm[ay[nb], ax[nb]].max() - bkg > 0.05 * (sm[yi, xi] - bkg):
            continue
        if (dq[yi - 3:yi + 4, xi - 3:xi + 4] & np.uint32(~OK_BITS & 0xFFFFFFFF)).any():
            continue
        keep.append((xi, yi))
    keep = np.array(keep, int).reshape(-1, 2)
    F = np.array([d[yi - H:yi + H + 1, xi - H:xi + H + 1][AP].sum()
                  - AP.sum() * np.median(d[yi - H:yi + H + 1, xi - H:xi + H + 1][ANN])
                  for xi, yi in keep])
    return keep, F


def cutouts(arr, pos, b):
    """arr (n, Y, X) -> (nstar, n, 25, 25), positions in L2 pixels, b = border offset."""
    return np.stack([arr[:, y + b - H:y + b + H + 1, x + b - H:x + b + H + 1] for x, y in pos])


def extract(inv, root, sca, outdir):
    import csv, asdf
    import roman_datamodels as rdm
    rows = [r for r in csv.DictReader(open(inv)) if int(r['sca']) == sca]
    rows.sort(key=lambda r: r['start'])
    off1 = [r for r in rows if r['lamp'] == 'off'][0]
    with rdm.open(off1['key']) as m:
        data, dq = np.asarray(m.data, float), np.asarray(m.dq)
    pos, F = find_stars(data, dq)
    good = F > 5
    pos, F = pos[good], F[good]
    print(f'SCA {sca}: {len(pos)} isolated stars', flush=True)
    A, SKY, NCR, labels, T = [], [], [], [], []
    for r in rows:
        fn = diffs_path(r['key'], root)
        with asdf.open(fn, lazy_load=False, memmap=False) as af:
            d, q = np.asarray(af['diff']), np.asarray(af['dq'])
            T.append(np.asarray(af['t_diff']))
        b = (d.shape[1] - data.shape[0]) // 2
        c = cutouts(d, pos, b).astype(np.float64)          # (ns, 15, 25, 25)
        cq = cutouts(q, pos, b)
        del d, q
        med = np.median(c, axis=1, keepdims=True)
        sig = 1.4826 * np.median(np.abs(c - med), axis=1, keepdims=True)
        cr = c > med + 5 * np.maximum(sig, 1e-3)
        ncr = cr.sum(axis=(1, 2, 3))
        c = np.where(cr, np.broadcast_to(med, c.shape), c)
        sky = np.median(c[:, :, ANN], axis=2)                # (ns, 15)
        a = c[:, :, AP].sum(2) - AP.sum() * sky
        bad = (cq[:, :, AP] & 3).any(axis=2)                 # (ns, 15): per difference
        a[bad] = np.nan
        A.append(a.astype(np.float32)); SKY.append(sky.astype(np.float32)); NCR.append(ncr)
        labels.append(f"{r['lamp']}_{r['counts']}_e{r['exposure']}")
        print(f'  {labels[-1]}: {bad.any(1).sum()} stars with saturated diffs ({bad.sum()} diffs), median sky {np.median(sky):.2f} DN/s', flush=True)
    os.makedirs(outdir, exist_ok=True)
    np.savez(os.path.join(outdir, f'sca_{sca:02d}.npz'), pos=pos, F=F, A=np.stack(A), sky=np.stack(SKY),
             ncr=np.stack(NCR), labels=np.array(labels), t_diff=np.stack(T),
             counts=np.array([int(r['counts']) for r in rows]),
             exposure=np.array([int(r['exposure']) for r in rows]), start=np.array([r['start'] for r in rows]))


# ---------------------------------------------------------------- plots
FBINS = [10, 30, 100, 300, 1000, 3000, 30000]


def load(outdir):
    Z = [dict(np.load(f)) for f in sorted(glob.glob(os.path.join(outdir, 'sca_*.npz')))]
    z0 = Z[0]
    counts, t = z0['counts'], z0['t_diff']
    F = np.concatenate([z['F'] for z in Z])
    A = np.concatenate([z['A'] for z in Z], axis=1)          # (nexp, nstar, 15)
    sca = np.concatenate([np.full(len(z['F']), i + 1) for i, z in enumerate(Z)])
    return dict(F=F, A=A, sca=sca, counts=counts, t=t, labels=z0['labels'],
                exposure=z0['exposure'], start=z0['start'], nsca=len(Z))


def off_at(off, t_off, t):
    """lamp-off rate per star interpolated to times t (NaN if a bracketing difference is NaN)."""
    out = np.full((off.shape[0], len(t)), np.nan)
    for k, tk in enumerate(t):
        j = int(np.clip(np.searchsorted(t_off, tk) - 1, 0, len(t_off) - 2))
        w = (tk - t_off[j]) / (t_off[j + 1] - t_off[j])
        out[:, k] = (1 - w) * off[:, j] + w * off[:, j + 1]
    return out


def ratio_sum(on, off, sel):
    """sum(on)/sum(off) over stars in sel that are finite in both (per column)."""
    ok = sel[:, None] & np.isfinite(on) & np.isfinite(off)
    return np.where(ok, on, 0).sum(0) / np.where(ok, off, 0).sum(0), ok.sum(0)


def plot(outdir, figdir):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    os.makedirs(figdir, exist_ok=True)
    D = load(outdir)
    F, A, counts, T = D['F'], D['A'], D['counts'], D['t']
    levels = [c for c in dict.fromkeys(counts)]                      # time order: 0, 60, 600, 300, 1200
    lev = {c: np.nanmean(A[counts == c], axis=0) for c in levels}    # mean of the 2 exposures (nstar, 15)
    tl = {c: T[np.nonzero(counts == c)[0][0]] for c in levels}
    off, t_off = lev[0], tl[0]
    on_levels = [c for c in levels if c]
    offi = {c: off_at(off, t_off, tl[c]) for c in on_levels}
    cmap = plt.get_cmap('viridis')
    summary = {'n_stars': int(len(F)), 'n_sca': D['nsca'], 'levels': [int(c) for c in levels],
               't_diff': {int(c): tl[c].round(2).tolist() for c in levels}}

    # --- D1: rate per difference / ramp mean (stars unsaturated over the whole ramp)
    fig, axs = plt.subplots(1, len(levels), figsize=(4 * len(levels), 4), sharey=True)
    prof = {}
    for ax, c in zip(axs, levels):
        a = lev[c]
        for k, (lo, hi) in enumerate(zip(FBINS[:-1], FBINS[1:])):
            s = (F > lo) & (F <= hi) & np.isfinite(a).all(1)
            if s.sum() < 20:
                continue
            tot = a[s].sum(0)
            p = tot / tot.mean()
            prof[f'{int(c)}_{lo}'] = p.round(4).tolist()
            ax.plot(tl[c], p, 'o-', ms=3, color=cmap(k / (len(FBINS) - 2)), label=f'{lo}-{hi} ({s.sum()})')
        ax.set_title(f'LED counts {c}' if c else 'lamp off')
        ax.set_xlabel('time of difference (s)'); ax.grid(alpha=.3)
    axs[0].set_ylabel('summed star rate / its ramp mean'); axs[-1].legend(fontsize=7, title='F (DN/s)')
    fig.suptitle('Pass 27 F106, all SCAs: star aperture rate in each difference (sky = 8-12 px annulus)')
    fig.tight_layout(); fig.savefig(os.path.join(figdir, 'D1_rate_vs_time.png'), dpi=110); plt.close(fig)

    # --- D2: on/off vs F in time windows of the ramp (same times in on and off)
    wins = [(0, 47), (47, 95), (95, 146)]
    fc = np.sqrt(np.array(FBINS[:-1]) * np.array(FBINS[1:]))
    fig, axs = plt.subplots(1, len(on_levels), figsize=(4.2 * len(on_levels), 4), sharey=True)
    tab = {}
    for ax, c in zip(axs, on_levels):
        for j, (t0, t1) in enumerate(wins):
            m = (tl[c] >= t0) & (tl[c] < t1)
            if not m.any():
                continue
            on_w, off_w = lev[c][:, m], offi[c][:, m]
            ok = np.isfinite(on_w).all(1) & np.isfinite(off_w).all(1)
            y = []
            for lo, hi in zip(FBINS[:-1], FBINS[1:]):
                s = ok & (F > lo) & (F <= hi)
                y.append(on_w[s].sum() / off_w[s].sum() - 1 if s.sum() >= 20 else np.nan)
            y = np.array(y); y = y - y[0]
            tab[f'{int(c)}_{t0}-{t1}s'] = (100 * y).round(3).tolist()
            ax.plot(fc, 100 * y, 'o-', color=['C0', 'C1', 'C3'][j], label=f'{t0}-{min(t1, 145)} s')
        ax.set_xscale('log'); ax.axhline(0, color='k', lw=.5); ax.grid(alpha=.3)
        ax.set_title(f'LED counts {c}'); ax.set_xlabel('lamp-off star flux F (DN/s)')
    axs[0].set_ylabel('star rate on / off - 1 (%), faintest bin = 0'); axs[0].legend(fontsize=8)
    fig.suptitle('Star response with the lamp on, in three time windows of the ramp '
                 '(stars unsaturated in the window)')
    fig.tight_layout(); fig.savefig(os.path.join(figdir, 'D2_onoff_vs_flux_by_window.png'), dpi=110)
    plt.close(fig)
    summary['onoff_pct_faintest0'] = {'F_centres': fc.round(1).tolist(), **tab}

    # --- D3: per difference, on/off of bright (100-3000) minus faint (10-100) stars vs time
    fig, ax = plt.subplots(figsize=(7.5, 4.8))
    br, fa = (F > 100) & (F <= 3000), (F > 10) & (F <= 100)
    rng = np.random.default_rng(1)
    trend = {}
    for c in on_levels:
        rb, nb = ratio_sum(lev[c], offi[c], br)
        rf, nf = ratio_sum(lev[c], offi[c], fa)
        y = 100 * (rb - rf)
        ib, ifa = np.nonzero(br)[0], np.nonzero(fa)[0]
        bs = []
        for _ in range(200):
            b1, f1 = rng.choice(ib, len(ib)), rng.choice(ifa, len(ifa))
            sb = np.zeros(len(F), bool); sf = np.zeros(len(F), bool)
            bs.append(100 * (ratio_sum(lev[c][b1], offi[c][b1], np.ones(len(b1), bool))[0]
                             - ratio_sum(lev[c][f1], offi[c][f1], np.ones(len(f1), bool))[0]))
        e = np.std(bs, 0)
        sl = np.polyfit(tl[c], y, 1, w=1 / e)
        trend[int(c)] = {'pct': y.round(3).tolist(), 'err': e.round(3).tolist(), 'n_bright': nb.tolist(),
                         'slope_pct_per_100s': round(100 * sl[0], 3), 'mean_pct': round(float(np.mean(y)), 3)}
        ax.errorbar(tl[c], y, e, fmt='o-', ms=3, capsize=2,
                    label=f'LED {c}: mean {np.mean(y):+.2f} %, slope {100 * sl[0]:+.2f} %/100 s')
    ax.axhline(0, color='k', lw=.5); ax.grid(alpha=.3); ax.legend(fontsize=8)
    ax.set(xlabel='time in the ramp (s)', ylabel='on/off (F 100-3000) - on/off (F 10-100)  (%)',
           title='Bright-vs-faint star response, lamp on vs off, per difference\n'
                 'flat in time = count-rate effect; growing = accumulated-charge effect')
    fig.tight_layout(); fig.savefig(os.path.join(figdir, 'D3_bright_minus_faint_vs_time.png'), dpi=110)
    plt.close(fig)
    summary['bright_minus_faint'] = trend
    summary['profiles'] = prof
    json.dump(summary, open(os.path.join(figdir, 'summary.json'), 'w'), indent=1)
    print(json.dumps({k: summary[k] for k in ('n_stars', 'levels', 'bright_minus_faint')}, indent=1))


if __name__ == '__main__':
    if sys.argv[1] == 'extract':
        extract(sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5])
    else:
        plot(sys.argv[2], sys.argv[3])
