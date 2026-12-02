"""Per-pixel rate error vs accumulated charge, eps(Q), from star pixels in the consecutive differences.

  extract: python scripts/lolo34/diffs_pixels.py extract INVENTORY DIFFS_ROOT STARS_DIR SCA OUTDIR
  plot:    python scripts/lolo34/diffs_pixels.py plot OUTDIR STARS_DIR FIGDIR

extract (per SCA): star positions from STARS_DIR/sca_NN.npz (diffs_stars.py); for every exposure the 7x7 core of
each star in each difference, TOTAL rate (star + lamp + dark; no sky subtraction: a classical non-linearity
acts on the total charge in the pixel), cosmic rays clipped (pixel > median + 5 sigma_MAD over the diffs
-> median), SATURATED / DO_NOT_USE diffs -> NaN; plus t_mid of the resultants.
Accumulated charge at the middle of difference i:
   Q_i = d_0 * t_mid[0] + sum_{j<i} d_j (t_mid[j+1]-t_mid[j]) + d_i (t_mid[i+1]-t_mid[i]) / 2
(the first term = charge collected before resultant 0, at the rate of the first difference).

plot: rate_i = r_p * (1 + eps(Q_i)), r_p free per pixel, eps piecewise constant in log Q bins, solved by
alternating (r_p = mean(rate / (1+eps)); eps_bin = median(rate / r_p) - 1). Fitted separately for
  sky (annulus median of each star, from STARS_DIR), peak pixels, side (4) and corner (4) neighbours,
  per lamp level, per star-brightness group. eps is defined up to a constant per fit: each curve is
  shifted to match the sky curve in their overlap (or the lamp-off peak curve if there is none).
"""
import sys, os, glob, json
import numpy as np

H = 3
PEAK = [(0, 0)]
SIDE = [(0, 1), (0, -1), (1, 0), (-1, 0)]
CORN = [(1, 1), (1, -1), (-1, 1), (-1, -1)]
QB = np.logspace(1.5, 5, 29)          # 30 DN .. 1e5 DN


def accumulated(d, tm):
    """d (..., n) rates per difference, tm (n+1,) resultant times -> Q (..., n) at the middle of each diff."""
    dt = np.diff(tm)
    inc = d * dt
    cum = np.cumsum(inc, axis=-1) - inc
    return d[..., :1] * tm[0] + cum + 0.5 * inc


def extract(inv, root, sdir, sca, outdir):
    import csv, asdf
    rows = sorted([r for r in csv.DictReader(open(inv)) if int(r['sca']) == sca], key=lambda r: r['start'])
    pos = np.load(os.path.join(sdir, f'sca_{sca:02d}.npz'))['pos']
    C, TM, lab, cnt = [], [], [], []
    for r in rows:
        exp = os.path.basename(os.path.dirname(r['key']))
        fn = os.path.join(root, exp, os.path.basename(r['key']).replace('_cal.asdf', '_diffs.asdf'))
        with asdf.open(fn, lazy_load=False, memmap=False) as af:
            d, q, tm = np.asarray(af['diff']), np.asarray(af['dq']), np.asarray(af['t_mid'])
        b = 4
        c = np.stack([d[:, y + b - H:y + b + H + 1, x + b - H:x + b + H + 1] for x, y in pos]).astype(np.float64)
        cq = np.stack([q[:, y + b - H:y + b + H + 1, x + b - H:x + b + H + 1] for x, y in pos])
        del d, q
        med = np.median(c, axis=1, keepdims=True)
        sig = 1.4826 * np.median(np.abs(c - med), axis=1, keepdims=True)
        c = np.where(c > med + 5 * np.maximum(sig, 1e-3), np.broadcast_to(med, c.shape), c)
        c[(cq & 3) > 0] = np.nan
        C.append(np.moveaxis(c, 1, -1).astype(np.float32))       # (ns, 7, 7, 15)
        TM.append(tm); lab.append(f"{r['lamp']}_{r['counts']}_e{r['exposure']}"); cnt.append(int(r['counts']))
        print(f'SCA {sca} {lab[-1]}: {len(pos)} stars', flush=True)
    os.makedirs(outdir, exist_ok=True)
    np.savez(os.path.join(outdir, f'pix_{sca:02d}.npz'), cut=np.stack(C), t_mid=np.stack(TM),
             labels=np.array(lab), counts=np.array(cnt), pos=pos)


def fit_eps(rate, Q, nit=12, min_n=200):
    """rate, Q: (npix, n) -> eps per QB bin (NaN where < min_n points), n points per bin."""
    ok = np.isfinite(rate) & np.isfinite(Q) & (Q > 0)
    keep = ok.sum(1) >= 4
    rate, Q, ok = rate[keep], Q[keep], ok[keep]
    ib = np.clip(np.digitize(Q, QB) - 1, 0, len(QB) - 2)
    eps = np.zeros(len(QB) - 1)
    nb = np.bincount(ib[ok], minlength=len(QB) - 1)
    for _ in range(nit):
        corr = 1 + eps[ib]
        rp = np.nanmean(np.where(ok, rate / corr, np.nan), 1)
        x = rate / rp[:, None]
        new = np.full(len(QB) - 1, np.nan)
        for k in np.nonzero(nb >= min_n)[0]:
            new[k] = np.median(x[ok & (ib == k)]) - 1
        new -= np.nanmean(new)
        eps = np.nan_to_num(new)
    out = np.where(nb >= min_n, eps, np.nan)
    return out, nb


def align(e, ref):
    m = np.isfinite(e) & np.isfinite(ref)
    return e - np.mean(e[m] - ref[m]) if m.sum() >= 2 else e


def plot(outdir, sdir, figdir):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    os.makedirs(figdir, exist_ok=True)
    P = [dict(np.load(f)) for f in sorted(glob.glob(os.path.join(outdir, 'pix_*.npz')))]
    S = [dict(np.load(os.path.join(sdir, f'sca_{int(os.path.basename(f)[4:6]):02d}.npz')))
         for f in sorted(glob.glob(os.path.join(outdir, 'pix_*.npz')))]
    counts = P[0]['counts']
    levels = list(dict.fromkeys(counts.tolist()))
    qc = np.sqrt(QB[1:] * QB[:-1])

    def gather(kind, lvl, rsel=None):
        R, Qs = [], []
        for p, s in zip(P, S):
            for k in np.nonzero(counts == lvl)[0]:
                tm = p['t_mid'][k]
                if kind == 'sky':
                    d = s['sky'][k].astype(float)
                else:
                    offs = {'peak': PEAK, 'side': SIDE, 'corner': CORN}[kind]
                    d = np.concatenate([p['cut'][k][:, H + dy, H + dx] for dy, dx in offs]).astype(float)
                    if rsel is not None:
                        pk = p['cut'][k][:, H, H]
                        pr = np.nanmedian(pk, 1)
                        m = np.tile((pr > rsel[0]) & (pr <= rsel[1]), len(offs))
                        d = d[m]
                R.append(d); Qs.append(accumulated(d, tm))
        return np.concatenate(R), np.concatenate(Qs)

    res = {}
    sky = {}
    for lvl in levels:
        if lvl == 0:
            continue
        r, q = gather('sky', lvl)
        sky[lvl], _ = fit_eps(r, q)
    # one sky reference curve from all lamp-on levels together
    rr, qq = zip(*[gather('sky', l) for l in levels if l])
    sky_all, _ = fit_eps(np.concatenate(rr), np.concatenate(qq))
    res['sky_all'] = sky_all

    fig, axs = plt.subplots(1, 3, figsize=(20, 5.5), sharey=True)
    # (a) peak / side / corner, all levels together vs sky
    ax = axs[0]
    ax.plot(qc, 100 * sky_all, 'k-', lw=3, alpha=.5, label='lamp-only pixels (annulus), LED 300-1200')
    for kind, c in (('peak', 'C3'), ('side', 'C0'), ('corner', 'C2')):
        rr, qq = zip(*[gather(kind, l) for l in levels])
        e, n = fit_eps(np.concatenate(rr), np.concatenate(qq))
        e = align(e, sky_all); res[f'{kind}_all'] = e
        ax.plot(qc, 100 * e, 'o-', ms=3, color=c, label=f'star {kind} pixels, all exposures')
    ax.set_title('(a) star pixels vs lamp-only pixels\n(all lamp levels and exposures together)')
    # (b) peak pixels per lamp level
    ax = axs[1]
    ax.plot(qc, 100 * sky_all, 'k-', lw=3, alpha=.5, label='lamp-only pixels')
    for j, lvl in enumerate(levels):
        r, q = gather('peak', lvl)
        e, _ = fit_eps(r, q)
        e = align(e, sky_all if lvl else res['peak_all']); res[f'peak_{lvl}'] = e
        ax.plot(qc, 100 * e, 'o-', ms=3, color=f'C{j}', label=f'peak pixels, {"lamp off" if lvl == 0 else f"LED {lvl}"}')
    ax.set_title('(b) peak pixels, one curve per lamp level\n(same eps(Q) = classical non-linearity)')
    # (c) peak pixels per peak-rate group (lamp off + all levels)
    ax = axs[2]
    ax.plot(qc, 100 * sky_all, 'k-', lw=3, alpha=.5, label='lamp-only pixels')
    for j, rs in enumerate([(5, 20), (20, 60), (60, 200), (200, 2000)]):
        rr, qq = zip(*[gather('peak', l, rs) for l in levels])
        e, _ = fit_eps(np.concatenate(rr), np.concatenate(qq))
        e = align(e, res['peak_all']); res[f'peak_rate_{rs[0]}_{rs[1]}'] = e
        ax.plot(qc, 100 * e, 'o-', ms=3, color=plt.get_cmap('plasma')(j / 4), label=f'peak rate {rs[0]}-{rs[1]} DN/s')
    ax.set_title('(c) peak pixels by their rate\n(same eps(Q) at every rate = depends on charge, not rate)')
    for ax in axs:
        ax.set_xscale('log'); ax.grid(alpha=.3); ax.axhline(0, color='k', lw=.4); ax.legend(fontsize=7)
        ax.set_xlabel('charge already in the pixel Q (DN)')
    axs[0].set_ylabel('rate error eps(Q) (%)')
    fig.suptitle('Pass 27 F106, 18 SCAs: rate in each difference vs accumulated charge (linearity-corrected ramp)')
    fig.tight_layout(); fig.savefig(os.path.join(figdir, 'P1_eps_vs_Q.png'), dpi=105); plt.close(fig)
    json.dump({'Q_centres': qc.round(1).tolist(), **{k: np.round(100 * v, 3).tolist() for k, v in res.items()}},
              open(os.path.join(figdir, 'eps_summary.json'), 'w'), indent=1)
    for k, v in res.items():
        print(f'{k:22s}', ' '.join('   .  ' if not np.isfinite(x) else f'{100 * x:+6.2f}' for x in v))
    print('Q centres', qc.round(0).astype(int).tolist())


if __name__ == '__main__':
    if sys.argv[1] == 'extract':
        extract(sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5]), sys.argv[6])
    else:
        plot(sys.argv[2], sys.argv[3], sys.argv[4])
