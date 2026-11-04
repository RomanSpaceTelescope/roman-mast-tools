"""Re-extract A/B with alternative backgrounds; compare out-of-band pedestals and half-level edges.
usage: bgtest.py SCA[,SCA...] OUT.png"""
import sys, json, warnings, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import roman_grating_spec as gs, roman_psf_grating as g
RUN = 's3-nexus/01028/analysis/grating175_l2/f087_ring_scaang'; SPEC = RUN + '/spec'
J = pd.read_csv(RUN + '/wavecal_joint_v3/wavecal_joint_F087.csv')
read = gs._Reader(None, '/home/mrizzo/grating175/cache_l2')
rows, files, cfg, kr = gs.load_run(RUN, 'F087')
DROP = '0102814018001005001'
warnings.simplefilter('ignore')


def bg_side(v, d, r, smooth=15, bin_=8, bout=12):
    side = (np.abs(d) >= bin_) & (np.abs(d) <= bout)
    return g._running_nanmedian(np.nanmedian(v[:, side], axis=1), smooth)[:, None] + 0 * d[None]


def bg_line(v, d, r, smooth=15, bin_=6, bout=25, nsig=2.5, iters=4, order=1):
    """per radius: clipped polynomial in d over the side pixels, after a running median along r per d column."""
    side = (np.abs(d) >= bin_) & (np.abs(d) <= bout)
    vs = np.array([g._running_nanmedian(v[:, j], smooth) for j in np.flatnonzero(side)]).T   # (n_r, n_side)
    ds = d[side]
    out = np.full(v.shape, np.nan)
    for i in range(v.shape[0]):
        y = vs[i]; ok = np.isfinite(y)
        for _ in range(iters):
            if ok.sum() < order + 3:
                break
            c = np.polyfit(ds[ok], y[ok], order)
            res = y - np.polyval(c, ds)
            s = 1.4826 * np.nanmedian(np.abs(res[ok]))
            new = np.isfinite(y) & (np.abs(res) <= nsig * max(s, 1e-12))
            if (new == ok).all():
                break
            ok = new
        if ok.sum() >= order + 3:
            out[i] = np.polyval(c, d)
    return out


def fit_broad(v, d, r, P_on, on, smooth=15, sig_b=8.0, nsig=3.0, iters=4, bout=25):
    """per radius (after a running median along r per d column): v = a P + c G(sig_b) + b0 + b1 d over |d| <= bout,
    clipped; returns the background (c G + b0 + b1 d)."""
    vs = np.array([g._running_nanmedian(v[:, j], smooth) for j in range(v.shape[1])]).T
    Pf = np.zeros_like(d); Pf[on] = P_on
    G = np.exp(-0.5 * (d / sig_b) ** 2)
    X = np.c_[Pf, G, np.ones_like(d), d]
    out = np.full(v.shape, np.nan)
    for i in range(v.shape[0]):
        y = vs[i]; ok = np.isfinite(y)
        for _ in range(iters):
            if ok.sum() < 10:
                break
            c, *_ = np.linalg.lstsq(X[ok], y[ok], rcond=None)
            res = y - X @ c
            s = 1.4826 * np.nanmedian(np.abs(res[ok]))
            new = np.isfinite(y) & (np.abs(res) <= nsig * max(s, 1e-12))
            if (new == ok).all():
                break
            ok = new
        if ok.sum() >= 10:
            out[i] = X[:, 1:] @ c[1:]
    return out


def extract(images, stars, phi, c, r, P_on, bgf, width=5, bout=25):
    d = np.arange(-bout, bout + 1, dtype=float)
    on = np.abs(d) <= width
    F = []
    for (img, good), s in zip(images, stars):
        v = gs.sample_trace(img, good, s['y'], s['x'], phi, r, d, c)
        bg = bgf(v, d, r, P_on, on) if getattr(bgf, 'needs_P', False) else bgf(v, d, r)
        v = (v - bg) / s['halo']
        vv = v[:, on]; ok = np.isfinite(vv)
        num = (np.where(ok, vv, 0) * P_on).sum(1); den = (ok * P_on ** 2).sum(1); cov = (ok * P_on).sum(1)
        F.append(np.where(cov >= 0.6, num / np.where(den > 0, den, 1), np.nan))
    return np.array(F)


def _mk(sig):
    f = lambda v, d, r, P, on: fit_broad(v, d, r, P, on, sig_b=sig)
    f.needs_P = True
    return f
MODES = {'side 8-12 (current)': bg_side, 'P + G(6) + line': _mk(6.0)}


def edges_local(r, prof, k, out=(0.012, 0.035)):
    """Half-level edges with the level outside the band as the zero: half = (in-band median + outside level)/2,
    outside level = median of the smoothed profile 12-35 nm outside the nominal half-max edges, per side."""
    lo, hi, _ = g.band('F087')
    p = g._smooth(prof)
    ib = g.in_band(r, 'F087', k) & np.isfinite(p)
    plateau = np.median(p[ib])
    lam = r / k
    base = {-1: np.nanmedian(p[(lam > lo - out[1]) & (lam < lo - out[0])]),
            1: np.nanmedian(p[(lam > hi + out[0]) & (lam < hi + out[1])])}
    i0 = np.flatnonzero(ib)[np.nanargmax(p[ib])]
    res = []
    for step in (-1, 1):
        half = 0.5 * (plateau + base[step]); i = i0; hit = None
        while 0 <= i + step < r.size:
            j = i + step
            if np.isfinite(p[j]) and p[j] < half:
                hit = float(r[i] + (r[j] - r[i]) * (p[i] - half) / (p[i] - p[j])); break
            i = j
        res.append(hit)
    return res[0], res[1], base[-1], base[1]
scas = [int(x) for x in sys.argv[1].split(',')]
fig, axs = plt.subplots(len(scas), 2, figsize=(15, 3.6 * len(scas)), squeeze=False)
summ = []
for i, sca in enumerate(scas):
    fit = json.load(open(f'{SPEC}/grating_spec_F087_sca{sca:02d}_fit.json'))
    at = tuple(np.mean(np.array(fit['star_xy'], float), axis=0))
    stars = [s for s in gs.pick_stars(rows, files, sca, at, 8.0) if DROP not in s['label'] and s['label'] in fit['labels']]
    images = []
    for s in stars:
        data, dq = read(gs.sca_filename(s['label'], sca))
        good = (np.isfinite(data) & ((dq & cfg.get('bad_bits', g._bad_bits())) == 0)).astype(np.float32)
        images.append((np.where(good > 0, data, 0.0).astype(np.float32), good))
    jr = J[J.sca == sca].iloc[0]
    r = np.arange(200, 734, 1.0)
    for j, f in enumerate('AB'):
        kf = jr[f'k_{f}']; lam = r / kf
        for mi, (nm, bgf) in enumerate(MODES.items()):
            Fs = []
            for arm in (f + '1', f + '2'):
                a = fit['arms'][arm]
                P = np.array(a['template']); P = P / P.sum()
                Fs.append(extract(images, stars, a['angle'], [a['trace_slope'], a['trace_offset_px']], r, P, bgf))
            tr = np.vstack(Fs)
            inb = (lam > jr.lam_blue_um + 0.01) & (lam < jr.lam_red_um - 0.01)
            prof = np.nanmedian(tr / np.nanmedian(tr[:, inb], axis=1)[:, None], axis=0)
            b, rd = g.edges(r, prof, 'F087', kf)
            pb = np.nanmedian(prof[(lam > 0.70) & (lam < 0.745)]); pr = np.nanmedian(prof[(lam > 0.995) & (lam < 1.04)])
            bl, rl, b0, b1 = edges_local(r, prof, kf)
            summ.append(dict(sca=sca, feat=f, mode=nm, ped_blue=pb, ped_red=pr, lam_blue=b / kf, lam_red=rd / kf,
                             r_blue=b, r_red=rd, r_blue_loc=bl, r_red_loc=rl, lam_blue_loc=bl / kf, lam_red_loc=rl / kf))
            axs[i, j].plot(lam, prof, lw=1, label=f'{nm}: ped {pb:+.3f}/{pr:+.3f}, edges {b / kf:.4f}/{rd / kf:.4f}')
        axs[i, j].axhline(0, color='k', lw=.5); axs[i, j].set_xlim(0.70, 1.04); axs[i, j].set_ylim(-0.15, 1.5)
        axs[i, j].set_title(f'SCA {sca:02d} {f} (k {kf:.1f})', fontsize=9); axs[i, j].legend(fontsize=7, loc='upper right')
fig.tight_layout(); fig.savefig(sys.argv[2], dpi=75)
df = pd.DataFrame(summ); df.to_csv(sys.argv[2].replace('.png', '.csv'), index=False)
print(df.round(4).to_string())
# A-B edge differences on the joint scale per SCA and mode (nm), half-of-median vs local-baseline edges
for (sca, nm), gdf in df.groupby(['sca', 'mode']):
    A, B = gdf[gdf.feat == 'A'].iloc[0], gdf[gdf.feat == 'B'].iloc[0]
    q_old = (A.r_blue * B.r_blue + A.r_red * B.r_red) / (A.r_blue ** 2 + A.r_red ** 2)
    q_loc = (A.r_blue_loc * B.r_blue_loc + A.r_red_loc * B.r_red_loc) / (A.r_blue_loc ** 2 + A.r_red_loc ** 2)
    print(f"SCA{sca:02d} {nm:22s} A-B blue/red half-median {1e3*(A.lam_blue-B.lam_blue):+.1f}/{1e3*(A.lam_red-B.lam_red):+.1f} nm"
          f"  local {1e3*(A.lam_blue_loc-B.lam_blue_loc):+.1f}/{1e3*(A.lam_red_loc-B.lam_red_loc):+.1f} nm   q {q_old:.4f} -> {q_loc:.4f}")
