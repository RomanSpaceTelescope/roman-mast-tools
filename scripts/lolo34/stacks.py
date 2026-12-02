"""Stacked lamp-on − lamp-off residual PSFs for program 1024 pass 34, with
four ways of handling star centring (one (SCA, pointing) unit per call).

    python scripts/lolo34/stacks.py --inventory lolo34/lolo_files.csv \
        --out OUT --task N        # N in 0..53 = (pointing-1)*18 + (sca-1)

Per unit:
 1. ePSF: a 4x oversampled empirical PSF built from the isolated stars of
    each lamp-off exposure (O1, O2), with centroids refined by fitting that
    ePSF (3 Anderson-King-style iterations).
 2. For every lamp-on exposure e (and two lamp-off nulls), with stars
    selected and centred on one lamp-off exposure (t) and the OTHER lamp-off
    exposure (o) subtracted, so template/centroid noise is independent of R:
        R/F = (N_e - O_o - local annulus median) / F_t
 3. Shift per star from a linear fit of R/F on [E, dE/dx, dE/dy, 1] (E = the
    ePSF at that star's sub-pixel position, exact derivatives from the
    oversampled ePSF), core 7x7, weighted.
 4. Stacks (median over stars, per flux tercile), four versions:
      peak   : R/F as is, stars on their integer peak pixel (current tool)
      global : R/F - [E(u - d_g) - E(u)], d_g = ONE shift per exposure
               (median of the bright stars' shifts)
      star   : R/F - [E(u - d_i) - E(u)], d_i = each star's own shift
      over   : the 'global' samples binned at 4x on (pixel - centroid):
               the oversampled residual PSF
Nulls: 'off2-off1' (R = O2 - O1, template/centroids from on60 exp 1, which
is independent of both) and 'off9' (the last lamp-off, pointing 1 only).
"""
import argparse, os, sys, time
import numpy as np
from scipy import ndimage

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import roman_lolo_fit as L

R = 10            # stamp half size
OS = 4            # ePSF oversampling
EH = 9            # ePSF half size (px)
CORE = 3          # fit / metrics half size (7x7)
AP = 3.0
SET = '0102406034001002001_f106_p{}'
OFF9 = '0102406034001009001'

oy, ox = np.mgrid[-R:R + 1, -R:R + 1].astype(float)
rr = np.hypot(oy, ox)
IN_AP = rr <= AP
ANN = (rr >= R - 2) & (rr <= R)
CS = np.s_[:, R - CORE:R + CORE + 1, R - CORE:R + CORE + 1]


def stamps(img, y, x):
    return img[y[:, None, None] + oy.astype(int)[None], x[:, None, None] + ox.astype(int)[None]].astype(np.float64)


class EPSF:
    """Oversampled ePSF E(u, v) (per unit 3-px aperture flux), u, v in px."""

    def __init__(self, grid):
        self.g = ndimage.gaussian_filter(grid, 0.6)       # light smoothing of the 4x grid
        self.gy, self.gx = np.gradient(self.g, 1.0 / OS)

    def _ev(self, arr, u, v):
        c = np.array([(v + EH) * OS, (u + EH) * OS])
        return ndimage.map_coordinates(arr, c.reshape(2, -1), order=3, mode='constant').reshape(u.shape)

    def __call__(self, u, v):
        return self._ev(self.g, u, v)

    def grad(self, u, v):
        return self._ev(self.gx, u, v), self._ev(self.gy, u, v)


def build_epsf(T, x0, y0):
    """Median of T/F samples on the 4x grid at (pixel - centroid)."""
    n = 2 * EH * OS + 1
    u = (ox[None] - x0[:, None, None]).ravel()
    v = (oy[None] - y0[:, None, None]).ravel()
    val = T.ravel()
    iu = np.round((u + EH) * OS).astype(int)
    iv = np.round((v + EH) * OS).astype(int)
    ok = (iu >= 0) & (iu < n) & (iv >= 0) & (iv < n) & np.isfinite(val)
    key = iv[ok] * n + iu[ok]
    val = val[ok]
    o = np.argsort(key, kind='stable')
    key, val = key[o], val[o]
    grid = np.zeros(n * n)
    b = np.r_[0, np.nonzero(np.diff(key))[0] + 1, len(key)]
    for i in range(len(b) - 1):
        grid[key[b[i]]] = np.median(val[b[i]:b[i + 1]])
    return EPSF(grid.reshape(n, n))


def fit_centroids(E, T, sig, x0, y0, n_iter=3):
    """Gauss-Newton fit of A E(pix - x0) + c to each stamp's 7x7 core."""
    w = 1 / sig[CS].reshape(len(T), -1) ** 2
    d = T[CS].reshape(len(T), -1)
    w = np.where(np.isfinite(d) & np.isfinite(w), w, 0); d = np.nan_to_num(d)
    A = np.ones(len(T))
    for _ in range(n_iter):
        u = ox[None] - x0[:, None, None]; v = oy[None] - y0[:, None, None]
        e = E(u, v)[CS].reshape(len(T), -1)
        gx, gy = E.grad(u, v)
        gx = gx[CS].reshape(len(T), -1); gy = gy[CS].reshape(len(T), -1)
        M = np.stack([e, -A[:, None] * gx, -A[:, None] * gy, np.ones_like(e)], -1)
        r = d - A[:, None] * e
        AtA = np.einsum('npi,np,npj->nij', M, w, M) + 1e-9 * np.eye(4)
        Atb = np.einsum('npi,np,np->ni', M, w, r)
        s = np.linalg.solve(AtA, Atb[..., None])[..., 0]
        A = A + s[:, 0]
        x0 = x0 + np.clip(s[:, 1], -0.3, 0.3); y0 = y0 + np.clip(s[:, 2], -0.3, 0.3)
    return x0, y0, A


def template(img, err, bad, sky, ys=None, xs=None, ped_local=False):
    """Stars (or given positions) on one image: stamps, F, initial centroids."""
    if ys is None:
        ys, xs = L.find_stars(img, err, bad, sky, r=AP, nsig=10.0, isolation=2 * R + 1)
        m = (ys > R + 2) & (ys < img.shape[0] - R - 3) & (xs > R + 2) & (xs < img.shape[1] - R - 3)
        ys, xs = ys[m], xs[m]
    T = stamps(img, ys, xs)
    T = T - (np.nanmedian(T[:, ANN], 1)[:, None, None] if ped_local else sky)
    sg = np.sqrt(stamps(err, ys, xs) ** 2)
    F = np.nansum(T[:, IN_AP], 1)
    Fe = np.sqrt(np.nansum(sg[:, IN_AP] ** 2, 1))
    badc = stamps(bad.astype(np.float32), ys, xs)[CS].reshape(len(ys), -1).any(1)
    with np.errstate(invalid='ignore', divide='ignore'):
        keep = (F > 0) & (F / Fe >= 20) & (T[:, R, R] / F < 0.6) & ~badc
    T, sg, F, ys, xs = T[keep], sg[keep], F[keep], ys[keep], xs[keep]
    w = np.clip(T[:, R - 1:R + 2, R - 1:R + 2], 0, None)
    x0 = (w * ox[R - 1:R + 2, R - 1:R + 2]).sum((1, 2)) / w.sum((1, 2))
    y0 = (w * oy[R - 1:R + 2, R - 1:R + 2]).sum((1, 2)) / w.sum((1, 2))
    return dict(y=ys, x=xs, T=T, sig=sg, F=F, x0=x0, y0=y0)


def shift_fit(E, Rn, sn, x0, y0):
    """Per-star weighted LS of R/F on [E, -dE/dx, -dE/dy, 1] over the core:
    returns a (flux change), dx, dy (px; star moved by +d), their errors."""
    n = len(Rn)
    u = ox[None] - x0[:, None, None]; v = oy[None] - y0[:, None, None]
    e = E(u, v); gx, gy = E.grad(u, v)
    M = np.stack([e[CS].reshape(n, -1), -gx[CS].reshape(n, -1), -gy[CS].reshape(n, -1),
                  np.ones((n, (2 * CORE + 1) ** 2))], -1)
    d = Rn[CS].reshape(n, -1)
    w = 1 / sn[CS].reshape(n, -1) ** 2
    ok = np.isfinite(d) & np.isfinite(w)
    w = np.where(ok, w, 0); d = np.where(ok, d, 0)
    AtA = np.einsum('npi,np,npj->nij', M, w, M) + 1e-12 * np.eye(4)
    cov = np.linalg.inv(AtA)
    s = np.einsum('nij,nj->ni', cov, np.einsum('npi,np,np->ni', M, w, d))
    res = d - np.einsum('npi,ni->np', M, s)
    chi2 = (res ** 2 * w).sum(1) / np.maximum(ok.sum(1) - 4, 1)
    err = np.sqrt(np.einsum('nii->ni', cov))
    return dict(a=s[:, 0], dx=s[:, 1], dy=s[:, 2], ex=err[:, 1], ey=err[:, 2], chi2=chi2)


def shift_model(E, x0, y0, dx, dy):
    u = ox[None] - x0[:, None, None]; v = oy[None] - y0[:, None, None]
    return E(u - dx[:, None, None], v - dy[:, None, None]) - E(u, v)


def over_stack(S, x0, y0, half=4, os_=OS):
    n = 2 * half * os_ + 1
    sl = np.s_[:, R - half - 1:R + half + 2, R - half - 1:R + half + 2]
    u = (ox[sl[1:]][None] - x0[:, None, None]).ravel()
    v = (oy[sl[1:]][None] - y0[:, None, None]).ravel()
    val = S[sl].ravel()
    iu = np.round((u + half) * os_).astype(int); iv = np.round((v + half) * os_).astype(int)
    ok = (iu >= 0) & (iu < n) & (iv >= 0) & (iv < n) & np.isfinite(val)
    key = iv[ok] * n + iu[ok]; val = val[ok]
    o = np.argsort(key, kind='stable'); key, val = key[o], val[o]
    g = np.full(n * n, np.nan); cnt = np.zeros(n * n)
    b = np.r_[0, np.nonzero(np.diff(key))[0] + 1, len(key)]
    for i in range(len(b) - 1):
        g[key[b[i]]] = np.median(val[b[i]:b[i + 1]]); cnt[key[b[i]]] = b[i + 1] - b[i]
    return g.reshape(n, n), cnt.reshape(n, n)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--inventory', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--run-dir', default='',
                    help='roman-lolo run whose k*P is subtracted (from its delta_minus_pedestal FITS); '
                         'no local annulus then. Default: local annulus only.')
    ap.add_argument('--task', type=int, default=int(os.environ.get('SLURM_ARRAY_TASK_ID', 0)))
    a = ap.parse_args()
    p, sca = a.task // 18 + 1, a.task % 18 + 1
    t0 = time.time()
    infos = L.read_inventory(a.inventory)
    sets = {s.label: s for s in L.find_sets(infos)}
    ls = sets[SET.format(p)]
    offs = ls.exposures(ls.off_visit, sca)
    rd = lambda f: L.read_arrays(f, None, 'data')
    O = [rd(f) for f in offs]
    bad0 = L.bad_mask(O[0][2], O[1][2]) | ~np.isfinite(O[0][0]) | ~np.isfinite(O[1][0])
    sky = [float(np.nanmedian(o[0][~bad0])) for o in O]
    exps = []
    for v in ls.on_visits:
        fl = ls.exposures(v, sca)
        if len(fl) < 2:
            continue                     # 15000-count single exposure: skip
        exps += [(f'{f.counts}:{i + 1}', f.counts, f) for i, f in enumerate(fl)]
    late = [f for f in infos if f.visit_id == OFF9 and f.sca == sca and f.pointing == ls.files[0].pointing]
    exps += [('off9', 0, f) for f in late]

    # templates + ePSF on each lamp-off exposure
    tpl = []
    for t in (0, 1):
        d = template(O[t][0], O[t][1], bad0, sky[t])
        E = build_epsf(d['T'] / d['F'][:, None, None], d['x0'], d['y0'])
        for _ in range(3):
            d['x0'], d['y0'], d['A'] = fit_centroids(E, d['T'] / d['F'][:, None, None],
                                                     d['sig'] / d['F'][:, None, None], d['x0'], d['y0'])
            E = build_epsf(d['T'] / d['F'][:, None, None], d['x0'], d['y0'])
        d['E'] = E
        tpl.append(d)
        print(f'p{p} SCA {sca:02d}: O{t + 1}: {len(d["F"])} stars, ePSF peak {E.g.max():.3f}', flush=True)

    out = {'epsf': tpl[0]['E'].g}
    rows, star_rows = [], []

    from astropy.io import fits
    kP_cache = {}

    def kP_of(counts):
        """Run's k*P for a level = (mean on - mean off) - its delta_minus_pedestal FITS."""
        if counts not in kP_cache:
            kP_cache.clear()
            f = f'{a.run_dir}/{SET.format(p)}/sca_{sca:02d}/delta_minus_pedestal_counts{counts}.fits'
            if not os.path.exists(f):
                kP_cache[counts] = None
            else:
                fl = [e[2] for e in exps if e[1] == counts]
                Nm = sum(rd(x)[0] for x in fl) / len(fl)
                kP_cache[counts] = (Nm - (O[0][0] + O[1][0]) / 2 - fits.getdata(f)).astype(np.float32)
        return kP_cache[counts]

    def process(tag, counts, halves):
        """halves: list of (template dict, R stamps, sig stamps, extra bad stamps)."""
        parts = []
        for d, Rs, Ss, badc in halves:
            c = np.zeros(len(Rs)) if (a.run_dir and counts > 0) else np.nanmedian(Rs[:, ANN], 1)
            Rn = (Rs - c[:, None, None]) / d['F'][:, None, None]
            sn = Ss / d['F'][:, None, None]
            keep = ~badc
            f = shift_fit(d['E'], Rn[keep], sn[keep], d['x0'][keep], d['y0'][keep])
            parts.append(dict(d=d, keep=keep, Rn=Rn[keep], f=f))
        F = np.concatenate([q['d']['F'][q['keep']] for q in parts])
        x0 = np.concatenate([q['d']['x0'][q['keep']] for q in parts])
        y0 = np.concatenate([q['d']['y0'][q['keep']] for q in parts])
        Rn = np.concatenate([q['Rn'] for q in parts])
        f = {k: np.concatenate([q['f'][k] for q in parts]) for k in parts[0]['f']}
        Es = [q['d']['E'] for q in parts]
        hidx = np.concatenate([np.full(q['keep'].sum(), i) for i, q in enumerate(parts)])
        bright = F > np.percentile(F, 66)
        gx, gy = np.median(f['dx'][bright]), np.median(f['dy'][bright])
        gex = 1.2533 * 1.4826 * np.median(np.abs(f['dx'][bright] - gx)) / np.sqrt(bright.sum())
        gey = 1.2533 * 1.4826 * np.median(np.abs(f['dy'][bright] - gy)) / np.sqrt(bright.sum())
        mg = np.zeros_like(Rn); ms = np.zeros_like(Rn)
        for i, E in enumerate(Es):
            m = hidx == i
            mg[m] = shift_model(E, x0[m], y0[m], np.full(m.sum(), gx), np.full(m.sum(), gy))
            ms[m] = shift_model(E, x0[m], y0[m], f['dx'][m], f['dy'][m])
        versions = {'peak': Rn, 'global': Rn - mg, 'star': Rn - ms}
        edges = np.percentile(F, [0, 33.3, 66.7, 100])
        # chi2 of the per-star shifts about the global one: >1 = real star-to-star motion
        zx = (f['dx'][bright] - gx) / f['ex'][bright]; zy = (f['dy'][bright] - gy) / f['ey'][bright]
        row = dict(tag=tag, counts=counts, n=len(F), gdx=gx, gdy=gy, gdx_err=gex, gdy_err=gey,
                   star_err_med=float(np.median(np.hypot(f['ex'], f['ey'])[bright]) / np.sqrt(2)),
                   star_err_med_all=float(np.median(np.hypot(f['ex'], f['ey'])) / np.sqrt(2)),
                   z_rms_x=float(1.4826 * np.median(np.abs(zx - np.median(zx)))),
                   z_rms_y=float(1.4826 * np.median(np.abs(zy - np.median(zy)))),
                   a_bright=float(np.median(f['a'][bright])))
        for name, S in versions.items():
            for b in range(3):
                sel = (F >= edges[b]) & (F <= edges[b + 1])
                st = np.nanmedian(S[sel], 0)
                ns = 1.2533 * 1.4826 * np.nanmedian(np.abs(S[sel] - st), 0) / np.sqrt(sel.sum())
                out[f'{tag}|{name}|{b}'] = st.astype(np.float32)
                out[f'{tag}|{name}|{b}|noise'] = ns.astype(np.float32)
                core = st[R - CORE:R + CORE + 1, R - CORE:R + CORE + 1]
                ncore = ns[R - CORE:R + CORE + 1, R - CORE:R + CORE + 1]
                row[f'{name}_chi_{b}'] = float(np.sqrt(np.mean((core / ncore) ** 2)))
                row[f'{name}_ap_{b}'] = float(np.sum(st[IN_AP]))
                row[f'{name}_ap_err_{b}'] = float(np.sqrt(np.sum(ns[IN_AP] ** 2)))
            row[f'F_edges'] = ' '.join(f'{e_:.1f}' for e_ in edges)
        for name in ('peak', 'global'):
            g, cnt = over_stack(versions[name], x0, y0)
            out[f'{tag}|over_{name}'] = g.astype(np.float32)
        out[f'{tag}|over_count'] = cnt.astype(np.float32)
        rows.append(row)
        for i in range(len(F)):
            if i % 1 == 0:
                star_rows.append((tag, F[i], x0[i], y0[i], f['dx'][i], f['dy'][i], f['ex'][i], f['ey'][i], f['a'][i], f['chi2'][i]))
        print(f'  {tag:10s} n={len(F):5d} global d=({gx:+.4f}±{gex:.4f},{gy:+.4f}±{gey:.4f}) '
              f'per-star err {row["star_err_med"]:.4f} (bright) {row["star_err_med_all"]:.4f} (all), '
              f'z-rms {row["z_rms_x"]:.2f}/{row["z_rms_y"]:.2f}', flush=True)

    # null 1: O2 - O1 with stars measured on the first lamp-on exposure (independent of both)
    f60 = [e for e in exps if e[0] == '60:1'][0][2]
    N = rd(f60)
    badN = L.bad_mask(N[2]) | ~np.isfinite(N[0])
    d0 = tpl[0]
    dN = template(N[0], N[1], bad0 | badN, 0.0, ys=d0['y'], xs=d0['x'], ped_local=True)
    dN['x0'], dN['y0'], _ = fit_centroids(d0['E'], dN['T'] / dN['F'][:, None, None],
                                          dN['sig'] / dN['F'][:, None, None], dN['x0'], dN['y0'])
    dN['E'] = d0['E']
    Rs = stamps(O[1][0], dN['y'], dN['x']) - stamps(O[0][0], dN['y'], dN['x'])
    Ss = np.hypot(stamps(O[1][1], dN['y'], dN['x']), stamps(O[0][1], dN['y'], dN['x']))
    process('off2-off1', 0, [(dN, Rs, Ss, np.zeros(len(Rs), bool))])
    del N

    for tag, counts, fi in exps:
        kP = kP_of(counts) if (a.run_dir and counts > 0) else None
        if a.run_dir and counts > 0 and kP is None:
            continue                      # level not in this run (e.g. no LED 60)
        N = rd(fi)
        if kP is not None:
            N = (N[0] - kP, N[1], N[2])
        badN = (L.bad_mask(N[2]) | ~np.isfinite(N[0])).astype(np.float32)
        halves = []
        for t, o in ((0, 1), (1, 0)):
            d = tpl[t]
            Rs = stamps(N[0], d['y'], d['x']) - stamps(O[o][0], d['y'], d['x'])
            Ss = np.hypot(stamps(N[1], d['y'], d['x']), stamps(O[o][1], d['y'], d['x']))
            bc = stamps(badN, d['y'], d['x'])[CS].reshape(len(Rs), -1).any(1)
            halves.append((d, Rs, Ss, bc))
        process(tag, counts, halves)
        del N

    import pandas as pd
    od = os.path.join(a.out, f'p{p}', f'sca_{sca:02d}')
    os.makedirs(od, exist_ok=True)
    pd.DataFrame(rows).to_csv(os.path.join(od, 'stack_metrics.csv'), index=False)
    pd.DataFrame(star_rows, columns=['tag', 'F', 'x0', 'y0', 'dx', 'dy', 'ex', 'ey', 'a', 'chi2']) \
        .to_csv(os.path.join(od, 'star_shifts.csv.gz'), index=False)
    np.savez_compressed(os.path.join(od, 'stacks.npz'), **out)
    print(f'done p{p} SCA {sca:02d} in {time.time() - t0:.0f} s')


if __name__ == '__main__':
    main()
