"""Ice factors per detection from the "Paterson" model: the CAR-201 modulated WFI wavelength-
response bundle (`wfi_all_2nm_rank16_modulated.npz`, rges-pit/ice_model, bundle version 3).

The bundle gives, per SCA x 256 px tile: clean power C(lam), a rank-16 log response
R(d, lam) = log(P_ice / P_clean) on a 2 nm x 2 nm grid, a fitted ice thickness history d(t),
and grey per-tile log offsets after the ice reset (day 12.9) and the third decon (day 38.8).
Per detection, with the same band weight as roman-ice-public factors (stpsf per-SCA
throughput / lam, the star's SED, the flight-QE shape at its 16 px superpixel):

    factor_ice   = sum W e^R(d(t)) / sum W,            W = w0 fnu qe     (noS0-style, as v3)
    factor_clean = sum W C e^R / sum W C                                 (the bundle's own weight)
    factor_gray  = exp(post_reset + post_third_decon offsets that apply at t)
    factor       = factor_ice x factor_gray

Corrected flux = flux / factor (roman-ice-public apply). Tile = ((y+4)//256)*16 + (x+4)//256
(science frame, row = y, as the bundle's coordinate_convention). d(t) linear between the
bundle's observation times; past the last one, extrapolated at the tile's last
instantaneous rate (`extrapolated` = True).

python -I paterson_factors.py CATALOG --bundle NPZ --seds SEDS.npz --sources STARS.csv \
    --qe QE.h5 --sca N --out-dir DIR          # one SCA -> DIR/parts/factors_scaNN.parquet
python -I paterson_factors.py CATALOG --merge --out-dir DIR
"""
import argparse
import json
import os
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import roman_ice_public as rip  # noqa: E402

T0 = np.datetime64('2026-09-12T01:25:50.714')


class Bundle:
    def __init__(self, path, sca):
        z = np.load(path, allow_pickle=True)
        sel = np.flatnonzero(z['sca_numbers'] == sca)
        order = np.argsort(z['tile_ids'][sel])
        sel = sel[order]
        self.path = path
        self.wavelength_nm = z['wavelengths_nm'].astype(float)        # band_grid needs this
        self.thick = z['ice_thickness_nm'].astype(float)
        self.left = z['response_left'][sel].astype(float)               # (256, nd, 16)
        self.right = z['response_right'][sel].astype(float)             # (256, 16, L)
        self.clean = z['clean_power'][sel].astype(float)                # (256, L)
        self.days = z['observation_days'].astype(float)
        self.d = z['tile_ice_thickness'][sel].astype(float)             # (256, n_obs)
        self.rate = z['tile_instantaneous_rate_nm_day'][sel].astype(float)
        self.off_reset = z['post_reset_tile_log_offset'][sel].astype(float)
        self.off_decon3 = z['post_third_decon_tile_log_offset'][sel].astype(float)
        self.reset_day = float(np.ravel(z['ice_reset_day'])[0])
        self.decon3_day = float(np.ravel(z['third_decon_day'])[0])
        t0 = str(z['observation_start_time'][0])[:23]
        self.t0 = np.datetime64(t0)
        self.last_day = self.days[-1]
        self._rcache = {}

    def day(self, t):
        return float((np.datetime64(str(t)[:23]) - self.t0) / np.timedelta64(1, 's')) / 86400.0

    def thickness(self, tiles, day):
        if day <= self.last_day:
            return np.array([np.interp(day, self.days, self.d[k]) for k in tiles])
        return self.d[tiles, -1] + self.rate[tiles, -1] * (day - self.last_day)

    def gray_log(self, tiles, day):
        g = np.zeros(len(tiles))
        if day >= self.reset_day:
            g += self.off_reset[tiles]
        if day >= self.decon3_day:
            g += self.off_decon3[tiles]
        return g

    def right_at(self, tile, key, lam):
        k = (tile, key)
        if k not in self._rcache:
            r = np.stack([np.interp(lam, self.wavelength_nm, self.right[tile, j]) for j in range(16)])
            c = np.interp(lam, self.wavelength_nm, self.clean[tile])
            self._rcache[k] = (r, c)
        return self._rcache[k]

    def left_at(self, tiles, d):
        """(n, 16) left factors at thickness d (linear in the 2 nm grid)."""
        d = np.clip(d, self.thick[0], self.thick[-1])
        x = (d - self.thick[0]) / (self.thick[1] - self.thick[0])
        i = np.clip(np.floor(x).astype(int), 0, self.thick.size - 2)
        f = (x - i)[:, None]
        return self.left[tiles, i] * (1 - f) + self.left[tiles, i + 1] * f


def group_factors(b, g, tm, seds, qe, key):
    sca = int(g.sca.iloc[0])
    filt = g['filter'].iloc[0].upper()
    lam, w0 = rip.band_grid(filt, sca, b)
    xd = np.clip(np.round(g.x.to_numpy() + rip.BORDER).astype(int), 0, 4095)
    yd = np.clip(np.round(g.y.to_numpy() + rip.BORDER).astype(int), 0, 4095)
    tiles = (yd // 256) * 16 + (xd // 256)
    day = b.day(tm)
    d = b.thickness(tiles, day)
    L = b.left_at(tiles, d)
    fnu, kind = seds.weights(g.roman_source_id.to_numpy(), lam)
    q = qe.shape(sca, xd, yd, lam) if qe is not None else 1.0
    W = w0[None, :] * fnu * q
    fi = np.empty(len(g))
    fc = np.empty(len(g))
    for t in np.unique(tiles):
        j = tiles == t
        r, c = b.right_at(int(t), key, lam)
        P = np.exp(L[j] @ r)                                   # (n_t, L)
        fi[j] = np.sum(W[j] * P, axis=1) / np.sum(W[j], axis=1)
        fc[j] = np.sum(W[j] * c * P, axis=1) / np.sum(W[j] * c, axis=1)
    gray = np.exp(b.gray_log(tiles, day))
    return dict(factor=fi * gray, factor_ice=fi, factor_clean=fc * gray, factor_clean_ice=fc,
                factor_gray=gray, d_nm=d, tile=tiles, superpixel=(yd // 16) * 256 + xd // 16,
                sed=kind, day=np.full(len(g), day), extrapolated=np.full(len(g), day > b.last_day))


def group_factors_car201(b, bu, g, tm, seds, key):
    """Their recipe (stellar_photometry_fit_methodology.md sections 3-4): photon SED x ONE
    reference effective area (no per-SCA throughput, no QE) on a 5 nm grid, response
    P_mod(d) / P_clean,unmod(0) = (C_mod / C_unmod) e^R_mod(d), no grey (factor_gray_incl
    has it). Normalised so that an unmodulated clean detector = 1."""
    import roman_ice
    filt = g['filter'].iloc[0].upper()
    lam_um, A = roman_ice.throughput(filt)            # embedded reference (WFI01) curve
    lam0 = lam_um * 1e3
    on = A > 1e-3 * A.max()
    lo, hi = max(lam0[on].min(), b.wavelength_nm[0]), min(lam0[on].max(), b.wavelength_nm[-1])
    lam = np.arange(np.ceil(lo / 5.0) * 5.0, hi + 1e-9, 5.0)
    w0 = np.interp(lam, lam0, A) / lam                # photon counting: F_nu / lam x A
    xd = np.clip(np.floor(g.x.to_numpy() + rip.BORDER).astype(int), 0, 4095)
    yd = np.clip(np.floor(g.y.to_numpy() + rip.BORDER).astype(int), 0, 4095)
    tiles = (yd // 256) * 16 + (xd // 256)
    day = b.day(tm)
    d = b.thickness(tiles, day)
    L = b.left_at(tiles, d)
    fnu, kind = seds.weights(g.roman_source_id.to_numpy(), lam)
    W = w0[None, :] * fnu
    f = np.empty(len(g))
    fclean = np.empty(len(g))
    for t in np.unique(tiles):
        j = tiles == t
        r, c = b.right_at(int(t), ('car201', key), lam)
        _, cu = bu.right_at(int(t), ('car201', key), lam)
        R = (c / cu)[None, :] * np.exp(L[j] @ r)
        f[j] = np.sum(W[j] * R, axis=1) / np.sum(W[j], axis=1)
        fclean[j] = np.sum(W[j] * (c / cu)[None, :], axis=1) / np.sum(W[j], axis=1)
    gray = np.exp(b.gray_log(tiles, day))
    return dict(factor=f, factor_gray_incl=f * gray, factor_ice_only=f / fclean,
                factor_modclean=fclean, factor_gray=gray, d_nm=d, tile=tiles, sed=kind,
                day=np.full(len(g), day), extrapolated=np.full(len(g), day > b.last_day))


# ablation: (throughput, flight QE, normalisation, grid nm, grey) per variant
#   throughput 'sca' = per-SCA stpsf, 'ref' = one reference curve; norm 'none' = sum W e^R / sum W
#   (our recipe), 'unmod' = sum W (C_mod/C_unmod) e^R / sum W (theirs)
VARIANTS = {
    'ours':        ('sca', True, 'none', 2.0, True),
    'ours-qe':     ('sca', False, 'none', 2.0, True),
    'ours-tput':   ('ref', True, 'none', 2.0, True),
    'ours+norm':   ('sca', True, 'unmod', 2.0, True),
    'ours-gray':   ('sca', True, 'none', 2.0, False),
    'ours-step':   ('sca', True, 'none', 5.0, True),
    'theirs':      ('ref', False, 'unmod', 5.0, False),
    'theirs+qe':   ('ref', True, 'unmod', 5.0, False),
    'theirs+tput': ('sca', False, 'unmod', 5.0, False),
    'theirs-norm': ('ref', False, 'none', 5.0, False),
    'theirs+gray': ('ref', False, 'unmod', 5.0, True),
}


def _grid(filt, sca, tput, step, b):
    import roman_ice
    lam_um, A = roman_ice.throughput(filt, sca if tput == 'sca' else None)
    lam0 = lam_um * 1e3
    on = A > 1e-4 * A.max()
    lo, hi = max(lam0[on].min(), b.wavelength_nm[0]), min(lam0[on].max(), b.wavelength_nm[-1])
    lam = np.arange(np.ceil(lo / step) * step, hi + 1e-9, step)
    return lam, np.interp(lam, lam0, A) / lam


def group_factors_variants(b, bu, g, tm, seds, qe, key, names):
    """One factor column per VARIANTS entry in `names` (same detections, same SED)."""
    sca = int(g.sca.iloc[0])
    filt = g['filter'].iloc[0].upper()
    xd = np.clip(np.floor(g.x.to_numpy() + rip.BORDER).astype(int), 0, 4095)
    yd = np.clip(np.floor(g.y.to_numpy() + rip.BORDER).astype(int), 0, 4095)
    tiles = (yd // 256) * 16 + (xd // 256)
    day = b.day(tm)
    d = b.thickness(tiles, day)
    L = b.left_at(tiles, d)
    gray = np.exp(b.gray_log(tiles, day))
    out = dict(d_nm=d, tile=tiles, factor_gray=gray, day=np.full(len(g), day),
               extrapolated=np.full(len(g), day > b.last_day))
    for name in names:
        tput, use_qe, norm, step, use_gray = VARIANTS[name]
        lam, w0 = _grid(filt, sca, tput, step, b)
        fnu, _ = seds.weights(g.roman_source_id.to_numpy(), lam)
        W = w0[None, :] * fnu
        if use_qe:
            W = W * qe.shape(sca, xd, yd, lam)
        f = np.empty(len(g))
        for t in np.unique(tiles):
            j = tiles == t
            r, c = b.right_at(int(t), ('v', key, tput, step), lam)
            P = np.exp(L[j] @ r)
            if norm == 'unmod':
                _, cu = bu.right_at(int(t), ('v', key, tput, step), lam)
                P = P * (c / cu)[None, :]
            f[j] = np.sum(W[j] * P, axis=1) / np.sum(W[j], axis=1)
        out[f'factor_{name}'] = f * (gray if use_gray else 1.0)
    out['factor'] = out[f'factor_{names[0]}']
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('catalog')
    ap.add_argument('--bundle', default='/mnt/roman-s3-romcom/rges-pit/ice_model/'
                                        'wfi_all_2nm_rank16_modulated.npz')
    ap.add_argument('--seds')
    ap.add_argument('--sources')
    ap.add_argument('--qe')
    ap.add_argument('--kinds', nargs='+', default=['point', 'bright_star'])
    ap.add_argument('--variants', nargs='+', choices=list(VARIANTS),
                    help='ablation: one factor_<name> column per variant (needs --qe for +qe ones)')
    ap.add_argument('--filters', nargs='+', help='only these filters (e.g. f062)')
    ap.add_argument('--recipe', choices=('ours', 'car201'), default='ours',
                    help='ours = v3-style weight (per-SCA throughput, QE); car201 = their '
                         'fitter recipe (reference throughput, P_mod / P_clean,unmod, no grey)')
    ap.add_argument('--bundle-unmod', default='/mnt/roman-s3-romcom/rges-pit/ice_model/'
                                              'wfi_all_2nm_rank16.npz')
    ap.add_argument('--sca', type=int)
    ap.add_argument('--merge', action='store_true')
    ap.add_argument('--out-dir', required=True)
    a = ap.parse_args()
    os.makedirs(os.path.join(a.out_dir, 'parts'), exist_ok=True)
    if a.merge:
        return rip.merge_factors(a.out_dir)
    det_path, exp_path = rip._catalog_paths(a.catalog)
    prog = os.path.dirname(os.path.dirname(os.path.abspath(det_path)))
    times = rip.exposure_times(exp_path, os.path.join(prog, 'exposures'))
    seds = rip.SEDs(a.seds)
    qe = rip.FlightQE(a.qe) if a.qe else None
    srcs = set(pd.read_csv(a.sources, usecols=['roman_source_id']).roman_source_id) if a.sources else None
    cols = ['roman_source_id', 'exp_label', 'filter', 'sca', 'kind', 'x', 'y']
    for sca in ([a.sca] if a.sca else range(1, 19)):
        t0 = time.time()
        b = Bundle(a.bundle, sca)
        bu = Bundle(a.bundle_unmod, sca) if (a.recipe == 'car201' or a.variants) else None
        parts = []
        for ch in pd.read_csv(det_path, usecols=cols, chunksize=2_000_000):
            c = ch[(ch.sca == sca) & ch.kind.isin(a.kinds)]
            if srcs is not None:
                c = c[c.roman_source_id.isin(srcs)]
            if a.filters:
                c = c[c['filter'].str.lower().isin([f.lower() for f in a.filters])]
            parts.append(c)
        d = pd.concat(parts, ignore_index=True)
        out = []
        for lab, g in d.groupby('exp_label', sort=True):
            tm = times.get(lab)
            if tm is None:
                continue
            f = (group_factors_variants(b, bu, g, tm, seds, qe, g['filter'].iloc[0], a.variants)
                 if a.variants else
                 group_factors_car201(b, bu, g, tm, seds, g['filter'].iloc[0]) if a.recipe == 'car201'
                 else group_factors(b, g, tm, seds, qe, g['filter'].iloc[0]))
            o = g[['roman_source_id', 'exp_label', 'filter', 'sca', 'x', 'y']].copy()
            for k, v in f.items():
                o[k] = v
            o['t_mid'] = str(tm)
            out.append(o)
        res = pd.concat(out, ignore_index=True)
        res.to_parquet(os.path.join(a.out_dir, 'parts', f'factors_sca{sca:02d}.parquet'), index=False)
        print(f'[paterson] SCA {sca}: {len(res)} detections, {res.exp_label.nunique()} exposures, '
              f'{res.extrapolated.mean() * 100:.1f} % extrapolated, d {np.median(res.d_nm):.0f} nm median, '
              f'{time.time() - t0:.0f} s', flush=True)
    with open(os.path.join(a.out_dir, 'factors.json'), 'w') as f:
        json.dump(dict(model='paterson', bundle=a.bundle, catalog=os.path.abspath(det_path),
                       seds=a.seds, sources=a.sources, qe=a.qe, qe_mode='noS0', kinds=a.kinds,
                       recipe=a.recipe, variants=a.variants,
                       variant_defs={k: VARIANTS[k] for k in (a.variants or [])}, filters=a.filters,
                       bundle_unmod=a.bundle_unmod if a.recipe == 'car201' else None), f, indent=1)
    return 0


if __name__ == '__main__':
    sys.exit(main())
