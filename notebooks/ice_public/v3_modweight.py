"""v3 ice factors (roman-ice-public factors) with the band weight multiplied by the CAR-201
modulation's clean-power ratio C_mod(lam) / C_unmod(lam): the only ingredient of their recipe that
matters at F062 (notes/car201_recipe_correction_2026-11-10.md, ablation).

  --ratio tile   the star's own 256 px tile
  --ratio sca    the detector mean over its 256 tiles
  --ratio field  one curve, mean over all 4608 tiles
  --ratio none   plain v3 (check: must reproduce the v3 run)

The ratio enters through the flight-QE weight object (noS0 mode: W = w0 x SED x qe), so v3 code
is not changed. Only --filters are evaluated; other exposures get NaN factors.

python -I v3_modweight.py CATALOG --ratio tile --filters f062 --qe QE.h5 --seds SEDS.npz \
    --sources STARS.csv --sca N --out-dir DIR
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import roman_ice_public as rip  # noqa: E402

B = '/mnt/roman-s3-romcom/rges-pit/ice_model/'


class RatioWeight:
    """FlightQE.shape x (C_mod / C_unmod) at the star's tile (or SCA / field mean)."""

    def __init__(self, qe_path, mode):
        self.qe = rip.FlightQE(qe_path)
        self.mode = mode
        zm = np.load(B + 'wfi_all_2nm_rank16_modulated.npz', allow_pickle=True)
        zu = np.load(B + 'wfi_all_2nm_rank16.npz', allow_pickle=True)
        self.lam = zm['wavelengths_nm'].astype(float)
        r = zm['clean_power'].astype(float) / zu['clean_power'].astype(float)     # (4608, L)
        sca, tid = zm['sca_numbers'].astype(int), zm['tile_ids'].astype(int)
        assert np.array_equal(sca, zu['sca_numbers']) and np.array_equal(tid, zu['tile_ids'])
        self.r = {}
        for s in range(1, 19):
            k = np.flatnonzero(sca == s)
            rs = np.empty((256, self.lam.size))
            rs[tid[k] % 256 if tid[k].max() >= 256 else tid[k]] = r[k]
            self.r[s] = rs
        self.field = r.mean(axis=0)

    def shape(self, sca, xd, yd, lam):
        base = self.qe.shape(sca, xd, yd, lam)
        if self.mode == 'none':
            return base
        if self.mode == 'field':
            return base * np.interp(lam, self.lam, self.field)[None, :]
        rs = self.r[int(sca)]
        if self.mode == 'sca':
            return base * np.interp(lam, self.lam, rs.mean(axis=0))[None, :]
        tiles = (yd // 256) * 16 + xd // 256
        out = np.empty_like(base)
        for t in np.unique(tiles):
            j = tiles == t
            out[j] = base[j] * np.interp(lam, self.lam, rs[t])[None, :]
        return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('catalog')
    ap.add_argument('--ratio', choices=('tile', 'sca', 'field', 'none'), required=True)
    ap.add_argument('--filters', nargs='+', default=['f062'])
    ap.add_argument('--qe', required=True)
    ap.add_argument('--seds', required=True)
    ap.add_argument('--sources')
    ap.add_argument('--sca', type=int, required=True)
    ap.add_argument('--out-dir', required=True)
    a = ap.parse_args()
    keep = {f.upper() for f in a.filters}
    w = RatioWeight(a.qe, a.ratio)
    rip.FlightQE = lambda path: w                               # factors builds FlightQE(args.qe)
    orig = rip.detection_factors

    def only(m, core, det, t_mid, seds, **kw):
        if det['filter'].iloc[0].upper() not in keep:
            return dict(factor=np.full(len(det), np.nan))
        return orig(m, core, det, t_mid, seds, **kw)
    rip.detection_factors = only
    return rip.main(['factors', a.catalog, '--version', 'v3', '--qe', a.qe, '--qe-mode', 'noS0',
                     '--seds', a.seds] + (['--sources', a.sources] if a.sources else []) +
                    ['--sca', str(a.sca), '--out-dir', a.out_dir])


if __name__ == '__main__':
    sys.exit(main())
