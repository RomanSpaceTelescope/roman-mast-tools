# Light curves from the plain aperture sums (aper.py, data + dumo), no annulus subtraction.
# Per exposure j and star i:  raw_ij = z_j * T_i + c_j   (T_i = the star's whole in-aperture light,
# star + neighbours + sky; z_j = zeropoint, c_j = additive sky change × aperture area), fitted by
# alternating robust medians over clean stars. Corrected light L_ij = (raw_ij - c_j) / z_j.
# Output F_ij = S_i + (L_ij - T_i), S_i = the star's own light in the aperture (master flux × EE(r)
# of the native PSF), so F / median is relative to the star itself: a dip of the star by d gives
# 1 - d, whatever its neighbours and the sky add. Same npz layout as step5.py, for m13_lc_tools.
import os, glob
from pathlib import Path
import numpy as np
from astropy.table import Table
from astropy.time import Time

W = Path(__file__).resolve().parent
SRC = W / os.environ.get('M13_APER', 'aper_dumo')
MASTER = W.parent / 'm13_timeseries_sca02' / 'master_box_x2300-2812_y1800-2312.csv'
PSF = W / 'step4' / 'psf_native.npy'                     # 4 samples per native px, sum / 16 = flux fraction
UPN = 4
L2 = Path('/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/l2_mast/F146_wfi02')


def ee(r):
    p = np.load(PSF).astype(float)
    c = p.shape[0] // 2
    t = (np.arange(p.shape[0]) - c) / UPN
    rr = np.hypot(*np.meshgrid(t, t))
    return p[rr <= r].sum() / UPN**2


def robust_line(x, y, nit=5):
    """y = a x + b, iteratively 3σ-clipped least squares."""
    ok = np.isfinite(x) & np.isfinite(y)
    for _ in range(nit):
        a, b = np.polyfit(x[ok], y[ok], 1)
        r = y - (a * x + b)
        s = 1.4826 * np.median(np.abs(r[ok]))
        ok &= np.abs(r) < 3 * s
    return a, b


def main():
    m = Table.read(MASTER)
    clean = np.array([str(a) != 'True' and str(b) != 'True' for a, b in zip(m['saturated'], m['near_saturated'])])
    fn = np.asarray(m['flux_nat'], float)
    parts = sorted(glob.glob(str(SRC / 'parts' / '*.csv')))
    exps = [Path(p).stem for p in parts]
    print(f'{len(exps)} exposures from {SRC}')
    T0 = [Table.read(p) for p in parts]
    ids = np.asarray(T0[0]['id'])
    assert all(np.array_equal(np.asarray(t['id']), ids) for t in T0)
    mjd = np.array([Time(str(Table.read(W / 'step4_dumo' / 'parts' / f'{e}.csv', format='ascii.csv',
                                         include_names=['start'], data_end=3)['start'][0]).replace(' ', 'T')).mjd
                    for e in exps])
    for r in os.environ.get('M13_RAP', '1.5,2.5').split(','):
        A = np.pi * float(r) ** 2
        raw = np.stack([np.where(np.asarray(t[f'bad{r}']) == 0, np.asarray(t[f'f{r}']) + np.asarray(t['sky']) * A, np.nan)
                        for t in T0], 1)
        err = np.stack([np.asarray(t[f'e{r}']) for t in T0], 1)
        z, c = np.ones(len(exps)), np.zeros(len(exps))
        fit = clean[ids] & (fn[ids] > 30) & (fn[ids] < 20000)
        for it in range(4):
            T = np.nanmedian((raw - c) / z, 1)
            for j in range(len(exps)):
                # faint (sky-dominated) stars pin c_j, bright ones z_j
                z[j], c[j] = robust_line(T[fit], raw[fit, j])
            k = np.median(z); z /= k                          # keep the overall scale and offset of T
            c -= np.median(c)
        L = (raw - c) / z
        T = np.nanmedian(L, 1)
        S = fn[ids] * ee(float(r))
        F = S[:, None] + (L - T[:, None])
        E = err / z
        neg = F + 3 * E < 0                                   # a dip > 100 % of the star: broken measurement
        F[neg] = np.nan
        print(f'r {r}: {neg.sum()} points below zero flux set to NaN ({neg.any(1).sum()} stars)')
        out = SRC / f'lc_r{r}'
        out.mkdir(exist_ok=True)
        if not (out / 'parts').exists():
            (out / 'parts').symlink_to(SRC / 'parts')
        Fo = np.full((len(m), len(exps)), np.nan); Eo = Fo.copy()
        Fo[ids], Eo[ids] = F, E
        np.savez_compressed(out / 'lightcurves.npz', F=Fo, E=Eo, mjd=mjd, zp=z, sky_offset=c / A,
                            exps=np.array(exps), star_light=S, aperture_light=T)
        print(f'r {r}: EE {ee(float(r)):.3f}; zeropoints rms {np.std(z):.4f} ({z.min():.4f}-{z.max():.4f}); '
              f'sky offset rms {np.std(c / A):.4f} DN/s/px; star / aperture light median '
              f'{np.nanmedian(S[fit] / T[fit]):.2f} -> {out}')


if __name__ == '__main__':
    main()
