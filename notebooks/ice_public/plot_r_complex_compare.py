"""Overplot the complex detector reflectance r(lambda) of car-190 v3 and of the Paterson
(CAR-201) bundle, in v3's convention.

The Paterson bundle does not store r. It stores R(d, lam) = log(P_ice/P_clean) on a
thickness grid (rank-16: left(d) @ right(lam)). For each tile and wavelength we fit
v3's own film formula to it:

    log S(s*d)/S(0),  S(d) = (1-rho^2) / (1 + c^2 rho^2 + 2 c rho cos(phi + 2 k d + psi))

with v3's ice optics (n(lam), kappa = 0, b = vacuum-to-ice Fresnel, chromatic Snell) and
free r = rho e^{i phi} per wavelength, plus one thickness scale s per tile (their ice index
is 1.25, v3's n(lam) ~ 1.19-1.24). v3's r is the complex mean over the 256 v3 superpixels
(16 px) inside the same 256 px tile. Both the modulated and unmodulated bundles are
inverted; r_mod / r_unmod is checked against the bundle's stored modulation ratio.

python -I plot_r_complex_compare.py --sca 1 --tiles 136 0 --out OUTDIR
"""
import argparse
import os
import sys

import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
import roman_ice_public as rip  # noqa: E402

ICE = '/mnt/roman-s3-romcom/rges-pit/ice_model/'
MOD, UNMOD = ICE + 'wfi_all_2nm_rank16_modulated.npz', ICE + 'wfi_all_2nm_rank16.npz'


def bundle_tile(path, sca, tile):
    z = np.load(path, allow_pickle=True)
    i = np.flatnonzero((z['sca_numbers'] == sca) & (z['tile_ids'] == tile))[0]
    R = z['response_left'][i].astype(float) @ z['response_right'][i].astype(float)  # (nd, L)
    out = dict(lam=z['wavelengths_nm'].astype(float), d=z['ice_thickness_nm'].astype(float),
               R=R, clean=z['clean_power'][i].astype(float),
               rc=int(z['tile_rows'][i]), cc=int(z['tile_cols'][i]))
    if 'modulation_ratio_real' in z.files:
        j = list(z['modulation_detectors']).index(f'WFI{sca:02d}')
        out['mod_ratio'] = z['modulation_ratio_real'][j] + 1j * z['modulation_ratio_imag'][j]
    return out


def v3_tile(m, sca, rc, cc):
    """complex-mean v3 r over the superpixels in the 256 px tile, and its cos_theta."""
    xs = np.arange(0, 256, 16) + cc * 256 - 4 + 8
    ys = np.arange(0, 256, 16) + rc * 256 - 4 + 8
    X, Y = np.meshgrid(np.clip(xs, 0, 4087), np.clip(ys, 0, 4087))
    sp = np.unique(m.superpixel(sca, X.ravel(), Y.ravel()))
    sp = sp[sp >= 0]
    from ice_response_core import reflectance  # loaded by load_release
    r = reflectance(m._amp[sp], m.wavelength_nm, m._mean, m._modes)
    return r, float(np.mean(m._cos_theta[sp]))


def model_logS(rho, phi, k, c, psi, d):
    G0 = phi + psi
    s0 = 1 + c**2 * rho**2 + 2 * c * rho * np.cos(G0)
    sd = 1 + c**2 * rho**2 + 2 * c * rho * np.cos(G0 + 2 * k * d)
    return np.log(s0) - np.log(sd)


def invert(B, m, cos_theta, dmax=400.0):
    lam = B['lam']
    ok = (lam >= m.wavelength_nm[0]) & (lam <= m.wavelength_nm[-1])
    lam = lam[ok]
    R = B['R'][:, ok]
    sel = B['d'] <= dmax
    d = B['d'][sel]
    R = R[sel]
    n_l = np.interp(lam, m.wavelength_nm, m._n)
    b_l = np.interp(lam, m.wavelength_nm, m._b.real) + 1j * np.interp(lam, m.wavelength_nm, m._b.imag)
    ks = np.sqrt(1 - m._n_ref**2 * (1 - cos_theta**2) / n_l**2) / cos_theta
    k = 2 * np.pi * n_l / lam * ks
    c, psi = np.abs(b_l), np.angle(b_l)
    D = d * cos_theta

    # grid start for (rho, phi) at every lambda, s = 1
    rg = np.linspace(0.02, 0.7, 35)
    pg = np.linspace(-np.pi, np.pi, 72, endpoint=False)
    RR, PP = np.meshgrid(rg, pg, indexing='ij')

    def fit_all(s):
        rho = np.empty(lam.size)
        phi = np.empty(lam.size)
        chi = np.empty(lam.size)
        for j in range(lam.size):
            M = model_logS(RR[..., None], PP[..., None], k[j], c[j], psi[j], s * D)
            e = ((M - R[:, j]) ** 2).sum(-1)
            a, b = np.unravel_index(np.argmin(e), e.shape)
            f = least_squares(lambda p: model_logS(p[0], p[1], k[j], c[j], psi[j], s * D) - R[:, j],
                              [RR[a, b], PP[a, b]], bounds=([0, -2 * np.pi], [0.99, 2 * np.pi]))
            rho[j], phi[j], chi[j] = f.x[0], np.angle(np.exp(1j * f.x[1])), np.sqrt(np.mean(f.fun**2))
        return rho, phi, chi

    # thickness scale: golden search on a wavelength subsample
    sub = slice(None, None, 25)
    lam_full, k_full, c_full, psi_full, R_full = lam, k, c, psi, R

    def cost(s):
        nonlocal lam, k, c, psi, R
        lam, k, c, psi, R = lam_full[sub], k_full[sub], c_full[sub], psi_full[sub], R_full[:, sub]
        _, _, chi = fit_all(s)
        lam, k, c, psi, R = lam_full, k_full, c_full, psi_full, R_full
        return np.sum(chi**2)
    ss = np.linspace(0.85, 1.15, 13)
    cs = [cost(s) for s in ss]
    s_best = ss[int(np.argmin(cs))]
    ss2 = np.linspace(s_best - 0.025, s_best + 0.025, 11)
    s_best = ss2[int(np.argmin([cost(s) for s in ss2]))]
    rho, phi, chi = fit_all(s_best)
    return dict(lam=lam, r=rho * np.exp(1j * phi), chi=chi, s=s_best, Rmax=np.abs(R).max(0))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--sca', type=int, nargs='+', default=[1])
    ap.add_argument('--tiles', type=int, nargs='+', default=[136])
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    m, core, _ = rip.load_release('v3')
    sys.modules.setdefault('ice_response_core', core)
    res = {}
    for sca in a.sca:
        for t in a.tiles:
            Bm, Bu = bundle_tile(MOD, sca, t), bundle_tile(UNMOD, sca, t)
            rv, ct = v3_tile(m, sca, Bm['rc'], Bm['cc'])
            Im, Iu = invert(Bm, m, ct), invert(Bu, m, ct)
            key = f'sca{sca:02d}_tile{t:03d}'
            res[key] = dict(lam_v3=m.wavelength_nm, r_v3_mean=rv.mean(0), r_v3_lo=np.percentile(np.abs(rv), 16, 0),
                            r_v3_hi=np.percentile(np.abs(rv), 84, 0),
                            lam=Im['lam'], r_mod=Im['r'], r_unmod=Iu['r'], chi_mod=Im['chi'], chi_unmod=Iu['chi'],
                            s_mod=Im['s'], s_unmod=Iu['s'], lam_b=Bm['lam'], mod_ratio=Bm['mod_ratio'],
                            Rmax=Im['Rmax'], cos_theta=ct)
            print(key, 's_mod', Im['s'], 's_unmod', Iu['s'], 'rms chi', np.median(Im['chi']), flush=True)
            np.savez(os.path.join(a.out, key + '.npz'), **res[key])


if __name__ == '__main__':
    main()
