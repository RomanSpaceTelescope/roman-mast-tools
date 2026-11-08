"""Model-atmosphere SEDs for the ice stars, with the line-of-sight extinction of the field.

    python -I fit_seds_models.py SED_SOURCES.csv SEDS.npz OUT_DIR --factors FACTORS.parquet
        [--zp-correction ECSV] [--stars STARS.csv] [--fit-bands all|roman] [--rv 3.1]

Per star, a grid posterior over (MIST isochrone point, distance modulus, extinction scale):
- models: MIST v1.2 isochrones ([Fe/H] -2.0..+0.5 in 0.25, log age 9.0..10.1 in 0.1, phases
  MS / RGB / CHeB / EAGB), each point given the BOSZ 2024 (r500) spectrum interpolated
  bilinearly in (Teff, log g) at its [Fe/H] (MARCS plane-parallel for log g >= 3.5, spherical
  below, ATLAS9 only where MARCS has no node), scaled by the isochrone radius: absolute mags;
- distance modulus 7..18 in 0.25 mag;
- extinction A_V = s x A_V,Bayestar19(d) in the star's 0.1 deg cell, s in {0.7, 1.0, 1.3}
  with a N(1, 0.2) prior (map uncertainty), Gordon et al. (2023) curve with R_V = --rv;
  A_V per Bayestar unit from the Green et al. (2019) Table 1 PS1 + 2MASS coefficients;
- prior: IMF (Kroupa) x thin disc / thick disc / halo densities at (l, b) = (79.3, +12.0) along
  the line of sight x d^3, each with its own [Fe/H] and age distribution;
- likelihood: Roman means (ice-corrected with --factors, + --zp-correction), synthesised through
  the stpsf throughput of the star's main SCA, + PS1 / Gaia / 2MASS (fit_seds.py's bands),
  error floors 0.02 (Roman) / 0.03 (external); --fit-bands roman fits Roman only and still
  predicts the other bands (held-out test). Per-band zp self-calibration (2 passes, 4000 stars).

Writes OUT_DIR/{prefix}_seds.npz (roman-seds layout + logfnu_std, the posterior spread),
sed_fit.csv (posterior means / std of Teff, log g, [Fe/H], age, mass, DM, A_V, MAP chi2,
predicted mags pred_<band> and residuals resid_<band> = obs - pred), sed_fit_zp.csv,
bayestar_field.csv, model_lib.npz (cache) and plots. Library paths: $ROMAN_SED_LIB
(bosz2024/r500, mist/, dustmaps/bayestar/bayestar2019.h5). Plan / results:
notes/ice_model_seds_plan_2026-11-06.md.
"""
import argparse
import glob
import os
import re
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1]))
import fit_seds as fs  # noqa: E402

LIB = Path(os.environ.get('ROMAN_SED_LIB', '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/sed_lib'))
FEH = np.round(np.arange(-2.0, 0.51, 0.25), 2)
LOG_AGE = np.round(np.arange(9.0, 10.11, 0.1), 2)
PHASES = (0, 2, 3, 4)
DM = np.round(np.arange(7.0, 18.01, 0.25), 2)
AV_SCALE = np.array([0.7, 1.0, 1.3])
AV_SCALE_SIG = 0.2
C_AA = 2.99792458e18
L_DEG, B_DEG = 79.28, 11.98
CELL = 0.1
# Green et al. (2019) Table 1: A_b / E(Bayestar)
GREEN_R = {'ps1_g': 3.518, 'ps1_r': 2.617, 'ps1_i': 1.971, 'ps1_z': 1.549, 'ps1_y': 1.263,
           'tm_j': 0.7927, 'tm_h': 0.4690, 'tm_k': 0.3026}
FLOOR_ROMAN, FLOOR_EXT = 0.02, 0.03
RSUN_10PC = 6.957e10 / 3.0857e19


# --------------------------------------------------------------------------- library
def bosz_cube():
    """{feh: (teff nodes, logg nodes, cube (T, G, L) of log10 F_lambda surface, NaN = none)}, lam AA."""
    d = LIB / 'bosz2024'
    wave = np.loadtxt(d / 'bosz2024_wave_r500.txt')
    keep = (wave > 3000) & (wave < 26000)
    lam = wave[keep]
    files = sorted(glob.glob(str(d / 'r500' / '*.txt.gz')))
    pat = re.compile(r'bosz2024_(\w\w)_t(\d+)_g([+-]\d\.\d)_m([+-]\d\.\d\d)_')
    rows = []
    for f in files:
        a, t, g, m = pat.search(os.path.basename(f)).groups()
        rows.append((f, a, int(t), float(g), float(m)))
    tab = pd.DataFrame(rows, columns=['file', 'atm', 'teff', 'logg', 'feh'])
    out = {}
    for feh in FEH:
        s = tab[np.isclose(tab.feh, feh)]
        T = np.sort(s.teff.unique())
        G = np.sort(s.logg.unique())
        cube = np.full((T.size, G.size, lam.size), np.nan, np.float32)
        for (t, g), grp in s.groupby(['teff', 'logg']):
            pref = ['mp', 'ms', 'ap'] if g >= 3.5 else ['ms', 'mp', 'ap']
            grp = grp.assign(r=grp.atm.map({a: i for i, a in enumerate(pref)})).sort_values('r')
            h = np.loadtxt(grp.file.iloc[0], usecols=0)[keep]
            with np.errstate(divide='ignore'):
                cube[np.searchsorted(T, t), np.searchsorted(G, g)] = np.log10(4 * np.pi * np.maximum(h, 1e-300))
        out[float(feh)] = (T.astype(float), G, cube)
    return lam, out


def mist_points():
    """MIST isochrone points: DataFrame (feh, log_age, mass, teff, logg, log_R, phase, imf_w)."""
    d = LIB / 'mist' / 'MIST_v1.2_vvcrit0.4_basic_isos'
    cols = ['EEP', 'log_age', 'initial_mass', 'star_mass', 'log_Teff', 'log_R', 'log_g', 'phase']
    use = [0, 1, 2, 3, 10, 11, 12, 24]
    out = []
    for feh in FEH:
        tag = f"{'p' if feh >= 0 else 'm'}{abs(feh):.2f}"
        t = np.loadtxt(d / f'MIST_v1.2_feh_{tag}_afe_p0.0_vvcrit0.4_basic.iso', usecols=use)
        t = pd.DataFrame(t, columns=cols)
        for la in LOG_AGE:
            iso = t[np.isclose(t.log_age, la, atol=1e-3)].sort_values('EEP')
            if iso.empty:
                continue
            m = iso.initial_mass.to_numpy()
            dm = np.gradient(m) if m.size > 1 else np.ones(1)
            imf = np.where(m < 0.5, (m / 0.5) ** -1.3, (m / 0.5) ** -2.3)
            iso = iso.assign(imf_w=np.abs(dm) * imf, feh=feh)
            out.append(iso)
    p = pd.concat(out, ignore_index=True)
    p = p[p.phase.isin(PHASES)]
    p = p.assign(teff=10 ** p.log_Teff, logg=p.log_g, mass=p.star_mass)
    return p[(p.teff >= 2800) & (p.teff <= 8000) & (p.logg >= 1.0) & (p.logg <= 5.5)].reset_index(drop=True)


def interp_spectra(pts, cubes):
    """log10 F_lambda (n, L) at each point, bilinear in (Teff, log g) on its [Fe/H] cube; NaN rows = outside."""
    L = next(iter(cubes.values()))[2].shape[2]
    out = np.full((len(pts), L), np.nan, np.float32)
    for feh, idx in pts.groupby('feh').groups.items():
        T, G, cube = cubes[float(feh)]
        t = pts.loc[idx, 'teff'].to_numpy()
        g = pts.loc[idx, 'logg'].to_numpy()
        it = np.clip(np.searchsorted(T, t) - 1, 0, T.size - 2)
        ig = np.clip(np.searchsorted(G, g) - 1, 0, G.size - 2)
        ft = ((t - T[it]) / (T[it + 1] - T[it]))[:, None]
        fg = ((g - G[ig]) / (G[ig + 1] - G[ig]))[:, None]
        ok = (t >= T[0]) & (t <= T[-1]) & (g >= G[0]) & (g <= G[-1])
        v = ((1 - ft) * (1 - fg) * cube[it, ig] + ft * (1 - fg) * cube[it + 1, ig] +
             (1 - ft) * fg * cube[it, ig + 1] + ft * fg * cube[it + 1, ig + 1])
        v[~ok] = np.nan
        out[np.asarray(idx)] = v
    return out


def band_kernels(lam, bands):
    """(B, L) kernels K so that AB mag = -2.5 log10(F_lambda @ K) - 48.6 (photon counting)."""
    w = np.gradient(lam)
    K = []
    for bl, bt in bands:
        t = np.interp(lam, bl, bt, left=0, right=0)
        K.append(t * lam * w / np.sum(t * C_AA / lam * w))
    return np.array(K)


def build_library(out, rv):
    """Model table, absolute mags per band (Roman per SCA + external), A_b/A_V per model, log F_nu on lam_um."""
    import roman_ice
    from dust_extinction.parameter_averages import G23
    import astropy.units as u
    cache = out / 'model_lib.npz'
    if cache.exists():
        z = np.load(cache, allow_pickle=True)
        if float(z['rv']) == rv:
            return {k: z[k] for k in z.files}
    t0 = time.time()
    lam, cubes = bosz_cube()
    pts = mist_points()
    lf = interp_spectra(pts, cubes)
    ok = np.isfinite(lf).all(axis=1)
    pts, lf = pts[ok].reset_index(drop=True), lf[ok]
    print(f'library: {len(pts)} MIST points with a BOSZ spectrum ({time.time() - t0:.0f} s)', flush=True)
    a_lam = G23(Rv=rv)(lam / 1e4 * u.micron)          # A_lambda / A_V
    names, bands = [], []
    for sca in range(1, 19):
        for f in fs.ROMAN:
            lu, s = roman_ice.throughput(f.upper(), sca)
            names.append(f'{f}_sca{sca:02d}'), bands.append((lu * 1e4, s))
    pb = fs.passbands()
    for b in fs.EXTERNAL:
        names.append(b), bands.append(pb[b])
    K = band_kernels(lam, bands)
    F = 10.0 ** lf.astype(np.float64)
    m0 = -2.5 * np.log10(F @ K.T) - 48.6
    m1 = -2.5 * np.log10((F * 10 ** (-0.4 * np.asarray(a_lam, float))[None, :]) @ K.T) - 48.6
    k = m1 - m0
    mabs = m0 - 5 * np.log10(10 ** pts.log_R.to_numpy() * RSUN_10PC)[:, None]
    lam_um = np.load(out / '_lam_um.npy')
    # log F_nu on lam_um (bin averages of F_lambda over the grid spacing), shape only
    edges = np.concatenate([[lam_um[0] - (lam_um[1] - lam_um[0]) / 2],
                            (lam_um[1:] + lam_um[:-1]) / 2, [lam_um[-1] + (lam_um[-1] - lam_um[-2]) / 2]]) * 1e4
    b = np.searchsorted(edges, lam) - 1                      # bin of each library sample
    inb = (b >= 0) & (b < lam_um.size)
    starts = np.searchsorted(b[inb], np.arange(lam_um.size))
    wl = np.gradient(lam)[inb]
    flam = np.add.reduceat(F[:, inb] * wl, starts, axis=1) / np.add.reduceat(wl, starts)
    lfnu = np.log10(np.maximum(flam, 1e-300) * (lam_um * 1e4) ** 2 / C_AA)
    sel = (lam_um >= 0.6) & (lam_um <= 2.2)
    lfnu -= lfnu[:, sel].mean(axis=1, keepdims=True)
    a_um = np.asarray(G23(Rv=rv)(np.clip(lam_um, 0.0913, 10.9) * u.micron), float)
    lib = dict(rv=rv, band_names=np.array(names), mabs=mabs.astype(np.float32), kav=k.astype(np.float32),
               lfnu=lfnu.astype(np.float32), a_um=a_um, lam_um=lam_um,
               **{c: pts[c].to_numpy() for c in ['feh', 'log_age', 'mass', 'teff', 'logg', 'log_R', 'phase', 'imf_w']})
    np.savez(cache, **lib)
    print(f'library built in {time.time() - t0:.0f} s', flush=True)
    return lib


# --------------------------------------------------------------------------- extinction + prior
def bayestar_cells(ra, dec):
    """Cells (0.1 deg) of the stars, and the field's Bayestar19 E(dm) per cell (median, p16, p84)."""
    from dustmaps.bayestar import BayestarQuery
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    i = np.floor((ra - ra.min()) / CELL).astype(int)
    j = np.floor((dec - dec.min()) / CELL).astype(int)
    cell = i * 1000 + j
    uc, inv = np.unique(cell, return_inverse=True)
    cra = ra.min() + (uc // 1000 + 0.5) * CELL
    cdec = dec.min() + (uc % 1000 + 0.5) * CELL
    q = BayestarQuery(map_fname=str(LIB / 'dustmaps' / 'bayestar' / 'bayestar2019.h5'), version='bayestar2019')
    E = np.empty((uc.size, DM.size, 3))
    for k, dm in enumerate(DM):
        c = SkyCoord(cra * u.deg, cdec * u.deg, distance=10 ** (dm / 5 + 1) * u.pc)
        E[:, k] = q(c, mode='percentile', pct=[16, 50, 84])
    E = np.nan_to_num(E, nan=0.0)
    return inv, cra, cdec, E


def av_per_bayestar_unit(lib):
    """A_V per Bayestar unit: least squares of the Green (2019) coefficients on the G23 A_b/A_V of a K dwarf."""
    names = list(lib['band_names'])
    i = int(np.argmin(np.abs(lib['teff'] - 4500) + 10 * np.abs(lib['logg'] - 4.6) + np.abs(lib['feh'])))
    k = np.array([lib['kav'][i, names.index(b)] for b in GREEN_R])
    r = np.array(list(GREEN_R.values()))
    return float(np.sum(r * k) / np.sum(k * k))


def galactic_prior(lib):
    """log prior (models, DM): IMF x sum over thin / thick / halo of density(d) d^3 x p([Fe/H]) p(age)."""
    d = 10 ** (DM / 5 + 1)
    lr, br = np.radians(L_DEG), np.radians(B_DEG)
    R0, zsun = 8200.0, 20.0
    R = np.sqrt(R0 ** 2 + (d * np.cos(br)) ** 2 - 2 * R0 * d * np.cos(br) * np.cos(lr))
    z = d * np.sin(br) + zsun
    rho = np.array([np.exp(-(R - R0) / 2600 - np.abs(z) / 300),
                    0.12 * np.exp(-(R - R0) / 2000 - np.abs(z) / 900),
                    0.005 * (np.sqrt(R ** 2 + (z / 0.7) ** 2) / R0) ** -2.8]) * d ** 3
    feh, age = lib['feh'], 10 ** (lib['log_age'] - 9)
    comp = [(-0.1, 0.2, 1.0, 10.0), (-0.6, 0.3, 8.0, 13.0), (-1.5, 0.5, 10.0, 13.0)]
    pm = []
    for mu, sg, a0, a1 in comp:
        pf = np.exp(-0.5 * ((FEH - mu) / sg) ** 2)
        pf /= pf.sum()
        ages = 10 ** (LOG_AGE - 9)
        pa = np.where((ages >= a0) & (ages <= a1), ages, 0.0)
        pa /= pa.sum()
        pm.append(np.interp(feh, FEH, pf) * np.interp(age, ages, pa))
    pm = np.array(pm) * lib['imf_w'][None, :]
    p = pm.T @ rho
    with np.errstate(divide='ignore'):
        return np.log(p)


# --------------------------------------------------------------------------- fit
def fit_group(a, e, fitmask, P, lp, av_md, chunk, Q, LF):
    """Posterior summaries for stars a/e (n, B) on one predicted-mag table P (M*D*S, B)."""
    import numexpr as ne
    w = np.where(np.isfinite(a) & np.isfinite(e) & fitmask[None, :], 1.0 / e ** 2, 0.0)
    a0 = np.where(w > 0, a, 0.0)
    P2 = P * P
    n = len(a)
    res = {k: [] for k in ('q', 'm1', 'm2', 'pred', 'chi2', 'imap', 'av', 'av2', 'dm', 'dm2')}
    dm_md = np.broadcast_to(DM[None, :, None], (len(lp) // (DM.size * AV_SCALE.size), DM.size, AV_SCALE.size)).ravel()
    for s in range(0, n, chunk):
        sl = slice(s, s + chunk)
        ww, aa = w[sl], a0[sl]
        c0 = np.sum(ww * aa * aa, axis=1)
        chi2 = (ww * aa) @ P.T
        chi2 *= -2.0
        chi2 += ww @ P2.T
        chi2 += c0[:, None]
        lpost = ne.evaluate('-0.5 * chi2 + lp', local_dict=dict(chi2=chi2, lp=lp[None, :]))
        mx = lpost.max(axis=1, keepdims=True)
        im = np.argmax(lpost, axis=1)
        pw = ne.evaluate('exp(lpost - mx)')
        pw /= pw.sum(axis=1, keepdims=True)
        Wc = pw.reshape(len(ww), -1, DM.size * AV_SCALE.size).sum(axis=2)
        res['q'].append(Wc @ Q)
        if LF is not None:
            res['m1'].append(Wc @ LF), res['m2'].append(Wc @ (LF * LF))
        res['pred'].append(pw @ P)
        res['chi2'].append(chi2[np.arange(len(ww)), im])
        res['imap'].append(im)
        res['av'].append(pw @ av_md), res['av2'].append(pw @ av_md ** 2)
        res['dm'].append(pw @ dm_md), res['dm2'].append(pw @ dm_md ** 2)
        del chi2, lpost, pw
    return {k: np.concatenate(v) for k, v in res.items() if v}


QCOLS = ('teff', 'teff2', 'logg', 'logg2', 'feh', 'feh2', 'mass', 'age')


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('sources')
    ap.add_argument('seds_npz', help='roman-seds npz (wavelength grid of the output)')
    ap.add_argument('out')
    ap.add_argument('--factors', required=True, help='roman-ice-public factors (ice correction of the means, SCAs)')
    ap.add_argument('--zp-correction')
    ap.add_argument('--stars', help='star list CSV (roman_source_id): fit only these')
    ap.add_argument('--fit-bands', choices=['all', 'roman'], default='all')
    ap.add_argument('--rv', type=float, default=3.1)
    ap.add_argument('--prefix', default='01043')
    ap.add_argument('--chunk', type=int, default=24)
    ap.add_argument('--zp-stars', type=int, default=4000)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    np.save(out / '_lam_um.npy', np.load(a.seds_npz, allow_pickle=True)['lam_um'])
    lib = build_library(out, a.rv)
    names = list(lib['band_names'])
    nM = len(lib['teff'])

    ids, bands, M, E, is_roman = fs.load_phot(a.sources, a.factors, a.zp_correction, out)
    src = pd.read_csv(a.sources, usecols=['roman_source_id', 'ra', 'dec', 'optical', 'teff_gspphot', 'ag_gspphot'])
    if a.stars:
        keep = np.isin(ids, pd.read_csv(a.stars).roman_source_id)
        ids, M, E = ids[keep], M[keep], E[keep]
    src = src.set_index('roman_source_id').loc[ids].reset_index()
    floor = np.where(is_roman, FLOOR_ROMAN, FLOOR_EXT)
    E = np.sqrt(np.where(np.isfinite(E), E, fs.GAIA_ERR) ** 2 + floor[None, :] ** 2)
    f = pd.read_parquet(a.factors, columns=['roman_source_id', 'sca'])
    sca = f.groupby('roman_source_id').sca.agg(lambda s: s.mode().iloc[0]).reindex(ids).fillna(1).astype(int).to_numpy()
    fitmask = np.ones(len(bands), bool) if a.fit_bands == 'all' else is_roman.copy()
    print(f'{len(ids)} stars, {nM} models x {DM.size} DM x {AV_SCALE.size} A_V scales; fit bands: '
          f'{", ".join(b for b, m in zip(bands, fitmask) if m)}', flush=True)

    cell, cra, cdec, Ecell = bayestar_cells(src.ra.to_numpy(), src.dec.to_numpy())
    kE = av_per_bayestar_unit(lib)
    avc = Ecell * kE                                          # (cells, DM, 3) A_V
    pd.DataFrame([dict(cell=c, ra=cra[c], dec=cdec[c], dm=dm, av_p16=avc[c, k, 0], av=avc[c, k, 1], av_p84=avc[c, k, 2])
                  for c in range(len(cra)) for k, dm in enumerate(DM)]).to_csv(out / 'bayestar_field.csv', index=False)
    med = np.median(avc[:, :, 1], axis=0)
    print(f'A_V per Bayestar unit {kE:.3f}; field-median A_V at DM 9/11/13/15/17: ' +
          ' '.join(f'{med[np.argmin(np.abs(DM - x))]:.3f}' for x in (9, 11, 13, 15, 17)), flush=True)
    lpd = galactic_prior(lib)                                 # (M, D)
    ls = -0.5 * ((AV_SCALE - 1) / AV_SCALE_SIG) ** 2
    lp = (lpd[:, :, None] + ls[None, None, :]).ravel()
    finite_lp = np.isfinite(lp)
    lp = np.where(finite_lp, lp, -1e30)

    def table(c, s):
        cols = [names.index(f'{b}_sca{s:02d}') if b in fs.ROMAN else names.index(b) for b in bands]
        mab, kav = lib['mabs'][:, cols].astype(np.float64), lib['kav'][:, cols].astype(np.float64)
        av = avc[c, :, 1][None, :, None] * AV_SCALE[None, None, :]                   # (1, D, S)
        P = (mab[:, None, None, :] + DM[None, :, None, None] + av[..., None] * kav[:, None, None, :])
        return P.reshape(-1, len(bands)), np.broadcast_to(av, (nM, DM.size, AV_SCALE.size)).ravel()

    Q = np.column_stack([lib['teff'], lib['teff'] ** 2, lib['logg'], lib['logg'] ** 2, lib['feh'], lib['feh'] ** 2,
                         lib['mass'], 10 ** (lib['log_age'] - 9)])
    LF = lib['lfnu'].astype(np.float64)
    groups = pd.DataFrame(dict(cell=cell, sca=sca)).groupby(['cell', 'sca']).groups
    zp = np.zeros(len(bands))
    rng = np.random.default_rng(0)
    sub = np.zeros(len(ids), bool)
    sub[rng.choice(len(ids), min(a.zp_stars, len(ids)), replace=False)] = True
    for it in range(3):
        last = it == 2
        res = {}
        t0 = time.time()
        for (c, s), idx in groups.items():
            idx = np.asarray(idx)
            if not last:
                idx = idx[sub[idx]]
            if idx.size == 0:
                continue
            P, av_md = table(c, s)
            r = fit_group(M[idx] - zp[None, :], E[idx], fitmask, P, lp, av_md, a.chunk, Q, LF if last else None)
            for k, v in r.items():
                res.setdefault(k, []).append(v)
            res.setdefault('idx', []).append(idx)
        res = {k: np.concatenate(v) for k, v in res.items()}
        nb = (np.isfinite(M[res['idx']]) & fitmask[None, :]).sum(axis=1)
        chi2r = res['chi2'] / np.maximum(nb - 3, 1)
        resid = (M[res['idx']] - zp[None, :]) - res['pred']
        good = (chi2r < 3) & (nb >= 6)
        step = np.nanmedian(np.where(good[:, None], resid, np.nan), axis=0)
        step = np.nan_to_num(step - np.nanmedian(step[fitmask]))
        print(f'pass {it} ({time.time() - t0:.0f} s): {good.sum()} of {len(good)} good; zp step (mmag) ' +
              ' '.join(f'{b}:{1e3 * x:+.0f}' for b, x in zip(bands, step)), flush=True)
        if not last:
            zp = zp + np.where(fitmask, step, 0.0)
    pd.DataFrame(dict(band=bands, zp_offset_mag=zp, fitted=fitmask)).to_csv(out / 'sed_fit_zp.csv', index=False)

    o = np.argsort(res['idx'])
    R = {k: v[o] for k, v in res.items()}
    q = dict(zip(QCOLS, R['q'].T))
    par = {k: q[k] for k in ('teff', 'logg', 'feh', 'mass')}
    par2 = {k: q[k + '2'] for k in ('teff', 'logg', 'feh')}
    age = q['age']
    imap = R['imap'] // (DM.size * AV_SCALE.size)
    nb = (np.isfinite(M) & fitmask[None, :]).sum(axis=1)
    df = pd.DataFrame(dict(roman_source_id=ids, sca=sca, cell=cell, optical_rs=src.optical, n_bands=nb,
                           chi2=R['chi2'], chi2r=R['chi2'] / np.maximum(nb - 3, 1),
                           teff=par['teff'], teff_std=np.sqrt(np.maximum(par2['teff'] - par['teff'] ** 2, 0)),
                           logg=par['logg'], logg_std=np.sqrt(np.maximum(par2['logg'] - par['logg'] ** 2, 0)),
                           feh=par['feh'], feh_std=np.sqrt(np.maximum(par2['feh'] - par['feh'] ** 2, 0)),
                           age_gyr=age, mass=par['mass'], dm=R['dm'],
                           dm_std=np.sqrt(np.maximum(R['dm2'] - R['dm'] ** 2, 0)),
                           dist_kpc=10 ** (R['dm'] / 5 + 1) / 1e3, av=R['av'],
                           av_std=np.sqrt(np.maximum(R['av2'] - R['av'] ** 2, 0)),
                           av_map_far=avc[cell, -1, 1],
                           teff_map=lib['teff'][imap], logg_map=lib['logg'][imap], feh_map=lib['feh'][imap],
                           teff_gspphot=src.teff_gspphot, ag_gspphot=src.ag_gspphot))
    for k, b in enumerate(bands):
        df[f'pred_{b}'] = R['pred'][:, k] + zp[k]
        df[f'resid_{b}'] = M[:, k] - df[f'pred_{b}']
    df['sptype'] = [f'{t:.0f}K g{g:.1f}' for t, g in zip(df.teff, df.logg)]
    df['template'] = 'bosz2024+mist'
    df.to_csv(out / 'sed_fit.csv', index=False)

    # SEDs: posterior mean of each model's shape, reddened by the posterior-mean A_V
    m0 = R['m1']
    var = np.maximum(R['m2'] - m0 ** 2, 0) + (df.av_std.to_numpy()[:, None] * 0.4 * lib['a_um'][None, :]) ** 2
    logfnu = m0 - 0.4 * df.av.to_numpy()[:, None] * lib['a_um'][None, :]
    np.savez(out / f'{a.prefix}_seds.npz', roman_source_id=ids, lam_um=lib['lam_um'], logfnu=logfnu.astype(np.float32),
             logfnu_std=np.sqrt(var).astype(np.float32), gaia_source_id=np.zeros(len(ids), np.int64),
             optical=np.full(len(ids), 'bosz'), nir=np.full(len(ids), 'bosz'))
    print(df[['chi2r', 'teff', 'logg', 'feh', 'dist_kpc', 'av', 'av_std', 'n_bands']].describe().round(3).to_string())
    plots(df, bands, fitmask, out, DM, avc)
    os.remove(out / '_lam_um.npy')


def plots(df, bands, fitmask, out, dm, avc):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 3, figsize=(16, 9))
    a = ax[0, 0]
    for k, b in enumerate(bands):
        v = df[f'resid_{b}'].dropna()
        if len(v) > 50:
            a.boxplot(v.clip(-0.3, 0.3), positions=[k], widths=0.6, showfliers=False,
                      boxprops=dict(color='k' if fitmask[k] else 'C3'))
    a.set_xticks(range(len(bands)), bands, rotation=60, fontsize=8)
    a.axhline(0, color='k', lw=0.5)
    a.set(title='obs - posterior predicted (red = not fitted)', ylim=(-0.2, 0.2))
    a = ax[0, 1]
    a.hist(np.log10(df.chi2r.clip(1e-2, 1e3)), 80)
    a.set(title=f'log10 MAP chi2r (median {df.chi2r.median():.2f})')
    a = ax[0, 2]
    a.scatter(df.dm, df.av, s=1, alpha=0.2, c=df.teff, cmap='coolwarm_r', vmin=3000, vmax=7000)
    for q, ls in ((1, '-'), (0, ':'), (2, ':')):
        a.plot(dm, np.median(avc[:, :, q], axis=0), 'k', ls=ls, lw=1)
    a.set(xlabel='distance modulus (posterior mean)', ylabel='A_V (posterior mean)',
          title='A_V vs distance; line = Bayestar19 field median (16-84 %)')
    a = ax[1, 0]
    a.hist2d(df.teff, df.logg, bins=[np.arange(2800, 8001, 100), np.arange(1, 5.6, 0.05)], cmin=1, cmap='viridis')
    a.invert_xaxis(), a.invert_yaxis()
    a.set(xlabel='Teff', ylabel='log g', title='posterior means')
    a = ax[1, 1]
    g = df.dropna(subset=['teff_gspphot'])
    a.scatter(g.teff_gspphot, g.teff, s=4, alpha=0.4)
    a.plot([3000, 8000], [3000, 8000], 'k--', lw=0.8)
    a.set(xlim=(3000, 8000), ylim=(3000, 8000), xlabel='Gaia GSP-Phot Teff', ylabel='fitted Teff',
          title=f'{len(g)} stars with GSP-Phot')
    a = ax[1, 2]
    a.hist(df.feh, np.arange(-2.1, 0.61, 0.05))
    a.set(xlabel='[Fe/H] (posterior mean)')
    fig.tight_layout()
    fig.savefig(out / 'sed_fit_summary.png', dpi=110)
    plt.close(fig)


if __name__ == '__main__':
    main()
