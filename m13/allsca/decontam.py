# Decontaminated light curves: remove the light of known variables from their neighbours' apertures.
# lc.py's F_i = S_i + dL_ij (dL = everything that changes inside star i's aperture) puts a variable neighbour's
# change on star i, and a faint star next to an eclipsing / pulsating one goes negative. A full deblend
# (deblend.py: every star an unknown) triples the noise near the core (overlapping apertures, near-duplicate
# master entries), so here only the variables are unknowns:
#   dL_ij = sum_{k in V} A_ik df_kj + noise_ij      (A_ik = fraction of star k's PSF in star i's r aperture)
# fitted per exposure over every aperture within RMAX of a variable (weighted least squares), then
#   F_ij = S_i + dL_ij - sum_{k in V, k != i} A_ik df_kj     (stars with an aperture row)
#   F_kj = flux_nat_k + df_kj                                (variables without one: saturated)
# V = one star per cluster (6 px) of flagged stars (var/var_stats score > 6, var/ls_all periodic, candidates_final):
# the saturated known variable in the cluster if any, else the star with the largest change in DN/s.
# Writes phot/lc_r{r}_decontam/ (lightcurves.npz like lc.py + `variables` ids, df; positions.npz link) and
# variables.csv. M13_BOX=x0,x1,y0,y1 limits it to a box for tests (writes box_*.npz only).
import os, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.ndimage import map_coordinates
from scipy.signal import fftconvolve
from scipy.spatial import cKDTree

import sys as _s; _s.path.insert(0, str(Path(__file__).resolve().parent)); import common as _C   # all-SCA copy (m13_allsca_plan.md)
W = _C.S
R_AP = float(os.environ.get('M13_R', 2.5))
LC = W / 'phot' / f'lc_r{R_AP}'
OUT = Path(os.environ['M13_OUT']) if 'M13_OUT' in os.environ else W / 'phot' / f'lc_r{R_AP}_decontam'
VARDIR = Path(os.environ.get('M13_VARDIR', W / 'var'))
PSF = Path(os.environ.get('M13_PSF') or W / 'psf_native.npy')
UPN, RMAX, CLUSTER = 4, 15.0, 6.0
# saturated known variables (SIMBAD match in var/known_variables_match.csv): no aperture of their own
SATURATED_KNOWN = [int(v) for v in os.environ.get('M13_SAT_KNOWN', '').split(',') if v]   # SCA02: ids from its SIMBAD match


def aperture_table():
    p = np.load(PSF).astype(float) / UPN**2
    h = int(np.ceil(R_AP * UPN)); t = np.arange(-h, h + 1) / UPN
    return fftconvolve(p, (np.hypot(*np.meshgrid(t, t)) <= R_AP).astype(float), mode='same'), p.shape[0] // 2


def pick_variables(F, x, y, sat):
    v = pd.read_csv(VARDIR / 'var_stats.csv')
    v['score'] = v.std_obs / (1.25 * v.rms_exp / np.sqrt(72))
    ls = pd.read_csv(VARDIR / 'ls_all.csv')
    alias = ((ls.period_h > 0.38) & (ls.period_h < 0.45)) | ((ls.period_h > 0.7) & (ls.period_h < 0.95))
    flagged = set(v.id[v.score > 6]) | set(ls.id[(ls.power > 0.3) & ~alias]) \
        | (set(pd.read_csv(W / 'var' / 'candidates_final.csv').id) if (W / 'var' / 'candidates_final.csv').exists() else set())
    flagged = np.array(sorted(flagged | set(SATURATED_KNOWN)))
    # change in DN/s: robust peak-to-peak of the visit-binned light curve
    o = np.argsort(np.arange(F.shape[1]))
    nb = F.shape[1] // 6
    B = np.nanmedian(F[flagged][:, :nb * 6].reshape(len(flagged), nb, 6), 2)
    amp = np.nanpercentile(B, 97, 1) - np.nanpercentile(B, 3, 1)
    amp[np.isnan(amp)] = -1
    tree = cKDTree(np.c_[x[flagged], y[flagged]])
    done = np.zeros(len(flagged), bool); chosen = []
    for a in np.argsort(-amp):
        if done[a]: continue
        grp = [g for g in tree.query_ball_point([x[flagged[a]], y[flagged[a]]], CLUSTER) if not done[g]]
        done[grp] = True
        s = [g for g in grp if sat[flagged[g]] and flagged[g] in SATURATED_KNOWN]
        chosen += [flagged[g] for g in s] if s else [flagged[max(grp, key=lambda g: amp[g])]]
    return np.array(sorted(set(chosen)))


def main():
    m = pd.read_csv(W / 'master.csv', usecols=['x_nat', 'y_nat', 'flux_nat', 'saturated'])
    x, y, fn, sat = m.x_nat.values, m.y_nat.values, m.flux_nat.values, m.saturated.values
    d = np.load(LC / 'lightcurves.npz', allow_pickle=True)
    F, E, S = d['F'], d['E'], d['star_light']
    V = pick_variables(F, x, y, sat)
    box = os.environ.get('M13_BOX')
    if box:
        x0, x1, y0, y1 = map(float, box.split(','))
        V = V[(x[V] > x0 - RMAX) & (x[V] < x1 + RMAX) & (y[V] > y0 - RMAX) & (y[V] < y1 + RMAX)]
    print(f'{len(V)} variables as unknowns', flush=True)
    G, c = aperture_table()
    tree = cKDTree(np.c_[x, y])
    near = tree.query_ball_point(np.c_[x[V], y[V]], RMAX)
    rows = np.unique(np.concatenate([np.asarray(n, int) for n in near]))
    ri = {r: q for q, r in enumerate(rows)}
    I, K, A = [], [], []
    for kk, (k, nb) in enumerate(zip(V, near)):
        nb = np.asarray(nb, int)
        a = map_coordinates(G, [c + (y[nb] - y[k]) * UPN, c + (x[nb] - x[k]) * UPN], order=1)
        keep = a > 1e-4
        I += [ri[r] for r in nb[keep]]; K += [kk] * int(keep.sum()); A += list(a[keep])
    I, K, A = np.array(I), np.array(K), np.array(A)
    Am = np.zeros((len(rows), len(V))); np.add.at(Am, (I, K), A)
    dL = F[rows] - S[rows, None]
    # noise per aperture: lc.py's E plus 1 % of the aperture light (crowding), as in the step-3 fits
    sig = np.hypot(E[rows], 0.01 * np.abs(d['aperture_light'][rows])[:, None])
    df = np.full((len(V), F.shape[1]), np.nan, np.float32)
    for j in range(F.shape[1]):
        ok = np.isfinite(dL[:, j]) & np.isfinite(sig[:, j])
        Aw = Am[ok] / sig[ok, j][:, None]
        seen = (Am[ok] > 0.02).any(0)          # variable measurable in this exposure
        if not seen.any(): continue
        sol, *_ = np.linalg.lstsq(Aw[:, seen], dL[ok, j] / sig[ok, j], rcond=None)
        df[seen, j] = sol
    # contamination of every row by the variables other than itself
    self_ = np.array([ri.get(k, -1) for k in V])
    Aoff = Am.copy()
    for kk, r in enumerate(self_):
        if r >= 0: Aoff[r, kk] = 0
    cont = Aoff @ np.nan_to_num(df)
    Fn = F.copy()
    Fn[rows] = F[rows] - cont
    for kk, k in enumerate(V):
        if not np.isfinite(F[k]).any():
            Fn[k] = fn[k] + df[kk]
    OUT.mkdir(exist_ok=True)
    if box:
        np.savez(OUT / f'box_{box.replace(",", "_")}.npz', rows=rows, F=Fn[rows], V=V, df=df)
        return
    np.savez(OUT / 'lightcurves.npz', F=Fn.astype(np.float32), E=E, mjd=d['mjd'], zp=d['zp'], sky_offset=d['sky_offset'],
             exps=d['exps'], star_light=S, aperture_light=d['aperture_light'], variables=V, df=df)
    if not (OUT / 'positions.npz').exists():
        os.symlink(LC / 'positions.npz', OUT / 'positions.npz')
    pd.DataFrame(dict(id=V, x_nat=x[V], y_nat=y[V], flux_nat=fn[V], saturated=sat[V],
                      own_row=np.isfinite(F[V]).any(1))).to_csv(OUT / 'variables.csv', index=False)
    print(f'{len(rows)} apertures corrected -> {OUT}', flush=True)


if __name__ == '__main__':
    main()
