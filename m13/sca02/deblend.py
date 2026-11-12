# Deblended light curves from lc.py's aperture light curves (no pixel reads).
# lc.py's F_i = S_i + (L_ij - T_i) puts every change inside star i's aperture on star i, so a faint star next to a
# variable goes negative. Here, per exposure j, the aperture changes dL_ij = L_ij - T_i are modelled as
#   dL_ij = sum_k A_ik df_kj,   A_ik = fraction of star k's PSF inside the r aperture centred on star i
# (native PSF ⊛ disk, at the reference-frame offset x_k - x_i; the exposures differ by sub-px shifts only),
# solved for df (each star's own flux change) by weighted damped LSQR. Saturated stars have no row of their own
# but are unknowns, constrained by their halo light in neighbours' apertures (flag `own_row` = False).
# Output F = flux_nat + df (total flux, so F/median is relative to the star's whole light), E = E_i / A_ii.
# Stars whose own aperture is NaN in exposure j get NaN there unless they never have a row (saturated).
#   M13_BOX=x0,x1,y0,y1  prototype on a box (unknowns in box + margin, output for the box)
#   SLURM_ARRAY_TASK_ID / M13_NTASK  exposures j = K::N into parts, then `deblend.py merge`
import os, sys
from pathlib import Path
import numpy as np
from astropy.table import Table
from scipy import sparse
from scipy.sparse.linalg import lsqr
from scipy.signal import fftconvolve
from scipy.ndimage import map_coordinates
from scipy.spatial import cKDTree

W = Path(__file__).resolve().parent
R_AP = float(os.environ.get('M13_R', 2.5))
LC = W / 'phot' / f'lc_r{R_AP}'
OUT = W / 'phot' / f'lc_r{R_AP}_deblend'
PSF = W.parent / 'step4' / 'psf_native.npy'
UPN = 4
RMAX = 15.0          # neighbours considered (native px)
AMIN = 1e-4          # drop weaker couplings
DAMP = float(os.environ.get('M13_DAMP', 0.05))


def aperture_table():
    """G(dx, dy) = fraction of a star's PSF inside a radius-R_AP disk offset by (dx, dy), on the 1/UPN grid."""
    p = np.load(PSF).astype(float) / UPN**2
    h = int(np.ceil(R_AP * UPN))
    t = np.arange(-h, h + 1) / UPN
    disk = (np.hypot(*np.meshgrid(t, t)) <= R_AP).astype(float)
    return fftconvolve(p, disk, mode='same'), p.shape[0] // 2


def coupling(x, y, rows_mask):
    G, c = aperture_table()
    tree = cKDTree(np.c_[x, y])
    pairs = tree.query_pairs(RMAX, output_type='ndarray')
    i = np.r_[pairs[:, 0], pairs[:, 1], np.arange(len(x))]
    k = np.r_[pairs[:, 1], pairs[:, 0], np.arange(len(x))]
    # star k's light in aperture i: PSF of k evaluated at the aperture centre offset (x_i - x_k)
    dx, dy = x[i] - x[k], y[i] - y[k]
    a = map_coordinates(G, [c + dy * UPN, c + dx * UPN], order=1, mode='constant', cval=0.0)
    keep = (a > AMIN) & rows_mask[i]
    return i[keep], k[keep], a[keep]


def solve(dL, E, i, k, a, n, own):
    """One exposure: weighted damped least squares for df. Returns df, err."""
    ok = np.isfinite(dL) & np.isfinite(E) & (E > 0)
    use = ok[i]
    w = 1 / E[i[use]]
    A = sparse.csr_matrix((a[use] * w, (i[use], k[use])), shape=(n, n))
    b = np.where(ok, dL, 0) / np.where(ok, E, 1)
    # column scaling so damping is relative (unit-norm columns)
    cn = np.sqrt(np.asarray(A.multiply(A).sum(0)).ravel())
    cn[cn == 0] = 1
    As = A @ sparse.diags(1 / cn)
    sol = lsqr(As, b, damp=DAMP, atol=1e-6, btol=1e-6, iter_lim=300)[0] / cn
    df = sol.astype(np.float32)
    # stars with an own row that is bad in this exposure: unconstrained → NaN
    df[own & ~ok] = np.nan
    return df


def main():
    m = Table.read(W / 'master_sca02.csv')
    x, y = np.asarray(m['x_nat'], float), np.asarray(m['y_nat'], float)
    fn = np.asarray(m['flux_nat'], float)
    d = np.load(LC / 'lightcurves.npz', allow_pickle=True)
    F, E = d['F'], d['E']
    S = d['star_light']
    dL = F - S[:, None]                         # = L_ij - T_i
    own = np.isfinite(F).any(1)                # star has an aperture row at least once
    sel = np.arange(len(m))
    box = os.environ.get('M13_BOX')
    if box:
        x0, x1, y0, y1 = map(float, box.split(','))
        sel = np.flatnonzero((x > x0 - RMAX) & (x < x1 + RMAX) & (y > y0 - RMAX) & (y < y1 + RMAX))
    xs, ys, n = x[sel], y[sel], len(sel)
    i, k, a = coupling(xs, ys, np.ones(n, bool))
    Aii = np.zeros(n); Aii[i[i == k]] = a[i == k]
    print(f'{n} stars, {len(a)} couplings ({len(a) / n:.1f} per star), A_ii median {np.median(Aii):.3f}', flush=True)
    nj = F.shape[1]
    K, N = int(os.environ.get('SLURM_ARRAY_TASK_ID', 0)), int(os.environ.get('M13_NTASK', 1))
    js = range(K, nj, N)
    dF = np.full((n, nj), np.nan, np.float32)
    for c, j in enumerate(js):
        dF[:, j] = solve(dL[sel, j], E[sel, j], i, k, a, n, own[sel])
        if c % 20 == 0:
            print(f'exposure {j} done ({c + 1}/{len(js)})', flush=True)
    OUT.mkdir(exist_ok=True)
    tag = f'box_{box.replace(",", "_")}' if box else f'part_{K:02d}'
    np.savez(OUT / f'{tag}.npz', sel=sel, dF=dF, js=np.array(list(js)), Aii=Aii)


def merge():
    d = np.load(LC / 'lightcurves.npz', allow_pickle=True)
    m = Table.read(W / 'master_sca02.csv')
    fn = np.asarray(m['flux_nat'], float)
    F = np.full(d['F'].shape, np.nan, np.float32)
    Aii = None
    for p in sorted(OUT.glob('part_*.npz')):
        q = np.load(p)
        F[:, q['js']] = q['dF'][:, q['js']]
        Aii = q['Aii']
    F += fn[:, None].astype(np.float32)
    E = (d['E'] / np.maximum(Aii, 0.05)[:, None]).astype(np.float32)
    own = np.isfinite(d['F']).any(1)
    np.savez(OUT / 'lightcurves.npz', F=F, E=E, mjd=d['mjd'], zp=d['zp'], sky_offset=d['sky_offset'], exps=d['exps'],
             star_light=fn, aperture_light=d['aperture_light'], own_row=own)
    src = LC / 'positions.npz'
    if not (OUT / 'positions.npz').exists():
        os.symlink(src, OUT / 'positions.npz')
    print('merged ->', OUT)


if __name__ == '__main__':
    merge() if sys.argv[1:] == ['merge'] else main()
