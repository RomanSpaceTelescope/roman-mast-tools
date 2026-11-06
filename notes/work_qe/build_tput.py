"""Flight-QE throughputs from stpsf: T'_s,f = T_s,f x QE_flight,s / QE_old,s, with
QE_old,s = smooth(T_s,f) / A_f and A_f = median_s T / median_s QE_flight on the filter
plateau (edges keep each SCA's own shape). Variant 'flat': A_F062 flat (its 620-740 nm
median) below 620 nm, i.e. the 540 nm bump is old QE; 'bump': A as is (bump = optics).
python -I notes/work_qe/build_tput.py OUT.npz flat|bump"""
import sys
sys.path.insert(0, '.')
import h5py
import numpy as np
from scipy.ndimage import median_filter
import roman_ice

QE = '/mnt/roman-science-internal/eswitzer/QE_reference/QE2a_flight_qe_sca256_v3.h5'
FILT = ['F062', 'F087', 'F106', 'F129', 'F146', 'F158', 'F184', 'F213']
out, variant = sys.argv[1], sys.argv[2]
with h5py.File(QE, 'r') as f:
    lq, scas, qmed = f['wavelength'][:], list(f['sca'][:]), f['qe_median'][:]
ok = np.isfinite(qmed).all(axis=0)


def qef(s, lam):
    q = qmed[scas.index(s)]
    g = np.isfinite(q)
    return np.interp(lam, lq[g], q[g])


res = {}
for F in FILT:
    lam_um, _ = roman_ice.throughput(F, 1)
    lam = lam_um * 1e3
    T = np.array([np.interp(lam, roman_ice.throughput(F, s)[0] * 1e3, roman_ice.throughput(F, s)[1],
                            left=0, right=0) for s in range(1, 19)])
    Q = np.array([qef(s, lam) for s in range(1, 19)])
    plat = T > 0.6 * T.max(axis=1, keepdims=True)
    common = plat.all(axis=0)
    A = np.median(T, axis=0) / np.median(Q, axis=0)
    idx = np.flatnonzero(common)
    A = np.interp(np.arange(lam.size), idx, median_filter(A[idx], 9, mode='nearest'))
    if F == 'F062' and variant == 'flat':
        ref = np.median(A[(lam > 620) & (lam < 740)])
        A = np.where(lam < 620, ref, A)
    for s in range(1, 19):
        t, q, p = T[s - 1], Q[s - 1], plat[s - 1]
        j = np.flatnonzero(p)
        sm = np.interp(np.arange(lam.size), j, median_filter(t[j], 9, mode='nearest'))   # plateau T, flat past edges
        qold = sm / A
        res[f'{F}_{s}'] = np.vstack([lam_um, t * q / qold])
np.savez(out, **res)
print('wrote', out, len(res))
