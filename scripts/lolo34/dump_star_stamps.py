"""Run `roman-lolo run` unchanged, but save every isolated star's residual stamp
R = on - off_other - P (15x15, what star_residuals/_decompose see) and its lamp-off
template T, per level, to OUT_DIR/stamps/<set>_sca<NN>_c<counts>.npz.
usage: python scripts/lolo34/dump_star_stamps.py <roman-lolo run args...>"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import roman_lolo_fit as L
out_dir = sys.argv[sys.argv.index('--out-dir') + 1]
os.makedirs(f'{out_dir}/stamps', exist_ok=True)
CTX, BUF = {}, []
_dec = L._decompose
def dec(R, sig, T, B, r):
    BUF.append((R.astype(np.float32), T.astype(np.float32), sig.astype(np.float32)))
    return _dec(R, sig, T, B, r)
L._decompose = dec
_sr = L.star_residuals
def sr(off, on, P, sky, *a, **k):
    BUF.clear()
    res = _sr(off, on, P, sky, *a, **k)
    if BUF and CTX.get('set'):
        R, T, S = (np.concatenate([b[i] for b in BUF]) for i in range(3))
        np.savez_compressed(f'{out_dir}/stamps/{CTX["set"]}_sca{CTX["sca"]:02d}_c{on.counts}.npz',
                            R=R, T=T, sig=S, P_med=np.float32(np.nanmedian(P)), sky=np.float32(sky))
        L._log(f'  saved {len(R)} stamps, counts {on.counts}')
    return res
L.star_residuals = sr
_au = L.analyse_unit
def au(lset, sca, *a, **k):
    CTX.update(set=lset.label, sca=sca); return _au(lset, sca, *a, **k)
L.analyse_unit = au
L.main(['run'] + sys.argv[1:])
