"""Per-superpixel classical-linearity residual for one PID 1027 RCS flat ramp (one SCA).

usage: python scripts/lin1027/superpix_resid.py UNCAL.asdf DIFFS.asdf CAL.asdf OUT.npz [SPX=128]

raw   : consecutive differences of the uncal ramp (no correction at all) / dt
corr  : saved differences from romancal (dq_init, saturation, refpix, dark_decay, wfi18_transient, linearity)
Per superpixel (SPX x SPX, 4 px reference border excluded, pixels flagged DO_NOT_USE excluded; SATURATED excluded per difference,
pixels flagged in the linearity reference excluded): median rate per difference.
eps_i = rate_i / mean(rate over diffs 3..end) - 1   (diffs 1-2 carry the first-read effect, not linearity)
Q_i   = accumulated median charge at mid-difference (corrected).
"""
import sys, os, json
import numpy as np, asdf, crds
import roman_datamodels as rdm
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'lolo34'))
from diffs_pixels import accumulated

fu, fd, fc, out = sys.argv[1:5]
SPX = int(sys.argv[5]) if len(sys.argv) > 5 else 128
with asdf.open(fd, lazy_load=False, memmap=False) as af:
    d = np.asarray(af['diff'], np.float32); q = np.asarray(af['dq']); tm = np.asarray(af['t_mid'], float)
with rdm.open(fc) as m:
    lin_name = str(m.meta.ref_file.linearity).replace('crds://', '')
    sca = int(m.meta.instrument.detector[-2:])
import os  # an --override records a full path; a CRDS choice records crds://name
with rdm.open(lin_name if os.path.exists(lin_name) else crds.locate_file(os.path.basename(lin_name), 'roman')) as L:
    ldq = np.asarray(L.dq)
# static mask: DO_NOT_USE in any diff, bad linearity coeffs, 4 px reference border.
# per-difference mask: SATURATED / non-finite in that difference only (1011 flats reach full well near the end).
bad = ((q & 1) != 0).any(0) | (ldq != 0)
bad[:4] = bad[-4:] = True; bad[:, :4] = bad[:, -4:] = True
badi = bad[None] | ((q & 2) != 0) | ~np.isfinite(d)
dt = np.diff(tm).astype(np.float32)
with rdm.open(fu) as u:
    raw = np.asarray(u.data, np.float32)
assert raw.shape[0] == d.shape[0] + 1, (raw.shape, d.shape)
draw = np.diff(raw, axis=0) / dt[:, None, None]; del raw

def spx_median(a):
    a = a.copy(); a[badi] = np.nan
    n, ny = a.shape[0], 4096 // SPX
    a = a.reshape(n, ny, SPX, ny, SPX).transpose(0, 1, 3, 2, 4).reshape(n, ny, ny, SPX * SPX)
    med = np.nanmedian(a, axis=-1)                        # (n, ny, ny)
    med[gfi < 0.5] = np.nan                               # superpixel-difference mostly saturated -> drop
    return med

gfi = 1 - badi.reshape(badi.shape[0], 4096 // SPX, SPX, 4096 // SPX, SPX).mean((2, 4))

rc = spx_median(d); rr = spx_median(draw); del draw
nfrac = 1 - bad.reshape(4096 // SPX, SPX, 4096 // SPX, SPX).mean((1, 3))
Q = np.moveaxis(accumulated(np.moveaxis(np.nan_to_num(rc), 0, -1), tm), -1, 0); Q[np.isnan(rc)] = np.nan
rr[np.isnan(rc)] = np.nan
eps_c = rc / np.nanmean(rc[2:], 0) - 1
eps_r = rr / np.nanmean(rr[2:], 0) - 1
np.savez_compressed(out, sca=sca, lin_ref=lin_name, tm=tm, spx=SPX, rate_corr=rc, rate_raw=rr, Q=Q,
                    eps_corr=eps_c, eps_raw=eps_r, good_frac=nfrac, good_frac_diff=gfi)
mx = np.nanmax(np.abs(eps_c[2:]), 0); mr = np.nanmax(np.abs(eps_r[2:]), 0)
print(json.dumps({'sca': sca, 'lin_ref': lin_name, 'rate_med': float(np.nanmedian(rc)), 'Q_end': float(np.nanmax(np.nanmedian(Q.reshape(Q.shape[0], -1), 1))),
                  'max_resid_corr_med_pct': float(100 * np.nanmedian(mx)), 'max_resid_raw_med_pct': float(100 * np.nanmedian(mr))}))
