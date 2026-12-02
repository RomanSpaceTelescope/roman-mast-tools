"""Superpixel median of a _cal.asdf slope image (good pixels only) -> npz. usage: cal_superpix.py CAL OUT_NPZ [SPX=128]"""
import sys, numpy as np, roman_datamodels as rdm
cal, out = sys.argv[1:3]; S = int(sys.argv[3]) if len(sys.argv) > 3 else 128
with rdm.open(cal) as m:
    d = np.asarray(m.data, np.float32); dq = np.asarray(m.dq)
    meta = dict(texp=float(m.meta.exposure.exposure_time), counts=int(m.meta.rcs.counts), led=str(m.meta.rcs.led),
                lin=str(m.meta.ref_file.linearity), ma=str(m.meta.exposure.ma_table_name), nres=len(m.meta.exposure.read_pattern))
d[(dq & 1) > 0] = np.nan
if d.shape[0] == 4088:      # L2 has no 4 px reference border: back onto the 4096 grid of the diffs
    d = np.pad(d, 4, constant_values=np.nan)
n = d.shape[0] // S
med = np.nanmedian(d.reshape(n, S, n, S).transpose(0, 2, 1, 3).reshape(n, n, -1), -1)
np.savez(out, rate=med, **meta); print(out, f"median {np.nanmedian(med):.2f} DN/s", meta)
