"""Quick naive photon transfer on pairs of single-frame-resultant L1 flats.
python -I notes/work_gain/ptc_quick.py OUT.csv A1 B1 [A2 B2 ...]
Per pair, science pixels 4:4092, region = 128-px channel x central rows 1024:3072.
S_k = R_k - R_0 (k = 1..), delta = S^A - S^B; mean, 1/2 var (5-sigma clipped);
gain_naive = mean / (1/2 var - read term), read term from k=1 pair differences extrapolation
(fit 1/2 var = a + mean/g over k). No linearity, no IPC correction."""
import csv, sys
import asdf
import numpy as np

def reads(p):
    with asdf.open(p, lazy_load=True, memmap=False) as af:
        d = np.asarray(af['roman']['data'][:, 1024:3072, 4:4092], dtype=np.float32)
        led = af['roman']['meta']['rcs']['led']
    return d, led

def clipvar(x):
    x = x[np.isfinite(x)]
    for _ in range(3):
        m, s = np.median(x), 1.4826 * np.median(np.abs(x - np.median(x)))
        x = x[np.abs(x - m) < 5 * s]
    return x.var(), x.size

rows = []
files = sys.argv[2:]
for a, b in zip(files[::2], files[1::2]):
    A, led = reads(a); B, _ = reads(b)
    for ch in range(32):
        sl = slice(ch * 128 - (4 if ch else 0) if False else ch * 128, (ch + 1) * 128 - (8 if ch == 31 else 0))
        ms, vs = [], []
        for k in range(1, A.shape[0]):
            sa = A[k, :, sl] - A[0, :, sl]; sb = B[k, :, sl] - B[0, :, sl]
            m = 0.5 * np.median(sa + sb); v, n = clipvar(sa - sb)
            ms.append(m); vs.append(0.5 * v)
        ms, vs = np.array(ms), np.array(vs)
        c = np.polyfit(ms, vs, 1)
        q = np.polyfit(ms, vs, 2)
        rows.append(dict(pair=a.split('/')[-1][:25], led=led, channel=ch, max_dn=round(ms[-1], 1),
                         read_var=round(c[1], 2), gain_lin=round(1 / c[0], 4), gain_quad0=round(1 / q[1], 4),
                         curv=f'{q[0]:.3e}'))
    print(rows[-1], flush=True)
with open(sys.argv[1], 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
