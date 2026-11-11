"""Photon-transfer statistics of 1027 pass-18 flat pairs for one SCA
(notes/gain_from_flats_formalism_2026-11-04.md §2-5).

python -I notes/work_gain/gain_sca.py OUT_DIR SCA [--visit 0102701018001] [--scratch DIR]

Pairs: flat obs 003-014, exposures (2,3) and (4,5) (exposure 1 left out: first after the
LED change); dark pair = obs 001 exposures (2,3), first 19 reads. Each file is downloaded
to scratch, used, deleted (the next pair downloads while one is processed).

Per pair, read k (single-frame resultants, t_k from read_pattern x frame_time):
  S_k = R_k - R_0 per exposure, delta_k = S_k^A - S_k^B, mean m_k = <(S^A + S^B)/2>
  region = 128-col readout channel x 1024-row band (science pixels; 32 x 4 = 128 regions)
  mask: |delta_last - med| > 6 MAD, S_last outside 0.5-1.5 x region median (flats only)
  C_k(dy, dx) = 1/2 <x(p) x(p + d)>, x = delta_k - region mean, |dy|,|dx| <= 2
Writes OUT_DIR/sca_NN/stats.npz: m, C (pair, k, region, 13 offsets), n, t, led, names.
"""
import argparse, os, sys, time
from concurrent.futures import ThreadPoolExecutor

import asdf
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))

NB, NC = 4, 32
OFFS = [(0, 0), (0, 1), (0, 2)] + [(1, dx) for dx in range(-2, 3)] + [(2, dx) for dx in range(-2, 3)]
NREAD = 19


def labels():
    r = np.arange(4, 4092) // 1024
    c = np.arange(4, 4092) // 128
    return (r[:, None] * NC + c[None, :]).astype(np.int32)


LAB = labels()


def load(path):
    with asdf.open(path, lazy_load=True, memmap=False) as af:
        r = af['roman']
        d = np.asarray(r['data'][:NREAD, 4:4092, 4:4092])
        ex = r['meta']['exposure']
        rp = ex['read_pattern'][:NREAD]
        t = np.array([np.mean(g) for g in rp]) * float(ex['frame_time'])
        led = str(r['meta']['rcs']['led']) if r['meta']['rcs']['active'] else 'off'
    return d, t, led


def rstat(v, w, nreg=NB * NC):
    n = np.bincount(LAB.ravel(), w.ravel(), nreg)
    return np.bincount(LAB.ravel(), (v * w).ravel(), nreg) / np.maximum(n, 1), n


def region_median(v, w):
    out = np.full(NB * NC, np.nan)
    for b in range(NB):
        for c in range(NC):
            sl = (slice(b * 1024 - (4 if b else 0), (b + 1) * 1024 - 4),
                  slice(max(c * 128 - 4, 0), (c + 1) * 128 - 4))
            vv = v[sl][w[sl] > 0]
            if vv.size:
                out[b * NC + c] = np.median(vv)
    return out


def pair_stats(A, B, flat):
    last = NREAD - 1
    SA = A[last].astype(np.float32) - A[0]
    SB = B[last].astype(np.float32) - B[0]
    w = np.ones(SA.shape, np.float32)
    d = SA - SB
    med = region_median(d, w)[LAB]
    mad = 1.4826 * region_median(np.abs(d - med), w)[LAB]
    w[np.abs(d - med) > 6 * mad] = 0
    if flat:
        for S in (SA, SB):
            rm = region_median(S, w)[LAB]
            w[(S < 0.5 * rm) | (S > 1.5 * rm)] = 0
    del SA, SB, d, med, mad
    nk = NREAD - 1
    m = np.zeros((nk, NB * NC)); C = np.zeros((nk, NB * NC, len(OFFS))); n = np.zeros((nk, NB * NC, len(OFFS)))
    A0 = A[0].astype(np.float32); B0 = B[0].astype(np.float32)
    ny, nx = w.shape
    for k in range(1, NREAD):
        sa = A[k].astype(np.float32) - A0
        sb = B[k].astype(np.float32) - B0
        m[k - 1], _ = rstat(0.5 * (sa + sb), w)
        x = sa - sb
        mu, _ = rstat(x, w)
        x = (x - mu[LAB]) * w
        del sa, sb
        for j, (dy, dx) in enumerate(OFFS):
            y0, y1 = 0, ny - dy
            x0, x1 = max(0, -dx), nx - max(0, dx)
            p = x[y0:y1, x0:x1] * x[y0 + dy:y1 + dy, x0 + dx:x1 + dx]
            q = w[y0:y1, x0:x1] * w[y0 + dy:y1 + dy, x0 + dx:x1 + dx]
            lab = LAB[y0:y1, x0:x1].ravel()
            n[k - 1, :, j] = np.bincount(lab, q.ravel(), NB * NC)
            C[k - 1, :, j] = 0.5 * np.bincount(lab, p.ravel().astype(np.float64), NB * NC) / np.maximum(n[k - 1, :, j], 1)
    return m, C, n, float(w.mean())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('out')
    ap.add_argument('sca', type=int)
    ap.add_argument('--visit', default='0102701018001')
    ap.add_argument('--scratch', default=os.environ.get('TMPDIR', '/tmp'))
    a = ap.parse_args()
    import roman_mast, roman_l1_batch
    miss = roman_mast.connect()
    fsn = lambda o, e: f'r{a.visit}{o:03d}001_{e:04d}_wfi{a.sca:02d}_dark_uncal.asdf'
    pairs = [(fsn(1, 2), fsn(1, 3))] + [(fsn(o, e), fsn(o, e + 1)) for o in range(3, 15) for e in (2, 4)]
    scratch = os.path.join(a.scratch, f'gain_sca{a.sca:02d}_{os.getpid()}')
    os.makedirs(scratch, exist_ok=True)
    out = os.path.join(a.out, f'sca_{a.sca:02d}')
    os.makedirs(out, exist_ok=True)

    def fetch(pr):
        return [roman_l1_batch._download(miss, f, scratch) for f in pr]

    res = dict(m=[], C=[], n=[], good=[], led=[], names=[])
    t_ref = None
    with ThreadPoolExecutor(1) as ex:
        fut = ex.submit(fetch, pairs[0])
        for i, pr in enumerate(pairs):
            paths = fut.result()
            if i + 1 < len(pairs):
                fut = ex.submit(fetch, pairs[i + 1])
            t0 = time.time()
            (A, t, led), (B, tb, _) = load(paths[0]), load(paths[1])
            for p in paths:
                os.remove(p)
            if not np.allclose(t, tb):
                print('read times differ', pr, flush=True)
            t_ref = t if t_ref is None else t_ref
            m, C, n, good = pair_stats(A, B, led != 'off')
            del A, B
            for k, v in zip(('m', 'C', 'n', 'good', 'led', 'names'), (m, C, n, good, led, pr[0][:26])):
                res[k].append(v)
            print(f'{pr[0][:26]} led {led} good {good:.4f} m_last {np.nanmedian(m[-1]):.0f} '
                  f'v00 {np.nanmedian(C[-1, :, 0]):.0f} ({time.time() - t0:.0f} s)', flush=True)
    np.savez_compressed(os.path.join(out, 'stats.npz'), m=np.array(res['m']), C=np.array(res['C']),
                        n=np.array(res['n']), good=np.array(res['good']), led=np.array(res['led']),
                        names=np.array(res['names']), t=t_ref, offs=np.array(OFFS))
    os.rmdir(scratch)
    print('wrote', out)


if __name__ == '__main__':
    main()
