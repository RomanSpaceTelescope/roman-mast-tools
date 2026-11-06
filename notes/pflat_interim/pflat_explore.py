"""Interim RCS P-flats (CAR-94, from 1027) vs the CRDS flats 1061 used and the star L-flat (1059).
R = CRDS / interim = what multiplies the L2 image in the swap. Per filter x SCA: level and large-scale shape of R
(the L-flat's own degree-4 Legendre fit) vs 1/S from the stars, small-scale rms. Usage: [PASS] [FILTER ...]"""
import sys, os, json, csv, numpy as np
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, '/efs/roman_shared/mrizzo/roman-mast-tools')
import roman_lflat as rl
from roman_crowdphot import crds_file
PASS = sys.argv[1] if len(sys.argv) > 1 else '17'
FILTS = sys.argv[2:] or ['F062', 'F106', 'F158']
IF = '/mnt/roman-s3-romcom/activities/CAR-94-Science-Monitor/interim_refflats'
LF = '/mnt/roman-science-east-2/mrizzo/lflat/master_1059_20261030'
OUT = '/mnt/roman-science-east-2/mrizzo/scratch3/pflat_interim'; os.makedirs(OUT, exist_ok=True)
fmap = json.load(open(os.path.join(os.path.dirname(__file__), 'flatmap_01061.json')))['01061']
def one(filt, sca, meta):
    base, bdq = rl.read_flat(crds_file(list(fmap[f'{filt.lower()}_{sca:02d}'])[0]))
    P, pdq = rl.read_flat(f'{IF}/roman_flat_wfi{sca:02d}_{filt}_pass{PASS}.asdf')
    dq = (bdq if bdq is not None else 0) | (pdq if pdq is not None else 0)
    good = np.isfinite(base) & np.isfinite(P) & (base > 0) & (P > 0) & (dq == 0)
    R = np.where(good, base / np.where(good, P, 1), np.nan).astype(np.float32)
    LSR = rl.large_scale(np.where(good, R, 1), int(meta['degree']), (~good).astype(np.uint8))
    S = rl.lflat_full(meta, sca); invS = 1 / S
    hf = R / LSR
    k = good[::8, ::8]
    lvl_R, lvl_S = np.median(LSR[::8, ::8]), np.median(invS[::8, ::8])
    shp = (LSR / lvl_R) / (invS / lvl_S)
    row = dict(filter=filt, sca=sca, base=list(fmap[f'{filt.lower()}_{sca:02d}'])[0], pflat_level=float(np.median(P[good][::64])),
               R_level=float(lvl_R), invS_level=float(lvl_S),
               R_ls_range_pct=float(100*(np.ptp(LSR[::8, ::8]) / lvl_R)), invS_range_pct=float(100*np.ptp(invS[::8, ::8]) / lvl_S),
               shape_resid_rms_pct=float(100*np.std(shp[::8, ::8])), hf_rstd_pct=float(100*rl._rstd(hf[::8, ::8][k])),
               bad_frac=float(1 - good.mean()))
    np.savez_compressed(f'{OUT}/R_{filt}_sca{sca:02d}_pass{PASS}.npz', LSR8=LSR[::8, ::8], invS8=invS[::8, ::8],
                        R8=np.nanmedian(R.reshape(511, 8, 511, 8), axis=(1, 3)))
    print(json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in row.items()}), flush=True)
    return row
rows = []
for filt in FILTS:
    meta = rl.load_lflat(f'{LF}/lflat_{filt}.json')
    with ThreadPoolExecutor(6) as ex:
        rows += list(ex.map(lambda s: one(filt, s, meta), range(1, 19)))
with open(f'{OUT}/pflat_vs_lflat_pass{PASS}.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
