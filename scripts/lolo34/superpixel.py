"""CRNL per superpixel: roman-lolo's own estimator (level_blocks + fit_lolo, 3-dither
pedestal) restricted to stars / pixels in each G x G superpixel of one (pointing, SCA).
usage: python scripts/lolo34/superpixel.py RUN_DIR PEDREF_DIR OUT_DIR TASK  (TASK=(p-1)*18+sca-1)"""
import os, sys, json
import numpy as np, pandas as pd
sys.path.insert(0, os.getcwd())
import roman_lolo_fit as L

run, pref, od, task = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
p_, sca = task // 18 + 1, task % 18 + 1
G = 4; SP = 4088 // G
LEV = [int(c) for c in os.environ.get('LOLO_COUNTS', '60,300,600,1200,3000').split(',')]
REF = os.environ.get('LOLO_REF_DIR', run.replace('lolo34', 'lolo34_pedref'))
c44 = lambda a: 100 * (10 ** (4.4 * (a - 1)) - 1)
infos = L.read_inventory(f'{run}/lolo_files.csv')
ls = {s.label: s for s in L.find_sets(infos)}[f'0102406034001002001_f106_p{p_}']
p = L.Params(pedestal_shape_file=f'{pref}/lamp_shape_F106_LED3_sca{{sca}}.fits', star_residuals=False)
off_files = ls.exposures(ls.off_visit, sca)
off = L.load_obs(off_files, None, keep_pair=True, image='data')
ons = []
for v in ls.on_visits:
    fl = ls.exposures(v, sca)
    if len(fl) < 2 or fl[0].counts not in LEV: continue
    ons.append(L.load_obs(fl, None, keep_pair=True, image='data'))
sat_dq = ons[int(np.argmax([o.counts for o in ons]))].dq
from astropy.io import fits
with fits.open(p.pedestal_shape_file.format(sca=f'{sca:02d}')) as hl:
    cnts = [int(c) for c in str(hl['LEVEL_SHAPES'].header['LEVELS']).split(',')]
    cub = np.asarray(hl['LEVEL_SHAPES'].data, float)
shapes = {}
for i, c in enumerate(cnts):
    up = L._cells_to_full(cub[i], (4088, 4088)); shapes[c] = (up / np.float32(np.nanmedian(up[up > 0])), np.nan)
rng = np.random.default_rng(p.seed)
blocks = {'star': [], 'pixel': []}
for on in ons:
    lv = L.level_blocks(off, on, p, rng, sat_dq=sat_dq, pedestal_shape=shapes[on.counts])
    for m in blocks: blocks[m].append(lv[m])
    del lv
del off, ons

def sub(b, m):
    out = {k: (v[m] if isinstance(v, np.ndarray) and len(v) == len(m) else v) for k, v in b.items()}
    return out

rows = []
ref = json.load(open(f'{REF}/0102406034001002001_f106_p{p_}/sca_{sca:02d}/fit.json'))
for m in ('star', 'pixel'):
    f = L.fit_lolo(blocks[m], s_cal=p.s_cal, clip=p.clip)
    rows.append(dict(p=p_, sca=sca, mode=m, gy=-1, gx=-1, n=int(sum(len(b['D']) for b in blocks[m])),
                     alpha=f['alpha'], err=f['alpha_err'], chi2r=f['chi2r'], ref_alpha=ref['joint'][m]['alpha']))
    for gy in range(G):
        for gx in range(G):
            bb = []
            for b in blocks[m]:
                k = (b['sy'] // SP == gy) & (b['sx'] // SP == gx)
                bb.append(sub(b, k))
            n = sum(len(b['D']) for b in bb)
            if min(len(b['D']) for b in bb) < 20:
                rows.append(dict(p=p_, sca=sca, mode=m, gy=gy, gx=gx, n=n, alpha=np.nan, err=np.nan, chi2r=np.nan)); continue
            f = L.fit_lolo(bb, s_cal=p.s_cal, clip=p.clip)
            rows.append(dict(p=p_, sca=sca, mode=m, gy=gy, gx=gx, n=n, alpha=f['alpha'], err=f['alpha_err'], chi2r=f['chi2r']))
R = pd.DataFrame(rows); R['crnl'] = c44(R.alpha); R['crnl_err'] = 100 * np.log(10) * 4.4 * R.err
os.makedirs(od, exist_ok=True); R.to_csv(f'{od}/superpixel_p{p_}_sca{sca:02d}.csv', index=False)
w = R[R.gy == -1]; print(w[['mode', 'n', 'alpha', 'ref_alpha', 'err']].to_string(index=False))
print(R[R.gy >= 0].groupby('mode')[['n', 'crnl', 'crnl_err']].median().round(3).to_string())
