"""Core/wing split of the roman-lolo pixel fit. Runs `roman-lolo run` unchanged
(same argv), but wraps level_blocks so that each level's pixel block is also
fitted in three classes by distance to the nearest local maximum of lamp-off:
peak (0), ring1 (<1.5 px), outer (>=1.5 px). A true count-rate non-linearity
gives the same alpha in every class; a PSF width change gives peak << ring1 < outer
(synthetic, s = +1e-3: -10.4 / +2.2 / +4.5 % per 4.4 dex).
Writes OUT_DIR/core_wing/<set>_sca<NN>.jsonl.
usage: python scripts/lolo34/core_wing_split.py <roman-lolo run args...>"""
import json, os, sys
import numpy as np
from scipy import ndimage as ndi
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import roman_lolo_fit as L
out_dir = sys.argv[sys.argv.index('--out-dir') + 1]
os.makedirs(f'{out_dir}/core_wing', exist_ok=True)
_orig = L.level_blocks
CTX = {}

def wrapped(off, on, p, rng, **kw):
    lv = _orig(off, on, p, rng, **kw)
    if p.off_exposure not in (None, 'both') or p.recenter != 'none':
        return lv
    b = lv['pixel']; sky = lv['info']['sky_off']
    img = np.nan_to_num(off.data, nan=-1e9)
    pk = (img == ndi.maximum_filter(img, 3)) & (img - sky > 3 * np.nanmedian(off.err))
    dist = ndi.distance_transform_edt(~pk)[b['sy'], b['sx']]
    rec = dict(set=CTX.get('set'), sca=CTX.get('sca'), counts=on.counts,
               P_med=lv['info']['P_median'], sky=sky)
    for name, m in (('all', np.ones(len(dist), bool)), ('peak', dist == 0),
                    ('ring1', (dist > 0) & (dist < 1.5)), ('outer', dist >= 1.5)):
        sub = {**b, **{k: b[k][m] for k in ('S', 'P', 'D', 'sig')}}
        f = L.fit_lolo([sub], s_cal=p.s_cal, clip=p.clip)
        rec[name] = dict(n=int(m.sum()), crnl=f['crnl_pct_4p4dex'], err=f['crnl_pct_4p4dex_err'],
                         k=f['k'][0], S_med=float(np.median(b['S'][m])))
    with open(f'{out_dir}/core_wing/{CTX["set"]}_sca{CTX["sca"]:02d}.jsonl', 'a') as fh:
        fh.write(json.dumps(rec) + '\n')
    L._log(f'  core/wing {on.counts}: ' + ' '.join(f'{n} {rec[n]["crnl"]:+.2f}' for n in ('all', 'peak', 'ring1', 'outer')))
    return lv

L.level_blocks = wrapped
_au = L.analyse_unit
def au(lset, sca, *a, **k):
    CTX.update(set=lset.label, sca=sca)
    return _au(lset, sca, *a, **k)
L.analyse_unit = au
L.main(['run'] + sys.argv[1:])
