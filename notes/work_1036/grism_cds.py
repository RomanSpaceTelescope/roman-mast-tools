"""Program 1036 GRISM L1 ramps: download from MAST, CDS = last - second resultant.

python grism_cds.py OUT_ROOT [--scas 1,2] [--exposures N] [--list]
Uncal -> OUT_ROOT/01036/l1/<exp_label>/, CDS -> OUT_ROOT/01036/grism_cds/<exp_label>/.
"""
import argparse, os, re, sys
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..'))
import roman_mast
from roman_mast import _query_criteria_paginated
from roman_l1_batch import _download


def cds(path, out_path):
    import asdf
    from astropy.io import fits
    with asdf.open(path, lazy_load=True, memmap=False) as af:
        r = af.tree['roman']
        data = r['data']                     # (n_resultants, 4096, 4096) DN
        n = data.shape[0]
        last = np.asarray(data[-1], dtype=np.float32)
        second = np.asarray(data[1], dtype=np.float32)
        img = last - second
        meta = r['meta']
        ma = meta['exposure'].get('read_pattern')
        ft = float(meta['exposure'].get('frame_time', np.nan))
        # resultant times: mean frame index of each resultant x frame time
        dt = np.nan
        if ma is not None:
            t = [np.mean(g) * ft for g in ma]
            dt = t[-1] - t[1]
    hdr = fits.Header()
    hdr['SRCFILE'] = os.path.basename(path)
    hdr['NRESULT'] = n
    hdr['CDS'] = (f'resultant {n - 1} - resultant 1 (0-based)', '')
    hdr['DT_S'] = (dt, 'time between the two resultants [s]')
    hdr['BUNIT'] = 'DN'
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    fits.HDUList([fits.PrimaryHDU(img, hdr),
                  fits.ImageHDU((img / dt).astype(np.float32), name='RATE')]
                 ).writeto(out_path + '.tmp', overwrite=True, output_verify='silentfix')
    os.replace(out_path + '.tmp', out_path)
    return n, dt, float(np.nanmedian(img[4:-4, 4:-4]))


def main():
    p = argparse.ArgumentParser()
    p.add_argument('out_root')
    p.add_argument('--scas', default=None)
    p.add_argument('--exposures', type=int, default=None, help='first N grism exposures')
    p.add_argument('--list', action='store_true')
    a = p.parse_args()
    m = roman_mast.connect()
    rows = _query_criteria_paginated(
        m, {'program': 1036, 'product_type': 'UNCAL', 'optical_element': 'GRISM'},
        select_cols=['fileSetName', 'exposure_start_time'])
    scas = {int(s) for s in a.scas.split(',')} if a.scas else None
    items = []
    for r in rows:
        fsn = str(r['fileSetName'])
        g = re.match(r'r(\d{19})_(\d{4})_wfi(\d\d)_grism', fsn)
        if scas and int(g.group(3)) not in scas:
            continue
        items.append((g.group(1), int(g.group(2)), int(g.group(3)), fsn))
    items.sort()
    exps = sorted({(v, e) for v, e, _, _ in items})
    if a.exposures:
        exps = exps[:a.exposures]
        items = [i for i in items if (i[0], i[1]) in exps]
    print(f'{len(exps)} grism exposures, {len(items)} SCA files', flush=True)
    for v, e, s, fsn in items:
        label = f'{v}_{e:04d}_grism'
        if a.list:
            print(label, s); continue
        l1_dir = os.path.join(a.out_root, '01036', 'l1', label)
        out = os.path.join(a.out_root, '01036', 'grism_cds', label, f'{fsn}_cds.fits')
        if os.path.exists(out):
            print('done', out, flush=True); continue
        f = os.path.join(l1_dir, f'{fsn}_uncal.asdf')
        if not os.path.exists(f):
            f = _download(m, f'{fsn}_uncal.asdf', l1_dir)
        n, dt, med = cds(f, out)
        print(f'{label} sca{s:02d}: {n} resultants, dt={dt:.1f}s, median CDS={med:.1f} DN',
              flush=True)


if __name__ == '__main__':
    main()
