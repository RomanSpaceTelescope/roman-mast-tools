"""Write one L2 file whose single data layer is data + dumo (no jump handling).

Usage: python make_data_plus_dumo.py IN_cal.asdf OUT_cal.asdf
Input is only read. The output is a plain ASDF tree: the input's tree with
roman.data = float32(data + dumo) and no roman.dumo. Written with raw asdf
because roman_datamodels requires a dumo layer on save (schema).
"""
import sys
import numpy as np
import asdf

src, dst = sys.argv[1], sys.argv[2]
with asdf.open(src, lazy_load=False, copy_arrays=True) as af:
    tree = {k: v for k, v in af.tree.items()}
    rm = tree['roman']
    data = np.asarray(rm['data'], dtype=np.float64)
    dumo = np.asarray(rm['dumo'], dtype=np.float64)
    print(f'data: shape {data.shape} finite {np.isfinite(data).sum()}')
    print(f'dumo: finite {np.isfinite(dumo).sum()}  min {np.nanmin(dumo):.4g} max {np.nanmax(dumo):.4g}')
    total = (data + dumo).astype(np.float32)
    rm = dict(rm)
    rm['data'] = total
    del rm['dumo']
    rm['meta'] = dict(rm['meta'])
    rm['meta']['filename'] = dst.split('/')[-1]
    tree['roman'] = rm
    out = asdf.AsdfFile(tree)
    out.write_to(dst)
print('wrote', dst)
