import sys, asdf
for p in sys.argv[1:]:
    with asdf.open(p, lazy_load=True, memmap=False) as af:
        r = af['roman']; m = r['meta']
        print(p.split('/')[-1], r['data'].shape, r['data'].dtype)
        ex = m['exposure']
        print('  ma', ex.get('ma_table_name'), ex.get('nresultants'), 'frame', ex.get('frame_time'), 'read_pattern', ex.get('read_pattern') if p.endswith('3001_0001_wfi01_dark_uncal.asdf') else len(ex.get('read_pattern') or []))
        print('  rcs', dict(m.get('rcs', {})))
        print('  keys', [k for k in r.keys()])
