"""1085 Vega: cache data+dq of the SCA that holds Vega, for every exposure.
Vega's SCA = the visit number (visit 016 -> WFI16); checked by the saturated
core size, else every SCA is scanned. Usage: python fetch.py CACHE_DIR [TASK NTASK]"""
import os, sys, json, re, numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import roman_mast, roman_psf_grating as g

cache = sys.argv[1]
task, ntask = (int(sys.argv[2]), int(sys.argv[3])) if len(sys.argv) > 3 else (0, 1)
os.makedirs(cache, exist_ok=True)
VISITS = [f'01085030{p:02d}001{v:03d}001' for p in (5, 6, 7, 8, 19, 20) for v in range(1, 19)]
FILT = {5: 'f062', 6: 'f062', 7: 'f087', 8: 'f087', 19: 'f146', 20: 'f146'}
m = roman_mast.connect()
for i, vis in enumerate(VISITS):
    if i % ntask != task:
        continue
    p, v = int(vis[8:10]), int(vis[13:16])
    out = os.path.join(cache, f'{vis}_{FILT[p]}.json')
    if os.path.exists(out):
        continue
    order = [v] + [s for s in range(1, 19) if s != v]
    for sca in order:
        fn = f'r{vis}_0001_wfi{sca:02d}_{FILT[p]}_cal.asdf'
        try:
            data, dq, filt = g.read_arrays(m, fn)
        except Exception as e:
            print(fn, 'FAILED', e, flush=True); continue
        st = g.find_saturated(dq)
        nsat = st[0][2] if st else 0
        print(fn, 'nsat', nsat, flush=True)
        if nsat > 2000:
            base = os.path.join(cache, f'{vis}_{FILT[p]}_wfi{sca:02d}')
            np.save(base + '_data.npy', data); np.save(base + '_dq.npy', dq)
            json.dump({'visit': vis, 'filter': filt, 'sca': sca, 'y': st[0][0], 'x': st[0][1],
                       'n_sat': nsat, 'file': fn}, open(out, 'w'))
            break
