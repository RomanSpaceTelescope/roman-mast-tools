"""SCA footprints (sky corners) of WFI exposures from *_<element>_wcs.asdf (wcsinfo.s_region).
usage: python prism_footprints.py WCS_DIR OUT_CSV [ELEMENT=prism]  (element: prism, grism, f158, ...)"""
import glob, sys, re, warnings, asdf, numpy as np, pandas as pd
warnings.simplefilter('ignore'); rows = []
EL = sys.argv[3].lower() if len(sys.argv) > 3 else 'prism'
for f in sorted(glob.glob(sys.argv[1] + f'/**/*_{EL}_wcs.asdf', recursive=True)):
    m = re.search(r'r(\d{19})_(\d{4})_wfi(\d\d)', f)
    with asdf.open(f, lazy_load=False) as af:
        v = np.array(af['roman']['meta']['wcsinfo']['s_region'].split()[2:], float)  # 'POLYGON ICRS ra dec ...'
        r, d = v[0::2], v[1::2]
    rows.append(dict(program=int(m[1][1:5]), element=EL.upper(), visit_id=m[1], exposure=int(m[2]), sca=int(m[3]), **{f'ra{i}': r[i] for i in range(4)}, **{f'dec{i}': d[i] for i in range(4)}))
pd.DataFrame(rows).to_csv(sys.argv[2], index=False); print(len(rows), 'footprints ->', sys.argv[2])
