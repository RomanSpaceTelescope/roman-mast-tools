"""Optical elements, titles, types, sky position per PID (WFI01 only -> one row per exposure)."""
import os, sys, collections, numpy as np
from astroquery.mast import MastMissions
m=MastMissions(mission='roman'); m.login(token=os.environ['MAST_API_TOKEN'])
cols=['optical_element','program_title','exposure_type','ra','dec']
for p in map(int, sys.argv[1:]):
    r=None
    for pt in ('l2', None):
        kw=dict(program=p, detector='WFI01', select_cols=cols, limit=5000)
        if pt: kw['product_type']=pt
        try: r=m.query_criteria(**kw)
        except Exception as e: print(p,'ERR',pt,e); r=None
        if r is not None and len(r): break
    if r is None or not len(r): print(p,'EMPTY',flush=True); continue
    c=lambda k: {str(a):b for a,b in collections.Counter(r[k]).most_common(4)}
    ra=np.array(r['ra'],float); de=np.array(r['dec'],float)
    print(p,len(r),'ELEM',c('optical_element'),'TITLE',c('program_title'),'TYPE',c('exposure_type'),
          'RADEC',round(np.nanmedian(ra),2),round(np.nanmedian(de),2),flush=True)
