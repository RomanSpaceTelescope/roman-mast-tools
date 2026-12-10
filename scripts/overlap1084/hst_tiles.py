"""HST in the 1084 box via small tiles (one big CAOM box query hangs > 50 min)."""
import numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
from astroquery.mast import Observations
D='/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/analysis/overlap/'
c=pd.read_csv(D+'filter_coverage_cells.csv'); good=set(zip(c.i[c.n>=2],c.j[c.n>=2]))
rows=[]
for r0 in np.arange(261.0,267.4,0.8):
    for d0 in np.arange(72.2,73.9,0.34):
        try: t=Observations.query_criteria(obs_collection='HST',s_ra=[r0,r0+0.8],s_dec=[d0,d0+0.34])
        except Exception as e: print(r0,d0,'ERR',type(e).__name__,flush=True); continue
        if len(t): rows.append(t[['instrument_name','filters','target_name','s_ra','s_dec','t_exptime','proposal_id','obs_id','dataproduct_type']].to_pandas())
d=pd.concat(rows).drop_duplicates('obs_id')
i=((d.s_ra-264)*np.cos(np.radians(73.1))/0.04).round().astype(int); j=((d.s_dec-73.1)/0.04).round().astype(int)
d['in_multifilter']=[(a,b) in good for a,b in zip(i,j)]
d.to_csv(D+'mast_box_HST.csv',index=False)
print(len(d),'HST rows;',d.in_multifilter.sum(),'in >=2-filter area')
print(d[d.in_multifilter].groupby(['instrument_name','proposal_id','target_name']).agg(n=('obs_id','size'),filt=('filters',lambda x:','.join(sorted(set(map(str,x))))[:50]),texp_s=('t_exptime','sum'),ra=('s_ra','mean'),dec=('s_dec','mean')).to_string())
