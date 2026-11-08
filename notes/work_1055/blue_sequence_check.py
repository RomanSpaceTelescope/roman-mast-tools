import pandas as pd, numpy as np
from scipy.spatial import cKDTree
X='/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/cmd_sca02/obs3_2026-11-06'
e=pd.read_csv(f'{X}/export/01055_sca02_clean_export.csv',low_memory=False); g=pd.read_csv(f'{X}/export/01055_sca02_cmd_groups.csv')
e=e.merge(g[['roman_source_id','group']],on='roman_source_id')
m=e.f146_mag; c=e.f087_mag-e.f213_mag
r=e[e.group=='main sequence']; rid=(r.f087_mag-r.f213_mag).groupby(np.floor(r.f146_mag/0.25)).median()
e['d']=c-rid.reindex(np.floor(m/0.25)).values
blue=(e.group=='other')&(m>20.8)&(m<23.2)&(e.d<-0.12)&(e.d>-0.6)
ms=(e.group=='main sequence')&(m>20.8)&(m<23.2)
a=pd.read_csv(f'{X}/clean_forced/01055_sca02_catalog_flags.csv.gz',usecols=['roman_source_id','ra','dec','class','f087_nobs','f146_nobs','f158_nobs','f213_nobs','f087_mag','f213_mag'])
dec0=np.radians(a.dec.median()); xy=lambda d: np.column_stack([d.ra.values*np.cos(dec0)*3600, d.dec.values*3600])
t=cKDTree(xy(a))
for nm,s in (('blue',blue),('MS',ms)):
    k=e[s]; P=xy(k)
    res=[]
    for i,p in enumerate(P):
        idx=[j for j in t.query_ball_point(p,0.35) if a.roman_source_id.iat[j]!=k.roman_source_id.iat[i]]
        res.append(idx)
    n=np.array([len(v) for v in res])
    only213=np.array([any((a.f213_nobs.iat[j]>0) and (a.f087_nobs.iat[j]==0) for j in v) for v in res])
    anyf213=np.array([any(a.f213_nobs.iat[j]>0 for j in v) for v in res])
    print(f'{nm}: n={len(k)}  neighbour within 0.35": {np.mean(n>0):.2f}  with F213 detections: {anyf213.mean():.2f}  F213-only neighbour: {only213.mean():.2f}')
    # separation of nearest neighbour
    dd,_=t.query(P,k=2); print('   nearest other source sep median %.2f"'%np.median(dd[:,1]), ' frac < 0.2": %.2f'%np.mean(dd[:,1]<0.2))

# colour offset vs distance from the M13 centre (Harris: 250.42346, 36.46131)
ra0, de0 = 250.42346, 36.46131
e['r'] = np.hypot((e.ra - ra0) * np.cos(np.radians(de0)), e.dec - de0) * 3600
sel = (m > 20.8) & (m < 23.2) & e.group.isin(['main sequence', 'other', 'binary / red of MS'])
for col in (('f087', 'f146'), ('f146', 'f158'), ('f158', 'f213'), ('f087', 'f213')):
    cc = e[col[0] + '_mag'] - e[col[1] + '_mag']
    rr = cc[ms].groupby(np.floor(m[ms] / 0.25)).median()
    dd = (cc - rr.reindex(np.floor(m / 0.25)).values)[sel]
    out = dd.groupby(pd.cut(e.r[sel], [0, 60, 90, 120, 150, 200, 300, 600])).agg(
        ['count', 'median', lambda v: (v < -0.12).mean()])
    out.columns = ['n', 'median offset', 'frac < -0.12']
    print(col); print(out.round(3).T.to_string())
print('blue-side stars by radius:', pd.cut(e.r[blue], [0, 60, 90, 120, 150, 200, 300, 600]).value_counts().sort_index().to_dict())
print('MS radius range:', np.percentile(e.r[ms], [1, 50, 99]).round(0))
