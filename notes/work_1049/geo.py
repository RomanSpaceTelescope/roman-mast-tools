import pandas as pd, numpy as np, sys
d=pd.read_csv(sys.argv[1]); d=d[d.kind=='point']
d['visit']=d.exp_label.str[:19]; d['exp']=d.exp_label.str[20:24].astype(int)
col='flux_aper_dumo'; ok=(d[col]>0)&(d[col]/d[col+'_err']>100); x=d[ok].copy()
x['m']=-2.5*np.log10(x[col])
k=['visit','roman_source_id']; x['n']=x.groupby(k).m.transform('size'); x=x[x.n==4]
for c in ['m','x','y']: x['d'+c]=x[c]-x.groupby(k)[c].transform('mean')
x['dm']*=1000
print(x.groupby(['visit','exp'])[['dx','dy']].median().round(2))
# same SCA all 4?
print('stars same SCA in all 4:', (x.groupby(k).sca.transform('nunique')==1).mean())
# correlation of per-star dm pattern: residual vs within-visit, star mean positions -> spatial smoothness
x['dm2']=x.dm-x.groupby('exp_label').dm.transform('median')
# nearest-neighbour correlation of dm2 within same exp+sca
from scipy.spatial import cKDTree
r=[]
for (e,s),g in x.groupby(['exp_label','sca']):
    if len(g)<10: continue
    t=cKDTree(g[['x','y']].values); dd,ii=t.query(g[['x','y']].values,k=2)
    near=dd[:,1]<300; r.append(np.c_[g.dm2.values[near],g.dm2.values[ii[near,1]]])
r=np.vstack(r); print('NN(<300px) corr of residual:',np.corrcoef(r.T)[0,1].round(2), len(r))
# dependence on pixel phase
for c in ['x','y']:
    x['ph'+c]=(x[c]+0.5)%1
x['phr']=np.hypot(x.phx-0.5,x.phy-0.5)
print(x.groupby(pd.cut(x.phr,[0,.15,.3,.45,.71])).dm2.median().round(1))
print('dm2 vs fwhm/other cols?')
