import pandas as pd, numpy as np, sys
d=pd.read_csv(sys.argv[1]); d=d[d.kind=='point']
d['visit']=d.exp_label.str[:19]
col='flux_aper_dumo'; x=d[(d[col]>0)&(d[col]/d[col+'_err']>100)].copy()
x['m']=-2.5e3*np.log10(x[col]); k=['visit','roman_source_id']
x=x[x.groupby(k).m.transform('size')==4]
x['dm']=x.m-x.groupby(k).m.transform('mean')
# star-level: fit dm = a_sca + b_sca*(y-2044)/1000 + c_sca*(x-2044)/1000 per filter
for f,g in x.groupby('filter'):
    out=[]
    for s,h in g.groupby('sca'):
        A=np.c_[np.ones(len(h)),(h.y-2044)/1000,(h.x-2044)/1000]
        c,*_=np.linalg.lstsq(A,h.dm,rcond=None); res=h.dm-A@c
        out.append((s,len(h),*c.round(1),round(1.4826*np.median(abs(res-np.median(res))),1)))
    t=pd.DataFrame(out,columns=['sca','n','a','dy_per1k','dx_per1k','rstd_after']);print(f);print(t.to_string(index=False))
    print(' raw rstd', round(1.4826*np.median(abs(g.dm-g.dm.median())),1))
