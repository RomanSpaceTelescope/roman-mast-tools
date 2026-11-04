import pandas as pd, numpy as np, sys
d=pd.read_csv(sys.argv[1]); d=d[d.kind=='point']
d['visit']=d.exp_label.str[:19]; d['exp']=d.exp_label.str[20:24].astype(int)
def rs(x): return 1.4826*np.nanmedian(np.abs(x-np.nanmedian(x)))
for col in ['flux_aper','flux_psf','flux_aper_dumo','flux_psf_dumo']:
    e=d[col+'_err']; f=d[col]; ok=(f>0)&(f/e>100)
    x=d[ok].copy(); x['m']=-2.5*np.log10(x[col]); x['me']=1.0857*x[col+'_err']/x[col]
    g=x.groupby(['visit','roman_source_id'])
    x['n']=g.m.transform('size'); x=x[x.n==4]
    x['dm']=(x.m-x.groupby(['visit','roman_source_id']).m.transform('mean'))*1000
    print(f'== {col}: stars-in-4 {x.roman_source_id.nunique()}, median err {1000*x.me.median():.1f} mmag')
    t=x.groupby(['filter','visit','exp']).dm.agg(['median','size',rs]).round(1); print(t.unstack('exp'))
    # remove per-exposure offset then scatter
    x['dm2']=x.dm-x.groupby('exp_label').dm.transform('median')
    print(' scatter after exp offsets (rstd, scaled sqrt(4/3)):', x.groupby('filter').dm2.apply(lambda v: rs(v)*np.sqrt(4/3)).round(1).to_dict(),
          ' expected:', (x.groupby('filter').me.median()*1000).round(1).to_dict())
    # per SCA offset of exp(1,2)-(3,4)
    x['half']=np.where(x.exp<=2,'12','34')
    s=x.groupby(['filter','sca','half']).dm.median().unstack('half'); s['diff']=s['12']-s['34']
    print(' per-SCA (12)-(34):', s.groupby('filter')['diff'].describe()[['mean','std','min','max']].round(1))
