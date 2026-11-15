"""Colleague-style plot (m_dither - <m> vs mag, colour = dither) before/after self-cal."""
import pandas as pd, numpy as np, sys, scipy.sparse as sp
from scipy.sparse.linalg import lsqr
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
d=pd.read_csv(sys.argv[1]); d=d[d.kind=='point']; out=sys.argv[2]
d['visit']=d.exp_label.str[:19]; d['exp']=d.exp_label.str[20:24].astype(int)
terms=lambda u,v:[u,v,u*u,u*v,v*v]
def rs(v): return 1.4826*np.median(abs(v-np.median(v)))
def corr(g):
    keep=np.ones(len(g),bool)
    for it in range(4):
        h=g[keep]; st=pd.factorize(h.key)[0]; ex=pd.factorize(h.exp_label)[0]; sc=h.sca.values-1
        n=len(h); base=st.max()+1+ex.max()+1
        u=(h.x.values-2044)/2044; v=(h.y.values-2044)/2044
        cols=[st,st.max()+1+ex,base+sc]+[base+18+sc*5+t for t in range(5)]
        vals=[np.ones(n)]*3+terms(u,v)
        A=sp.csr_matrix((np.concatenate(vals),(np.tile(np.arange(n),len(cols)),np.concatenate(cols))),shape=(n,base+18*6))
        sol=lsqr(A,h.m.values,damp=1e-4)[0]; r=h.m.values-A@sol
        keep[np.where(keep)[0][np.abs(r)>5*rs(r)]]=False
    # correction for all rows (flat + exposure term, not star)
    st=pd.factorize(g.key)[0]; ex=pd.Index(pd.factorize(h.exp_label)[1]).get_indexer(g.exp_label)
    smax=pd.factorize(h.key)[0].max()+1; base=smax+pd.factorize(h.exp_label)[0].max()+1; sc=g.sca.values-1
    u=(g.x.values-2044)/2044; v=(g.y.values-2044)/2044
    c=sol[smax+ex]+sol[base+sc]+sum(sol[base+18+sc*5+t]*a for t,a in enumerate(terms(u,v)))
    return g.m.values-c
cols=[('flux_aper','Aperture (data)'),('flux_aper_dumo','Aperture (data+dumo)'),('flux_psf','PSF fit (ePSF per exposure)')]
colors={1:'#1f77b4',2:'#17becf',3:'#d62728',4:'#ff7f0e'}
for f in ['f062','f158']:
    fig,ax=plt.subplots(2,3,figsize=(18,9),sharey=True)
    for j,(col,name) in enumerate(cols):
        g=d[(d['filter']==f)&(d[col]>0)&(d[col]/d[col+'_err']>100)].copy()
        g['m']=-2.5e3*np.log10(g[col]); g['key']=g.visit+g.roman_source_id
        g=g[g.groupby('key').m.transform('size')==4].reset_index(drop=True)
        g['mc']=corr(g)
        for i,c in enumerate(['m','mc']):
            dm=g[c]-g.groupby('key')[c].transform('mean'); mag=g.groupby('key').m.transform('mean')/1000
            a=ax[i,j]; s=rs(dm*np.sqrt(4/3))
            for e,cl in colors.items():
                k=g.exp==e; a.scatter(mag[k],dm[k],s=4,c=cl,alpha=.5,label=f'Dither {e}')
                b=pd.qcut(mag[k],5); m=dm[k].groupby(b,observed=True).median(); x=mag[k].groupby(b,observed=True).median()
                a.plot(x,m,c=cl,lw=2)
            a.axhline(0,c='gray',lw=.8); a.set_ylim(-150,150)
            a.set_title(f"{name} — {'raw' if i==0 else 'self-calibrated (SCA zp + quad. flat + exp. grey)'}\nrobust σ (one detection) = {s:.1f} mmag",fontsize=10)
            a.set_xlabel('Instrumental magnitude (mean of 4 dithers)')
    ax[0,0].set_ylabel(r'$m_{\rm dither}-\langle m\rangle$ [mmag]'); ax[1,0].set_ylabel(r'$m_{\rm dither}-\langle m\rangle$ [mmag]')
    ax[0,2].legend(markerscale=4,loc='upper right'); fig.suptitle(f'PID 1049 | {f.upper()} | SNR>100, stars in all 4 dithers (both visits)')
    fig.tight_layout(); fig.savefig(f'{out}/1049_{f}_dither_repeat_raw_vs_selfcal.png',dpi=110)
