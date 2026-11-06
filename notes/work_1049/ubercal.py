"""Self-calibration of 1049 dithers: m = star + exposure grey + per-SCA poly(x,y)."""
import pandas as pd, numpy as np, sys, scipy.sparse as sp
from scipy.sparse.linalg import lsqr
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
d=pd.read_csv(sys.argv[1]); d=d[d.kind=='point']; out=sys.argv[2]
d['visit']=d.exp_label.str[:19]
def rs(v): v=np.asarray(v); return 1.4826*np.median(abs(v-np.median(v)))
terms=lambda u,v,deg:[u**i*v**j for i in range(deg+1) for j in range(deg+1-i) if i+j>0]
rows=[]
for col in ['flux_aper','flux_aper_dumo','flux_psf']:
  for f,g in d.groupby('filter'):
    g=g[(g[col]>0)&(g[col]/g[col+'_err']>100)].copy()
    g['m']=-2.5e3*np.log10(g[col]); g['key']=g.visit+g.roman_source_id
    g=g[g.groupby('key').m.transform('size')>=2].reset_index(drop=True)
    for deg in [0,1,2,3]:
      keep=np.ones(len(g),bool)
      for it in range(4):
        h=g[keep]; st=pd.factorize(h.key)[0]; ex=pd.factorize(h.exp_label)[0]; sc=h.sca.values-1
        u=(h.x.values-2044)/2044; v=(h.y.values-2044)/2044
        T=terms(u,v,deg); nt=len(T); n=len(h)
        cols=[st, st.max()+1+ex]; vals=[np.ones(n),np.ones(n)]
        base=st.max()+1+ex.max()+1
        cols.append(base+sc); vals.append(np.ones(n))  # sca zp
        for t,arr in enumerate(T): cols.append(base+18+sc*nt+t); vals.append(arr)
        A=sp.csr_matrix((np.concatenate(vals),(np.tile(np.arange(n),len(cols)),np.concatenate(cols))))
        sol=lsqr(A,h.m.values,damp=1e-4)[0]
        res_all=np.full(len(g),np.nan)
        # full residual for all rows (for clipping)
        r=h.m.values-A@sol; s=rs(r); keep[np.where(keep)[0][np.abs(r)>5*s]]=False
      nper=h.groupby('key').m.transform('size').values
      sc_r=r*np.sqrt(nper/(nper-1))  # scale to single-detection
      exp_err=np.median(1085.7*h[col+'_err']/h[col])
      rows.append(dict(flux=col,filter=f,deg=deg,n=n,rstd=round(rs(sc_r),1),expected=round(exp_err,1)))
      if deg==2 and col=='flux_aper_dumo':
        # map of the fitted correction across focal plane per SCA
        fig,ax=plt.subplots(3,6,figsize=(15,8))
        gu=np.linspace(-1,1,40); U,V=np.meshgrid(gu,gu)
        for s in range(18):
          z=sol[base+s]+sum(sol[base+18+s*nt+t]*a for t,a in enumerate(terms(U,V,deg)))
          a=ax.flat[s]; im=a.imshow(z-np.median(z)+sol[base+s]-np.median(sol[base:base+18]),origin='lower',extent=[0,4088,0,4088],vmin=-50,vmax=50,cmap='RdBu_r')
          a.set_title(f'SCA {s+1}',fontsize=9); a.set_xticks([]); a.set_yticks([])
        fig.colorbar(im,ax=ax,label='fitted Δmag [mmag] (+ = reads faint)')
        fig.suptitle(f'1049 {f.upper()} {col}: self-cal correction (SCA zp + cubic-less deg-2 poly in x,y)')
        fig.savefig(f'{out}/1049_{f}_selfcal_map.png',dpi=90); plt.close(fig)
        ez=pd.Series(sol[st.max()+1:st.max()+1+ex.max()+1],index=pd.factorize(h.exp_label)[1]); print(f, 'exposure grey terms after flat fit:\n',(ez-ez.mean()).round(1).to_string())
print(pd.DataFrame(rows).to_string(index=False))
