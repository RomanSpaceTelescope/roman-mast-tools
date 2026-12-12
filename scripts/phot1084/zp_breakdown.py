"""Break the deep-1084 mosaic-vs-exposure Δ down by exposure and by tile (F158, F184)."""
import glob, numpy as np, pandas as pd, sys
from astropy.coordinates import SkyCoord; import astropy.units as u
R='/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084'
for fl,lab in [('f158','F158_n213'),('f184','F184_n108')]:
    md=f'{R}/mosaic_phot/filter_{lab}/filter_{lab}_'
    s=pd.read_csv(md+'summary.csv')
    m=pd.read_csv(md+'point_sources.csv',usecols=['ra','dec','mag_psf','mag_aper','bs_flag','sca','tile','nexp'])
    m=m[m.bs_flag.isna()].merge(s[['sca','ap_corr_used','ap_corr_stpsf','psf_flux_scale']],on='sca')
    cm=SkyCoord(m.ra.values*u.deg,m.dec.values*u.deg); out=[]
    for sp in sorted(glob.glob(f'{R}/exposures/*_{fl}/*_summary.csv')):
        es=pd.read_csv(sp)
        if 'crds_context' not in es or es.crds_context.isna().all(): continue
        e=pd.read_csv(sp.replace('_summary.csv','_point_sources.csv'),usecols=['ra','dec','mag_psf','mag_aper','snr','bs_flag','sca'])
        e=e[e.bs_flag.isna()&(e.snr>50)&(e.mag_psf>18)&(e.mag_psf<22.5)]
        i,sep,_=SkyCoord(e.ra.values*u.deg,e.dec.values*u.deg).match_to_catalog_sky(cm); ok=sep<0.1*u.arcsec
        mm=m.iloc[i[ok]].reset_index(drop=True); ee=e[ok].reset_index(drop=True)
        out.append(pd.DataFrame(dict(exp=sp.split('/')[-2],crds=es.crds_context.iloc[0],tile=mm.tile,nexp=mm.nexp,
          dpsf=mm.mag_psf-ee.mag_psf,dap=mm.mag_aper-ee.mag_aper,ratio=mm.ap_corr_used/mm.ap_corr_stpsf,pfs=mm.psf_flux_scale,
          e_zp=es.zp_ab.median() if 'zp_ab' in es else np.nan)))
    d=pd.concat(out)
    print('=====',fl); print(d.groupby('exp').agg(crds=('crds','first'),n=('dpsf','size'),dpsf=('dpsf','median'),dap=('dap','median'),nexp=('nexp','median'),ezp=('e_zp','first')).round(3).to_string())
    print(d.groupby('tile').agg(n=('dpsf','size'),dpsf=('dpsf','median'),dap=('dap','median'),ratio=('ratio','first'),pfs=('pfs','first'),nexp=('nexp','median')).round(3).query('n>200').to_string())
