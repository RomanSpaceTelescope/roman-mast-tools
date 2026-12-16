"""Per-exposure PSF width from roman-phot summaries, for the other programs on the 1084 field.
usage: python focus_check.py  -> <root>/01084/analysis/overlap/extra_focus_1084.csv"""
import glob, os, re, numpy as np, pandas as pd
R = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/'
rows = []
for pid in ['01031','01033','01035','01036','01037','01088','01028']:
    for p in glob.glob(f'{R}{pid}/exposures/*/*_summary.csv'):
        lab = os.path.basename(os.path.dirname(p)); m = re.match(r'(\w+_\d{4})_(f\d+)$', lab)
        if not m: continue
        s = pd.read_csv(p)
        rows.append(dict(pid=int(pid), exp_label=lab, filter=m.group(2).upper(), n_sca=len(s),
            fwhm_psf=s.fwhm_psf.median(), epsf_fwhm=s.epsf_fwhm.median(), epsf_ee50=s.epsf_ee50.median(),
            fwhm_p90=s.fwhm_psf.quantile(.9), n_psf_stars=s.n_psf_stars.sum()))
x = pd.DataFrame(rows); x.to_csv(R + '01084/analysis/overlap/extra_focus_1084.csv', index=False)
print(len(x)); print(x.groupby(['filter']).fwhm_psf.describe().round(2).to_string())
print(x.groupby(['pid','filter']).fwhm_psf.describe().round(2).to_string())
