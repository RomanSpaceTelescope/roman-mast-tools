"""Which CrowdPhot per-detection columns mark bad detections? (M13 SCA 2, 1055)

Repeatability test, no colours needed: each detection's mag minus its star's median
over the exposures of one filter, in units of its own mag_err (z). Outliers (|z| > 4)
are what the CMD scatter is made of. Per-exposure cp_* columns are joined to the
detections by (exp_label, x, y).

python -I notes/work_1055/crowdphot_quality.py CATALOG_DIR EXPDIR FILTER OUT_PREFIX
  CATALOG_DIR/01055_detections.csv, EXPDIR = .../single_dumo/01055/exposures
"""
import sys
import glob
import os
import numpy as np
import pandas as pd

det_path, expdir, filt, out = sys.argv[1:5]
det_path = os.path.join(det_path, '01055_detections.csv') if os.path.isdir(det_path) else det_path
FILT = filt.lower()
CP = ['cp_significance', 'cp_chisq', 'cp_qfit', 'cp_qfit_z', 'cp_spread_model', 'cp_sharpness',
      'cp_crowding', 'cp_pass_number', 'cp_compactness_core', 'cp_ellipticity1_core', 'cp_ellipticity2_core',
      'cp_ellipticity_sq_resid', 'snr_psf']

parts = []
for ch in pd.read_csv(det_path, usecols=['roman_source_id', 'exp_label', 'filter', 'kind', 'x', 'y', 'mag_ab', 'mag_err'],
                      chunksize=2_000_000):
    parts.append(ch[ch['filter'].str.lower() == FILT])
d = pd.concat(parts, ignore_index=True)
print('detections', len(d), d.kind.value_counts().to_dict(), flush=True)

cp_frames = []
for exp in d.exp_label.unique():
    f = glob.glob(os.path.join(expdir, exp, f'{exp}_point_sources.csv'))
    if not f:
        continue
    p = pd.read_csv(f[0], usecols=['x', 'y'] + CP)
    p = p.assign(exp_label=exp)
    cp_frames.append(p)
cp = pd.concat(cp_frames, ignore_index=True)
m = d.merge(cp, on=['exp_label', 'x', 'y'], how='left', indicator=True)
print('matched', (m._merge == 'both').mean().round(4), flush=True)
m = m[m._merge == 'both'].drop(columns='_merge')

# star median over its detections (stars with >= 4 good detections)
good = m[(m.mag_err < 0.2) & np.isfinite(m.mag_ab)]
n = good.groupby('roman_source_id').mag_ab.transform('size')
good = good[n >= 4].copy()
good['med'] = good.groupby('roman_source_id').mag_ab.transform('median')
good['r'] = good.mag_ab - good.med
good['z'] = good.r / good.mag_err
good.to_pickle(out + '_dets.pkl')
print('scored detections', len(good), flush=True)

bins = np.arange(14, 24.5, 1.0)
good['mbin'] = pd.cut(good.mag_ab, bins)
rows = []
for b, g in good.groupby('mbin', observed=True):
    rows.append(dict(bin=str(b), n=len(g), out_frac=(g.z.abs() > 4).mean(),
                     rstd_z=1.4826 * np.median(np.abs(g.z - g.z.median()))))
print(pd.DataFrame(rows).round(3).to_string(), flush=True)
