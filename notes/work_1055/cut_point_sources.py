"""Copy a single_dumo exposure tree, keeping only point sources with cp_chisq < CUT.

python -I notes/work_1055/cut_point_sources.py SRC_PROGRAM_DIR DST_PROGRAM_DIR CUT
  SRC_PROGRAM_DIR/exposures/<label>/ -> DST_PROGRAM_DIR/exposures/<label>/
  every file is symlinked except <label>_point_sources.csv, which keeps rows with
  finite cp_chisq < CUT. Bright-star and extended tables are not cut.
"""
import os
import sys
import glob
import pandas as pd

src, dst, cut = sys.argv[1], sys.argv[2], float(sys.argv[3])
for exp_dir in sorted(glob.glob(os.path.join(src, 'exposures', '*'))):
    label = os.path.basename(exp_dir)
    out_dir = os.path.join(dst, 'exposures', label)
    os.makedirs(out_dir, exist_ok=True)
    pts = os.path.join(exp_dir, f'{label}_point_sources.csv')
    for f in os.listdir(exp_dir):
        p = os.path.join(exp_dir, f)
        if os.path.isdir(p) or p == pts:
            if os.path.isdir(p) and not os.path.exists(os.path.join(out_dir, f)):
                os.symlink(p, os.path.join(out_dir, f))
            continue
        link = os.path.join(out_dir, f)
        if not os.path.exists(link):
            os.symlink(p, link)
    d = pd.read_csv(pts, low_memory=False)
    n0 = len(d)
    if 'cp_chisq' not in d.columns:
        # roman-phot fallback (no CrowdPhot columns): the cut cannot apply, keep the table as it is
        print(f'{label}: no cp_chisq, kept unfiltered ({n0})', flush=True)
        os.symlink(pts, os.path.join(out_dir, f'{label}_point_sources.csv')) if not os.path.exists(os.path.join(out_dir, f'{label}_point_sources.csv')) else None
        continue
    d = d[d['cp_chisq'].notna() & (d['cp_chisq'] < cut)]
    d.to_csv(os.path.join(out_dir, f'{label}_point_sources.csv'), index=False)
    print(f'{label}: {n0} -> {len(d)}', flush=True)
