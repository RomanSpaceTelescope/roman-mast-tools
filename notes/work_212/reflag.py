"""Re-run quality_flags (worktree code) on the crop CSVs per exposure, then score."""
import sys, glob, numpy as np
from astropy.table import Table
sys.path.insert(0, '/workspace/roman_mast_tools/.claude/worktrees/issue-212')
import roman_crowdphot as rcp
for f in sorted(glob.glob(sys.argv[1] + '/*_cp.csv')):
    t = Table.read(f)
    c = rcp.quality_flags(t, dict(max_chisq_rel=float(sys.argv[2])) if len(sys.argv) > 2 else None)
    t.write(f, overwrite=True); print(f.split('/')[-1], c)
