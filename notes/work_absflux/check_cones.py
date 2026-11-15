"""Read every cached Gaia cone; print the ones astropy cannot read."""
import glob, sys
from astropy.table import Table
for f in sorted(glob.glob(sys.argv[1] + '/*.ecsv')):
    try:
        Table.read(f)
    except Exception as exc:
        print('BAD', f, type(exc).__name__, str(exc)[:120], flush=True)
print('done', flush=True)
