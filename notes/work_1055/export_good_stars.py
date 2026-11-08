"""Write the record rows of a select_cmd_sources selection CSV without helper columns. python -I export_good_stars.py SEL.csv OUT.csv"""
import sys
import pandas as pd
d = pd.read_csv(sys.argv[1])
d[[c for c in d.columns if not c.endswith(('_pass', '_rel')) and c != 'record']].to_csv(sys.argv[2], index=False)
