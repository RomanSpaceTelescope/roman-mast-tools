"""Cache all WFI04 exposure windows on MAST and print exposures per day (Nov-Dec 2026)."""
import sys, os; sys.path.insert(0, os.getcwd())
import pandas as pd
from roman_mast import list_data, parse_visit_id
from roman_telem_mast import _exposure_time_window
res = list_data(detector="WFI04", kinds="all", data_level=None)
rows = {}
for e in res.exposures:
    w = _exposure_time_window(e)
    if w is None: continue
    try: p = parse_visit_id(e.visit_id)["program"]
    except Exception: p = -1
    rows[(str(e.visit_id), str(w[0]))] = dict(visit_id=e.visit_id, program=p, t0=w[0], t1=w[1])
ex = pd.DataFrame(rows.values()).sort_values("t0")
ex.to_csv(sys.argv[1], index=False)
ex["day"] = ex.t0.dt.date
c = ex[ex.t0 > "2026-11-01"].groupby("day").agg(n=("visit_id", "size"), progs=("program", lambda s: ",".join(map(str, sorted(set(s))))))
print(c.to_string())
