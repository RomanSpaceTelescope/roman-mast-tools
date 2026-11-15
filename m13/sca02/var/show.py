import sys, numpy as np, pandas as pd
from pathlib import Path
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, '/home/mrizzo/roman-mast-tools/notebooks')
import m13_lc_tools as lct
from astropy.table import Table
W = Path('/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02'); L = W / 'phot/lc_r2.5'
figs = W / 'var/figs'; figs.mkdir(exist_ok=True)
lc = lct.load(L, master=W / 'master_sca02.csv')
c = Table.from_pandas(pd.read_csv(L / 'transit_search_clean.csv'))
cand = lct.candidates(c, max_common=1.0)
for row in cand:
    i = int(row['id']); lct.show(lc, i, event=row, save=figs / f'dip_{i}.png'); plt.close('all'); print('dip', i, flush=True)
# variability candidates outside the search selection: run the search on them for an event row
extra = [224443, 473599, 471604, 473598, 481244, 582044]
ex = lct.search(lc, stars=np.array(extra)); lct._vet(lc, ex) if hasattr(lct, '_vet') else None
for row in ex:
    i = int(row['id']); lct.show(lc, i, event=row, save=figs / f'var_{i}.png'); plt.close('all'); print('var', i, flush=True)
