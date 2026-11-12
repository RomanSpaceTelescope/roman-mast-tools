# Recovery of the pixel injections (dia_inject_plan.py -> dia.py M13_INJECT -> dia_lc.py) vs the same box dips put
# into the light curves of the clean run (lct.inject's method, what search.py report uses). Same search (no dither
# correction), same false-alarm threshold: SNR above which 1e-3 of the clean run's brightening searches land, per mag.
# Recovered = SNR > threshold and found within one duration of the injected time.
# Measured depth = 1 - median of F/median inside the event (exposures whose mid-time is inside the box).
#   python dia_inject_recover.py INJ_CSV PIXEL_LCDIR CLEAN_LCDIR -> <pixel lc>/inject_recovery.csv + summary print
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, '/home/mrizzo/roman-mast-tools/notebooks')
import m13_lc_tools as lct
from astropy.table import Table

S = Path('/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02')
inj = pd.read_csv(sys.argv[1]); PIX, CLEAN = Path(sys.argv[2]), Path(sys.argv[3])
ZP = 27.01                                      # F146 AB of 1 DN/s (L2 PHOTMJSR x pixel area)
cand = Table.read(CLEAN / 'transit_search_clean.csv')
edges, thr = lct.false_alarm_threshold(cand, 1e-3)
ids = inj.id.values
lp = lct.load(PIX, master=S / 'master_sca02.csv', dither_correct=False)
lc0 = lct.load(CLEAN, master=S / 'master_sca02.csv', dither_correct=False)
tmid_h = (lp.mjd + 33 / 86400 - lp.mjd[0]) * 24
t0_h = (inj.t0_mjd.values - lp.mjd[0]) * 24
# light-curve injection on the clean run, same stars / depths / times
lci = lct.inject(lc0, [], 0)[0]
for i, d, du, t in zip(ids, inj.depth, inj.dur_min, t0_h):
    lci.R[i, np.abs(tmid_h - t) <= du / 120] *= 1 - d
rows = []
for name, lc in (('pixel', lp), ('lightcurve', lci)):
    c = lct.search(lc, stars=ids, periodic=False).to_pandas().set_index('id').loc[ids]
    ib = np.clip(np.digitize(c.mag_inst, edges) - 1, 0, len(thr) - 1)
    hit = (c.snr.values > thr[ib]) & (np.abs(c.t0_h.values - t0_h) < inj.dur_min.values / 60)
    dep = np.array([1 - np.nanmedian(lc.R[i, np.abs(tmid_h - t) <= du / 120]) if (np.abs(tmid_h - t) <= du / 120).any() else np.nan
                    for i, du, t in zip(ids, inj.dur_min, t0_h)])
    rows.append(pd.DataFrame(dict(id=ids, method=name, depth=inj.depth, dur_min=inj.dur_min, tile=inj.tile,
                                  ab=ZP - 2.5 * np.log10(inj.flux_nat), snr=c.snr.values, recovered=hit, depth_measured=dep)))
r = pd.concat(rows)
r.to_csv(PIX / 'inject_recovery.csv', index=False)
r['ab_bin'] = pd.cut(r.ab, [17.7, 19.0, 20.0, 21.3])
pd.set_option('display.width', 200)
print('recovered fraction:')
print(r.pivot_table(index=['depth', 'dur_min'], columns=['method', 'ab_bin'], values='recovered', aggfunc='mean', observed=True).round(2).to_string())
print('\nmeasured / injected depth (median):')
r['ratio'] = r.depth_measured / r.depth
print(r.pivot_table(index=['depth', 'dur_min'], columns=['method', 'tile'], values='ratio', aggfunc='median', observed=True).round(3).to_string())
