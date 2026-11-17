# v2 port of sca02/dia_inject_recover.py. For each method label:pixel_lcdir:clean_lcdir
#   pixel recovery  = box search of the light curves made from the injected pixels (dia.py / scene.py with M13_INJECT)
#   lightcurve rec. = same dips multiplied into the clean light curves (what search.py's completeness uses)
# False-alarm threshold per magnitude: SNR above which 1e-3 of the *brightening* control searches of N_NULL random
# clean-selection stars land (lct.false_alarm_threshold). Recovered = SNR > threshold and found within one duration of
# the injected time. No dither correction (DIA reference is per pointing).
#   python inject_recover_v2.py INJ.csv OUTDIR label:pixdir:cleandir [label2:...]
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, '/home/mrizzo/roman-mast-tools/notebooks')
import m13_lc_tools as lct
from astropy.table import Table
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
V2 = Path('/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02_v2/dia')
MASTER = V2 / 'master_sca02_v2.csv'; ZP = 27.01; N_NULL = 4000
inj = pd.read_csv(sys.argv[1]); OUT = Path(sys.argv[2]); OUT.mkdir(parents=True, exist_ok=True)
ids = inj.id.values; allr = []
for spec in sys.argv[3:]:
    label, pix, clean = spec.split(':'); pix, clean = Path(pix), Path(clean)
    lc0 = lct.load(clean, master=MASTER, dither_correct=False)
    fn = np.asarray(lc0.m['flux_nat'], float)
    sel = np.flatnonzero(lc0.clean & (fn > 200) & (fn < 5000) & (lc0.nobs > 0.8 * len(lc0.exps)) & np.isfinite(lc0.med))
    sel = np.setdiff1d(sel, ids)
    null = np.random.default_rng(3).choice(sel, min(N_NULL, len(sel)), replace=False)
    cand = lct.search(lc0, stars=null, periodic=False)
    edges, thr = lct.false_alarm_threshold(cand, 1e-3)
    print(label, 'null stars', len(null), 'thresholds', np.round(thr, 1), flush=True)
    lp = lct.load(pix, master=MASTER, dither_correct=False)
    tmid_h = (lp.mjd + 33 / 86400 - lp.mjd[0]) * 24; t0_h = (inj.t0_mjd.values - lp.mjd[0]) * 24
    lci = lct.inject(lc0, [], 0)[0]
    for i, d, du, t in zip(ids, inj.depth, inj.dur_min, t0_h):
        lci.R[i, np.abs(tmid_h - t) <= du / 120] *= 1 - d
    for name, lc in (('pixel', lp), ('lightcurve', lci)):
        c = lct.search(lc, stars=ids, periodic=False).to_pandas().set_index('id').loc[ids]
        ib = np.clip(np.digitize(c.mag_inst, edges) - 1, 0, len(thr) - 1)
        hit = (c.snr.values > thr[ib]) & (np.abs(c.t0_h.values - t0_h) < inj.dur_min.values / 60)
        dep = np.array([1 - np.nanmedian(lc.R[i, np.abs(tmid_h - t) <= du / 120]) if (np.abs(tmid_h - t) <= du / 120).any() else np.nan
                        for i, du, t in zip(ids, inj.dur_min, t0_h)])
        allr.append(pd.DataFrame(dict(method=label, kind=name, id=ids, depth=inj.depth, dur_min=inj.dur_min, tile=inj.tile,
                                      ab=ZP - 2.5 * np.log10(inj.flux_nat), snr=c.snr.values, recovered=hit, depth_measured=dep)))
r = pd.concat(allr); r.to_csv(OUT / 'inject_recovery_v2.csv', index=False)
r['ab_bin'] = pd.cut(r.ab, [17.7, 19.0, 20.0, 21.3]); r['ratio'] = r.depth_measured / r.depth
pd.set_option('display.width', 220)
print('recovered fraction:'); print(r.pivot_table(index=['depth', 'dur_min'], columns=['method', 'kind'], values='recovered', aggfunc='mean').round(2).to_string())
print('\nrecovered fraction, pixel injections, by AB bin:'); print(r[r.kind == 'pixel'].pivot_table(index=['depth', 'dur_min'], columns=['method', 'ab_bin'], values='recovered', aggfunc='mean', observed=True).round(2).to_string())
print('\nmeasured/injected depth (median), pixel:'); print(r[r.kind == 'pixel'].pivot_table(index=['depth', 'dur_min'], columns=['method', 'tile'], values='ratio', aggfunc='median').round(3).to_string())
col = {'v2-A': '#d95926', 'v2-B': '#1f9d55'}
fig, axs = plt.subplots(1, 2, figsize=(10, 4), dpi=150, sharey=True)
for ax, du in zip(axs, (30, 120)):
    for (lab, kind), g in r[r.dur_min == du].groupby(['method', 'kind']):
        p = g.groupby('depth').recovered.mean()
        ax.plot(100 * p.index, p.values, marker='o', ls='-' if kind == 'pixel' else ':', color=col.get(lab, 'k'), label=f'{lab} {kind}')
    ax.set_xscale('log'); ax.set_xlabel('injected depth (%)'); ax.set_title(f'{du}-min box', fontsize=9); ax.grid(color='#ddd', lw=.5)
axs[0].set_ylabel('recovered fraction (FAP 1e-3)'); axs[0].legend(frameon=False, fontsize=8)
fig.tight_layout(); fig.savefig(OUT / 'inject_recovery_v2.png')
