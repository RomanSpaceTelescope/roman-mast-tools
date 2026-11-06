"""Per filter: standards per-SCA residual vs 2.5 log10(CRDS flat median); table + focal-plane-free scatter plot.
python -I notes/work_gain/flat_vs_standards.py FLAT_DIR STANDARDS_CSV"""
import csv, glob, os, sys
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
d, stp = sys.argv[1], sys.argv[2]
st = list(csv.DictReader(open(stp)))
rows, fig = [], None
files = sorted(glob.glob(os.path.join(d, 'flat_vs_gain_F*.csv')))
fig, axs = plt.subplots(2, 4, figsize=(15, 7), sharex=True, sharey=True)
allp, allr = [], []
for ax, fp in zip(axs.flat, files):
    filt = fp.split('_')[-1][:4]
    fl = {int(r['sca']): float(r['flat_median']) for r in csv.DictReader(open(fp))}
    rs = {int(r['sca']): float(r['dmag_old_median']) for r in st if r['filter'] == filt}
    s = np.array(sorted(set(fl) & set(rs)))
    res = np.array([rs[i] for i in s]); res -= np.median(res)
    p = 2.5 * np.log10([fl[i] for i in s]); p -= np.median(p)
    after = res - p; after -= np.median(after)
    r = np.corrcoef(p, res)[0, 1]; b = np.polyfit(p, res, 1)[0]
    rows.append(dict(filter=filt, n_sca=len(s), corr=round(r, 3), slope=round(b, 3), rms_before=round(res.std(), 4),
                     rms_after=round(after.std(), 4), flat_level_rms=round(p.std(), 4),
                     flats=';'.join(sorted({x['flat'] for x in csv.DictReader(open(fp))}))[:0] or ''))
    allp += list(p); allr += list(res)
    ax.plot(p, res, 'o')
    for i, x, y in zip(s, p, res):
        ax.annotate(str(i), (x, y), fontsize=7, xytext=(2, 2), textcoords='offset points')
    ax.plot([-0.2, 0.25], [-0.2, 0.25], 'k:', lw=0.8)
    ax.set_title(f'{filt}: r = {r:.2f}, slope {b:.2f}, rms {1e3*res.std():.0f} → {1e3*after.std():.0f} mmag', fontsize=9)
for ax in axs[-1]: ax.set_xlabel('2.5 log10(CRDS flat median), median removed')
for ax in axs[:, 0]: ax.set_ylabel('standards − CALSPEC (mag), median removed')
fig.tight_layout(); fig.savefig(os.path.join(d, 'flat_vs_standards.png'), dpi=120)
with open(os.path.join(d, 'flat_vs_standards.csv'), 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
for r in rows: print(r)
