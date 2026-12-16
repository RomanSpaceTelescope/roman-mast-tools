"""Paper figure: which filters PID 1084 observed when (one marker per visit and filter), plus other programs on the field.
usage: python fig_timeline.py OUT_STEM   (reads the CAOM table made by scripts/epochs1084/roman_epochs.sbatch)"""
import sys, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import matplotlib.dates as md
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif', 'font.size': 8})
A = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/analysis/overlap/'
import glob, os, re
rows = []
for p in glob.glob('/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/exposures/*/*_metadata.csv'):
    lab = os.path.basename(os.path.dirname(p))
    if not re.match(r'01084\d{2}\d+_\d{4}_', lab): continue   # skip v0108... test copies
    t = pd.read_csv(p, usecols=['exp_start']).exp_start.iloc[0]
    rows.append((lab, lab.split('_')[-1].upper(), pd.Timestamp(t).to_julian_date() - 2400000.5, int(lab[5:7])))
ex = pd.DataFrame(rows, columns=['exp', 'filters', 't', 'plan'])
ex = ex[ex.plan != 14]  # plan 14 (Dec 6-7) is newer than the data release used in the paper
ex['mjd0'] = 0
print('non-imaging skipped:', (~ex.filters.isin(['F062','F087','F106','F129','F146','F158','F184','F213'])).sum()); ex = ex[ex.filters.isin(['F062','F087','F106','F129','F146','F158','F184','F213'])]
v = ex.groupby(['plan', 'filters', 'mjd0']).agg(t=('t', 'median'), n=('exp', 'size')).reset_index()
oth = pd.read_csv(A + 'roman_epochs_1084.csv'); oth = oth[oth.pid != 1084]
FILT = ['F062', 'F087', 'F106', 'F129', 'F146', 'F158', 'F184', 'F213']
col = dict(zip(FILT, plt.cm.turbo(np.linspace(.05, .95, 8))))
d = lambda m: md.date2num(pd.to_datetime(m, unit='D', origin='1858-11-17').to_pydatetime()) if np.isscalar(m) else md.date2num(pd.to_datetime(np.asarray(m), unit='D', origin='1858-11-17'))
fig, ax = plt.subplots(figsize=(7.2, 3.3))
y = {f: i for i, f in enumerate(FILT)}
for f, i in y.items(): ax.axhspan(i-.5, i+.5, color='0.95' if i % 2 else 'w', lw=0)
GRP = {1035: 'PFAC', 1036: 'PFAC', 1037: 'PFAC', 1033: 'SPEC', 1088: 'SPEC', 1028: 'FGS'}   # PID 1031 hidden
MK = {'PFAC': 'D', 'SPEC': 's', 'FGS': '^'}
oth = oth[oth.pid.isin(GRP)]
for _, r in oth.iterrows():
    g = GRP[r.pid]
    ax.plot(d(.5*(r.mjd+r.mjd_end)), y[r.filt]-.36, MK[g], mfc='none', mec=col[r.filt], mew=1.2, ms=5.5, zorder=6)
for _, r in v.iterrows():
    ax.scatter(d(r.t), y[r.filters], s=10+5*r.n, color=col[r.filters], ec='k', lw=.5, zorder=4)
for p, g in v.groupby('plan'):
    ax.text(d(g.t.mean()), -.95, f'{p:02d}', ha='center', va='center', fontsize=6.5, bbox=dict(fc='w', ec='none', pad=.5))
ax.text(d(v.t.min())-1.6, -.95, 'plan', ha='right', va='center', fontsize=6.5, style='italic')
ax.set_yticks(range(8)); ax.set_yticklabels(FILT); ax.set_ylim(7.6, -1.35)
ax.xaxis.set_major_locator(md.WeekdayLocator(byweekday=md.MO, interval=2)); ax.xaxis.set_major_formatter(md.DateFormatter('%b %d'))
ax.set_xlim(d(61294), d(61378)); ax.grid(axis='x', color='0.8', lw=.4)
s = ax.secondary_xaxis('top', functions=(lambda x: x - md.date2num(pd.Timestamp('2026-10-01')), lambda x: x + md.date2num(pd.Timestamp('2026-10-01'))))
s.set_xlabel('days since 2026 Oct 1 (first \\pid\\ visit)'.replace('\\pid\\', 'PID 1084'))
ax.set_xlabel('Date (UT, 2026)')
for sp in ('top',): ax.spines[sp].set_visible(False)
h = [plt.scatter([], [], s=10+5*n, color='0.6', ec='k', lw=.5) for n in (12, 24, 36)]
h += [plt.Line2D([], [], marker=MK[k], ls='', mfc='none', mec='k', ms=5) for k in MK]
ax.legend(h, ['PID 1084: 12 exp.', '24 exp.', '36 exp.', 'PFAC (1035, 1036, 1037)', 'SPEC (1033, 1088)', 'FGS (1028)'], ncol=2, loc='lower center', bbox_to_anchor=(.5, 1.22), frameon=False, fontsize=7, handletextpad=.3, columnspacing=1.2)
fig.tight_layout(); fig.savefig(sys.argv[1] + '.pdf'); fig.savefig(sys.argv[1] + '.png', dpi=200)
print(v.to_string())
