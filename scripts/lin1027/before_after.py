"""One before/after figure: ground (CRDS choice) vs 0093 in-flight linearity (forced).
usage: python before_after.py OUT_PNG"""
import sys, json, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'font.size': 11})
OLD, NEW = '#8c8c8c', '#1b9e77'; out = sys.argv[1]
fig, ax = plt.subplots(2, 2, figsize=(15, 10.5)); ax = ax.ravel()
def curve(d, sl=slice(None)):
    Q, E = [], []
    for s in range(1, 19):
        z = np.load(f'{d}/sca{s:02d}.npz'); Q.append(np.nanmedian(z['Q'], (1, 2))[sl]); E.append(np.nanmedian(z['eps_corr'], (1, 2))[sl] * 100)
    return np.median(Q, 0), np.median(E, 0), np.percentile(E, 16, 0), np.percentile(E, 84, 0)
# (a) eps(Q): 1027 (low Q, all diffs) + 1011 (diffs 3..)
a = ax[0]
for d, col, lab in (('lin_resid', OLD, 'before: ground'), ('lin_resid_0093lin', NEW, 'after: 0093 in-flight')):
    for pid, sl, mk in (('01027', slice(None), 'o'), ('01011', slice(2, None), 's')):
        Q, m, lo, hi = curve(f's3-nexus/{pid}/{d}', sl)
        a.fill_between(Q, lo, hi, color=col, alpha=.15, lw=0); a.plot(Q, m, '-' + mk, color=col, ms=4, lw=1.6,
                                                                       label=f'{lab}, PID {int(pid)}' )
a.axhline(0, c='k', lw=.6); a.axvspan(0, 2000, color='#f4a582', alpha=.25, lw=0); a.text(1100, .78, 'Q < 2×10³ DN:\nLOLO star\npedestals', fontsize=9, va='top')
a.set_xscale('log'); a.set_xlim(800, 7e4); a.set_ylim(-.9, .9)
a.set(xlabel='accumulated charge Q (DN)', ylabel='rate residual ε = r / r̄ − 1 (%)', title='(a) ramp residual of RCS flats, median of 18 SCAs (band: 16–84 %)')
a.legend(fontsize=8.5, loc='lower right')
# (b) 1011 per SCA max|eps|
a = ax[1]; x = np.arange(1, 19)
so = json.load(open('notes/figures/lin1011/lin_resid_summary.json')); sn = json.load(open('notes/figures/lin1011_0093lin/lin_resid_summary.json'))
o = [so[str(s)]['corr_med'] for s in x]; n = [sn[str(s)]['corr_med'] for s in x]
a.bar(x - .2, o, .4, color=OLD, label=f'before (median {np.median(o):.2f} %)'); a.bar(x + .2, n, .4, color=NEW, label=f'after (median {np.median(n):.2f} %)')
a.set(xticks=x, xlabel='SCA', ylabel='largest |ε| along the ramp, median superpixel (%)', ylim=(0, .85),
      title='(b) PID 1011 flats to 6×10⁴ DN: worst-case ramp residual per SCA'); a.legend(fontsize=9)
a.annotate('SCA 5\n0.71 → 0.37', (5, .73), ha='center', fontsize=9)
# (c) LOLO CRNL per SCA at LED 1200
a = ax[2]
L0 = pd.read_csv('notes/figures/lolo_record/lolo_crnl_record_v2_led1200_per_sca.csv', index_col=0)
L1 = pd.read_csv('notes/figures/lolo_record_lin93/lolo_crnl_record_lin93_led1200_per_sca.csv', index_col=0)
a.errorbar(x - .12, L0.loc[x, 'mean'], L0.loc[x, 'tot'], fmt='o', color=OLD, capsize=2, label=f"before (median {L0['mean'].median():+.2f})")
a.errorbar(x + .12, L1.loc[x, 'mean'], L1.loc[x, 'tot'], fmt='s', color=NEW, capsize=2, label=f"after (median {L1['mean'].median():+.2f})")
a.axhline(0, c='k', lw=.6); a.set(xticks=x, xlabel='SCA', ylabel='CRNL (% per 4.4 dex)', ylim=(-5, 4),
      title='(c) PID 1024 LOLO star CRNL at LED 1200 (pass 27 + 34, dumo)'); a.legend(fontsize=9, loc='upper left')
# (d) gain difference new/old
a = ax[3]; G = json.load(open('notes/figures/lin_curves_0093/lin_curves_old_vs_new.json'))
qs = [500, 2000, 5000, 15000, 40000]; M = np.array([[G[str(s)]['dgain_pct_at'][str(q)] for q in qs] for s in x])
for r in M: a.plot(qs, r, '-', color=NEW, alpha=.3, lw=1)
a.plot(qs, np.median(M, 0), '-o', color=NEW, lw=2.5, label='median of 18 SCAs (thin: one SCA)')
a.axhline(0, c='k', lw=.6); a.axvspan(0, 2000, color='#f4a582', alpha=.25, lw=0); a.set_xscale('log'); a.set_xlim(400, 5e4)
a.set(xlabel='raw counts above reset (DN)', ylabel='local gain, after / before − 1 (%)',
      title='(d) why (c) moves: the new file has +1–2.5 % more gain at low charge'); a.legend(fontsize=9)
fig.suptitle('Roman WFI classical linearity: ground file (CRDS default, before) vs CRDS 0093 in-flight file (forced, after)', fontsize=14)
fig.text(.5, .005, 'After: ramps flatter above 2×10³ DN on every SCA (a, b); low-charge over-correction (a, first point) shifts LOLO CRNL by ≈ −1.8 %/4.4 dex (c, d). '
         'In-flight file fitted to PIDs 1011 + 1027.', ha='center', fontsize=10, style='italic')
fig.tight_layout(rect=(0, .02, 1, .97)); fig.savefig(out, dpi=140); print(out)
