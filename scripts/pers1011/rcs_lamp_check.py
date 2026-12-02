"""Was the RCS lamp stable over PID 1011 visit 001 obs 1-12? Per-flat PD means vs detector rate."""
import sys, json
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavuserif'})
csv, starts_json, out = sys.argv[1:4]
d = pd.read_csv(csv, parse_dates=['ObsTime']).set_index('ObsTime')
starts = [pd.Timestamp(s) for s in json.load(open(starts_json))]
EXP = 92.0
rows = []
for i, s in enumerate(starts):
    w = d.loc[s + pd.Timedelta(seconds=5): s + pd.Timedelta(seconds=EXP - 2)]
    rows.append(dict(i=i, obs=i // 5 + 1, exp=i % 5 + 1, start=s,
                     **{k: w[k].mean() for k in ['WFI_MCE_SRCS_PD1_V', 'WFI_MCE_SRCS_PD2_V',
                        'WFI_MCE_SRCS_BANK1_LED_I', 'WFI_MCE_SRCS_BANK2_LED_I',
                        'WFI_MCE_SRCS_BANK1_LEDCTRL_V', 'WFI_MCE_SRCS_BANK2_LEDCTRL_V',
                        'WFI_MCE_SRCS_SPHERE_T_K']}))
t = pd.DataFrame(rows)
t.to_csv(out + '/rcs_per_flat.csv', index=False)
pd.set_option('display.width', 200)
print(t.groupby('obs')[['WFI_MCE_SRCS_PD1_V', 'WFI_MCE_SRCS_PD2_V', 'WFI_MCE_SRCS_BANK1_LED_I',
      'WFI_MCE_SRCS_BANK2_LED_I', 'WFI_MCE_SRCS_SPHERE_T_K']].mean().to_string())
for k in ['WFI_MCE_SRCS_PD1_V', 'WFI_MCE_SRCS_PD2_V']:
    v = t[k]; print(k, 'obs12/obs1 = %.4f' % (v[t.obs == 12].mean() / v[t.obs == 1].mean()),
                    'rms/mean over 60 flats = %.4f' % (v.std() / v.mean()))

# detector rates measured from L1 (job 63700)
det = {1: [746.6, 820.4, 871.0], 4: [825.1, 907.2, 913.1], 8: [917.0, 1008.1, 981.8], 12: [874.4, 962.1, 908.5]}
fig, (a, b) = plt.subplots(2, 1, figsize=(9, 6.5), sharex=True, gridspec_kw={'height_ratios': [1.3, 1]})
t0 = starts[0]
hrs = lambda x: (x - t0).total_seconds() / 60
for k, c, lab in [('WFI_MCE_SRCS_PD1_V', 'C0', 'PD1'), ('WFI_MCE_SRCS_PD2_V', 'C1', 'PD2')]:
    a.plot([hrs(x) for x in d.index], d[k], color=c, lw=0.5, alpha=0.6)
    a.plot([hrs(x) + EXP / 120 for x in t.start], t[k], 'o', color=c, ms=3.5, label=f'{lab}, mean per flat')
a.set_ylabel('photodiode [V]')
a.legend(frameon=False)
p1 = t.groupby('obs')['WFI_MCE_SRCS_PD1_V'].mean()
mid = {o: hrs(starts[(o - 1) * 5 + 4]) + EXP / 120 for o in (1, 6, 12)}
for j, (sca, r) in enumerate(det.items()):
    b.plot([mid[o] for o in (1, 6, 12)], np.array(r) / r[0], 's-', color=f'C{j+2}', label=f'SCA {sca} rate (L1, exp 5)')
b.plot([hrs(x) + EXP / 120 for x in t.start], t['WFI_MCE_SRCS_PD1_V'] / p1[1], 'o', color='C0', ms=3, label='PD1')
b.plot([hrs(x) + EXP / 120 for x in t.start], t['WFI_MCE_SRCS_PD2_V'] / t.loc[t.obs == 1, 'WFI_MCE_SRCS_PD2_V'].mean(), 'o', color='C1', ms=3, label='PD2')
b.set_ylabel('relative to obs 1')
b.set_xlabel('minutes since first flat (2026-09-20 10:51:34 UTC)')
b.legend(frameon=False, ncol=3, fontsize=8)
fig.tight_layout(); fig.savefig(out + '/rcs_lamp_check_1011.png', dpi=150)
