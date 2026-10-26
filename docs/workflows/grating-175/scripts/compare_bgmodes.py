"""11 UMi: the same extraction with the three background modes (raw strip flux, DN/s per radial px).
Top row per feature: median over the 24 exposures, each arm; bottom: mode - side (what each mode subtracts
differently). Prints in-band level, flank baseline and noise per mode and arm."""
import sys, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
root, out = sys.argv[1], sys.argv[2]
MODES = {'side': 'g1028_p17_sca01_11UMi', 'ring': 'g1028_p17_sca01_11UMi_ring', 'box': 'g1028_p17_sca01_11UMi_box'}
COL = {'side': 'C0', 'ring': 'C1', 'box': 'C2'}
K = {'A': 374.7, 'B': 590.4}; LO, HI = 1.13, 1.45
prof = {}
for m, d in MODES.items():
    t = pd.read_csv(f'{root}/{d}/traces/grating_traces_F129.csv.gz'); t = t[t.n_sat > 20000]
    for arm, g in t.groupby('arm'):
        P = g.pivot_table(index='label', columns='r_px', values='flux')
        prof[m, arm] = (P.columns.to_numpy(float), np.nanmedian(P.values, 0), np.nanstd(P.values, 0) / np.sqrt(len(P)), P)
fig, ax = plt.subplots(4, 2, figsize=(15, 12), gridspec_kw=dict(height_ratios=[2, 1, 2, 1]))
rows = []
for i, (feat, arms) in enumerate([('A', ['A1', 'A2']), ('B', ['B1', 'B2'])]):
    a0, b0 = K[feat]*LO, K[feat]*HI; w = b0 - a0
    for j, arm in enumerate(arms):
        top, bot = ax[2*i, j], ax[2*i + 1, j]
        rs, ys, _, _ = prof['side', arm]
        for m in MODES:
            r, y, e, P = prof[m, arm]
            top.plot(r, y, color=COL[m], lw=1.1, label=m)
            ys_ = np.interp(r, rs, ys)
            if m != 'side': bot.plot(r, y - ys_, color=COL[m], lw=1, label=f'{m} − side')
            inb = (r > a0 + .1*w) & (r < b0 - .1*w); fl = ((r > a0 - .25*w) & (r < a0 - .05*w)) | ((r > b0 + .05*w) & (r < b0 + .25*w))
            # per-exposure noise: rms over exposures of (profile - median) on the flanks
            res = P.values - y[None, :]
            rows.append(dict(feature=feat, arm=arm, mode=m, level=np.nanmedian(y[inb]) - np.nanmedian(y[fl]),
                             baseline=np.nanmedian(y[fl]), base_blue=np.nanmedian(y[(r > a0 - .25*w) & (r < a0 - .05*w)]),
                             base_red=np.nanmedian(y[(r > b0 + .05*w) & (r < b0 + .25*w)]),
                             noise_per_exp=1.4826*np.nanmedian(np.abs(res[:, fl]))))
        for a_ in (top, bot):
            a_.axvline(a0, color='k', ls=':', lw=.8); a_.axvline(b0, color='k', ls=':', lw=.8); a_.axhline(0, color='grey', lw=.5)
        for a_ in (top, bot): a_.set_xlim(a0 - .3*w, b0 + .3*w)
        lv = [x for x in rows if x['arm'] == arm and x['mode'] == 'side'][0]['level']
        top.set_ylim(-.4*lv, 1.6*lv); top.set_title(f'{arm}: median of 24 exposures', fontsize=10); top.legend(fontsize=8, loc='upper right')
        top.set_ylabel('DN/s per radial px'); bot.set_ylabel('difference'); bot.legend(fontsize=8)
        q = np.nanpercentile(np.concatenate([prof[m, arm][1] - np.interp(prof[m, arm][0], rs, ys) for m in ('ring', 'box')]), [1, 99]); bot.set_ylim(q[0] - .3*abs(q[0]), q[1] + .3*abs(q[1]))
for a_ in ax[1::2].ravel(): a_.set_xlabel('r from the star (px)')
fig.suptitle('11 UMi, 1028 EP14 P17 SCA 1, F129: background modes. side = side strips 8-12 px per radius; '
             'ring = full-circle median per radius; box = one level from the strip\'s last 20 px', fontsize=11)
fig.tight_layout(); fig.savefig(out + '.png', dpi=105)
T = pd.DataFrame(rows); T.to_csv(out + '.csv', index=False); print(T.round(4).to_string(index=False)); print('wrote', out + '.png')
