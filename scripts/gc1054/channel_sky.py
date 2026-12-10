"""Per 128-column amplifier channel: sky level (10th percentile of good pixels) of several L2s.
usage: python -I channel_sky.py OUT.png LABEL=cal.asdf ..."""
import sys, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
import roman_datamodels as rd
plt.rcParams['font.family'] = 'serif'
fig, ax = plt.subplots(figsize=(10, 4.5), constrained_layout=True)
keep = []
for arg in sys.argv[2:]:
    lab, p = arg.split('=', 1); m = rd.open(p); keep.append(m)
    d = np.asarray(m.data, float); dq = np.asarray(m.dq)
    d[(dq & 1) > 0] = np.nan
    sky = [np.nanpercentile(d[200:3900, c:c + 128], 10) for c in range(0, 4096, 128)]
    s = np.array(sky); print(lab, 'sky median', np.median(s), 'channel rms %', 100 * np.std(s) / np.median(s))
    ax.plot(np.arange(16, 4096, 128), s / np.median(s), 'o-', label=f'{lab}: channel rms {100*np.std(s)/np.median(s):.2f} %, sky {np.median(s):.3f} MJy/sr')
ax.set_xlabel('column [px] (128-px amplifier channels)'); ax.set_ylabel('sky (10th pct) / median'); ax.legend(fontsize=9)
ax.set_title('PID 1054 EP2 v006 WFI01 F146 exp 1: sky level per amplifier channel')
fig.savefig(sys.argv[1], dpi=130)
