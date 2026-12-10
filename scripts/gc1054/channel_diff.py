"""Per 128-column channel: median of (X - REF) over sky pixels (below the 30th percentile of REF), MJy/sr.
usage: python -I channel_diff.py OUT.png REF_LABEL=ref.asdf LABEL=cal.asdf ..."""
import sys, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
import roman_datamodels as rd
plt.rcParams['font.family'] = 'serif'
ms = [(a.split('=', 1)[0], rd.open(a.split('=', 1)[1])) for a in sys.argv[2:]]
get = lambda m: np.where((np.asarray(m.dq) & 1) > 0, np.nan, np.asarray(m.data, float))
rl, R = ms[0][0], get(ms[0][1]); sky = R < np.nanpercentile(R, 30)
fig, ax = plt.subplots(figsize=(10, 4.5), constrained_layout=True)
for lab, m in ms[1:]:
    D = get(m) - R
    v = np.array([np.nanmedian(D[200:3900, c:c+128][sky[200:3900, c:c+128]]) for c in range(0, 4096, 128)])
    print(f'{lab} - {rl}: median {np.median(v):+.4f}, channel-to-channel rms {np.std(v):.4f} MJy/sr, range {v.min():+.4f}..{v.max():+.4f}')
    ax.plot(np.arange(64, 4096, 128), v, 'o-', label=f'{lab} − {rl}: rms {np.std(v):.4f}')
ax.set_xlabel('column [px] (128-px amplifier channels)'); ax.set_ylabel('sky difference [MJy/sr]'); ax.legend(fontsize=9)
ax.set_title('WFI01 F146 exp 1: sky difference per channel (sky = faintest 30 % of pixels)')
fig.savefig(sys.argv[1], dpi=130)
