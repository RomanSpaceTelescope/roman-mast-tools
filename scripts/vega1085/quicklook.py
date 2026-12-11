"""Quick look at one part: per arm, flux vs r for the 4 background modes, plus the strip image."""
import sys, numpy as np, matplotlib, json
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams['font.family'] = 'serif'
z = np.load(sys.argv[1]); r = z['r']; meta = json.loads(str(z['meta']))
fig, ax = plt.subplots(2, 4, figsize=(22, 9))
for j, arm in enumerate(('A1', 'A2', 'B1', 'B2')):
    for m in ('side', 'lin', 'quad', 'ring'):
        ax[0, j].plot(r, z[f'{arm}_{m}'], lw=0.7, label=m)
    ax[0, j].axhline(0, c='k', lw=0.5); ax[0, j].set_title(f"{meta['filter']} SCA{meta['sca']} {arm}")
    v = np.nan_to_num(z[f'{arm}_{"side"}']); s = np.nanpercentile(np.abs(v), 99)
    ax[0, j].set_ylim(-0.5 * s, 1.3 * s); ax[0, j].legend(); ax[0, j].set_xlabel('r (px)')
    Z = z[arm + '_Z_side']; s = np.nanpercentile(np.abs(Z), 95)
    ax[1, j].imshow(Z.T, aspect='auto', origin='lower', cmap='RdBu_r', vmin=-s, vmax=s,
                    extent=[r[0], r[-1], -20, 20]); ax[1, j].set_ylabel('d (px)')
plt.tight_layout(); plt.savefig(sys.argv[2], dpi=80)
