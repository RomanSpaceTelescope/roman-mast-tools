"""One CMD from the export catalog: Y vs A - B, clean stars + targets (forced mags), with and without markers.
python -I plot_cmd_export.py EXPORT.csv Y A B OUT_PREFIX"""
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

src, yf, a, b, pre = sys.argv[1:6]
e = pd.read_csv(src, low_memory=False)
st, tg = e[e.target_id.isna()], e[e.target_id.notna()]
x, y = st[f'{a}_mag'] - st[f'{b}_mag'], st[f'{yf}_mag']
GROUPS = [  # (name, selector, marker, colour)
    ('RR Lyrae', tg.target_label == 'RR*', 'X', '#00c8ff'),
    ('known eclipsing', tg.target_label == 'EB*', 'P', '#ff00c8'),
    ('other known variable', (tg.target_kind == 'known') & ~tg.target_label.isin(['RR*', 'EB*']), 'h', '#ffb000'),
    ('NEW', tg.target_label == 'NEW', '*', '#d62728'),
    ('eclipse', tg.target_label == 'eclipse', 'o', '#1f77b4'),
    ('eclipsing binary', tg.target_label == 'eclipsing binary', 's', '#2ca02c')]
U = str.upper
for marks in (False, True):
    fig, ax = plt.subplots(figsize=(7, 9), facecolor='white')
    ax.scatter(x, y, s=0.4, c='black', alpha=0.3, lw=0, rasterized=True)
    ax.text(0.03, 0.97, f'N = {len(st):,} clean stars', transform=ax.transAxes, va='top', fontsize=9)
    if marks:
        for name, sel, mk, col in GROUPS:
            k = tg[sel]
            kx, ky = (k[f'{a}_mag'] - k[f'{b}_mag']).to_numpy(), k[f'{yf}_mag'].to_numpy()
            ok = np.isfinite(kx) & np.isfinite(ky)
            for filled in (True, False):
                s = ok & (k.forced_clean.astype(bool).to_numpy() == filled)
                if s.any():
                    ax.scatter(kx[s], ky[s], marker=mk, s=70, lw=1.4, zorder=5, edgecolor=col,
                               facecolor=col if filled else 'none',
                               label=f'{name} ({"clean" if filled else "not clean"})')
        ax.legend(fontsize=7, loc='lower left', framealpha=0.85)
    ax.set_xlim(np.nanpercentile(x, 0.01) - 0.3, np.nanpercentile(x, 99.8) + 0.3)
    ax.set_ylim(np.nanmax(y) + 0.3, np.nanmin(y) - 0.3)
    ax.set_xlabel(f'{U(a)} − {U(b)} (AB)'); ax.set_ylabel(f'{U(yf)} (AB)'); ax.grid(alpha=0.3)
    fig.suptitle('M13 (1055) SCA 2, CrowdPhot, ZP-corrected, clean in all 4 bands; targets: forced CrowdPhot, '
                 'filled = forced cuts without χ²ν', fontsize=7)
    fig.tight_layout()
    name = f'{pre}_cmd_{yf}_vs_{a}-{b}' + ('' if marks else '_nomark')
    for ext in ('png', 'pdf'):
        fig.savefig(f'{name}.{ext}', dpi=150, facecolor='white')
    plt.close(fig)
    print('wrote', name)
