# Finder map: 720-exposure native F146 stack of SCA02 (reference native px = master coordinates) with the
# candidates (var/candidates_final.csv) and the SIMBAD variables in the field (var/known_variables_match.csv).
# Known: 'recovered' = in candidates_final as known; 'saturated' = the star itself saturated (no light curve);
# 'flat' = unsaturated, no variability at our precision. Marker shape + colour per class.
#   python finder_map.py -> var/finder_map.png (full SCA) + var/finder_map_core.png (1000 px around the core)
from pathlib import Path
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from astropy.io import fits
from astropy.table import Table
S = Path(__file__).resolve().parent.parent
STACK = Path('/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/exposures/'
             'v0105501001001004001_prog01055_filter_F146_dither01_stack720/sca_02.fits')
img = fits.getdata(STACK, 'SCI').astype(float) if 'SCI' in [h.name for h in fits.open(STACK)] else fits.getdata(STACK).astype(float)
sky = np.nanpercentile(img, 20)
disp = np.arcsinh(np.clip(img - sky, 0, None) / 2.0)
vmax = np.nanpercentile(disp, 99.7)
import pandas as pd
c = pd.read_csv(S / 'var/candidates_final.csv')
k = pd.read_csv(S / 'var/known_variables_match.csv')
rec_names = {'PK 3', 'PK 2', 'SAW V37', 'SAW V55', '[SWL2011] 4'}
norm = lambda s: ' '.join(str(s).split())
k['cls'] = np.where(k.name.map(norm).isin(rec_names), 'recovered', np.where(k.near_sat == True, 'saturated', 'flat'))
c['cls'] = np.where(c.catalogue.astype(str).str.startswith('known'), 'skip',
           np.where(c.type.str.contains('eclips'), 'eclipse', np.where(c.type.str.contains('unclear'), 'unclear',
           np.where(c.type.str.contains('halo'), 'skip', 'periodic'))))
STY = {  # dark-mode categorical slots of the dataviz reference palette + distinct shapes
    'eclipse':   dict(c='#d95926', m='o', label='new candidate: eclipse / eclipsing binary'),
    'periodic':  dict(c='#199e70', m='s', label='new candidate: periodic'),
    'unclear':   dict(c='#c98500', m='D', label='candidate: unclear'),
    'recovered': dict(c='#d55181', m='^', label='known variable, recovered'),
    'saturated': dict(c='#9085e9', m='v', label='known variable, saturated (no light curve)'),
    'flat':      dict(c='#c3c2b7', m='o', label='catalogued variable, flat at our precision'),
}
halo = [pe.withStroke(linewidth=2.2, foreground='black')]
short = lambda s: norm(s).replace('NGC 6205 ', 'NGC 6205 ').replace('Gaia DR3 ', 'Gaia ').replace('Gaia DR2 ', 'Gaia ')

def draw(ax, box=None, lab_flat=False, size=1.0):
    ax.imshow(disp, origin='lower', cmap='gray', vmin=0, vmax=vmax, interpolation='nearest')
    def mark(x, y, cls, text):
        st = STY[cls]
        filled = cls in ('flat',)
        ax.scatter(x, y, s=(40 if cls == 'flat' else 150) * size, marker=st['m'], facecolors='none',
                   edgecolors=st['c'], linewidths=(0.8 if cls == 'flat' else 1.6), zorder=3)
        if text and (cls != 'flat' or lab_flat):
            ax.annotate(text, (x, y), xytext=(7, 7), textcoords='offset points', fontsize=(5.5 if cls == 'flat' else 7) * size,
                        color=st['c'], path_effects=halo, zorder=4)
    for r in k.itertuples():
        mark(r.x, r.y, r.cls, short(r.name))
    for r in c[c.cls != 'skip'].itertuples():
        mark(r.x_nat, r.y_nat, r.cls, f'#{r.id}')
    if box:
        ax.set_xlim(box[0], box[1]); ax.set_ylim(box[2], box[3])
    else:
        ax.set_xlim(-0.5, img.shape[1] - 0.5); ax.set_ylim(-0.5, img.shape[0] - 0.5)
    ax.set_xlabel('SCA02 x (native px, 0.11"/px)'); ax.set_ylabel('SCA02 y (native px)')
    for cls, st in STY.items():
        ax.scatter([], [], marker=st['m'], facecolors='none', edgecolors=st['c'], s=60, linewidths=1.4, label=st['label'])
    leg = ax.legend(loc='lower left', fontsize=7 * size, frameon=True, facecolor='#1a1a19', edgecolor='#555555', labelcolor='#f0efec')

n_cand = (c.cls != 'skip').sum()
fig, ax = plt.subplots(figsize=(13, 13), dpi=300)
draw(ax)
ax.set_title(f'M13 (program 1055), WFI02 F146, stack of 720 exposures: {n_cand} candidates (14 new + 2 unclear), '
             f'{len(k)} SIMBAD variables ({(k.cls=="recovered").sum()} recovered, {(k.cls=="saturated").sum()} saturated)', fontsize=10)
fig.tight_layout(); fig.savefig(S / 'var/finder_map.png'); plt.close(fig)
fig, ax = plt.subplots(figsize=(13, 13), dpi=200)
draw(ax, box=(1400, 2600, 1400, 2600), lab_flat=True, size=1.3)
ax.set_title('Core of M13 on SCA02 (1200 x 1200 px around native 2000, 2000), all catalogued variables labelled', fontsize=11)
fig.tight_layout(); fig.savefig(S / 'var/finder_map_core.png'); plt.close(fig)
print(k.cls.value_counts().to_dict(), c.cls.value_counts().to_dict())
