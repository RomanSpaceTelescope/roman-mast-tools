"""Where do one epoch's clean blank-sky positives sit?  python scripts/sn1084/inspect_hotspot.py 09 x04y05"""
import sys, glob, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.io import fits
plt.rcParams['font.family'] = 'serif'
plan, tile = sys.argv[1], sys.argv[2]; R = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/transients'
d = pd.read_csv(f'{R}/events/detections_clean.csv')
c = d[(d.clean == 1) & (d.tile == tile) & (d.ref_snr < 3) & (d.snr.abs() >= 10)]
X0, Y0 = int(tile[1:3]) * 4096, int(tile[4:6]) * 4096
f = glob.glob(f'{R}/epochs/plan{plan}/filter_F158_n*/tiles/*_{tile}.fits')[0]
with fits.open(f, memmap=True) as h:
    S = h[0].data[::8, ::8].astype(float); N = h['NEXP'].data[::8, ::8]
fig, ax = plt.subplots(1, 2, figsize=(13, 6.5))
v = np.nanpercentile(S, [5, 99.5])
for a, img, t in [(ax[0], S, f'plan {plan} F158, {tile}'), (ax[1], N, 'NEXP')]:
    a.imshow(img, origin='lower', cmap='gray_r', vmin=v[0] if img is S else None, vmax=v[1] if img is S else None,
             extent=[0, 4096, 0, 4096]); a.set_title(t)
    for p, col in [(plan, 'r'), (None, 'c')]:
        s = c[(c.plan.astype(int) == int(plan)) & (c.snr > 0)] if p else c[(c.plan.astype(int) != int(plan)) & (c.snr > 0)]
        a.plot(s.x - X0, s.y - Y0, '.', ms=2, color=col, label=f'+ plan {plan}' if p else '+ other plans')
    s = c[c.snr < 0]; a.plot(s.x - X0, s.y - Y0, 'x', ms=3, color='orange', label='− all plans')
ax[0].legend(markerscale=4)
plt.tight_layout(); plt.savefig(f'notes/figures/sn1084/real/hotspot_plan{plan}_{tile}.png', dpi=80)
