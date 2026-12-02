"""False-alarm estimate for multi-epoch events: cluster clean detections of each sign separately
(2.5 px) and count clusters seen in >= k epochs at SNR >= t.  Negatives = what noise/artefacts give."""
import numpy as np, pandas as pd, sys
sys.path.insert(0, 'scripts/sn1084'); from events import clusters
d = pd.read_csv('/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/transients/events/detections_clean.csv')
d = d[d.clean == 1]
rows = []
for sign in (1, -1):
    s = d[d.snr * sign >= 5].copy(); s['lab'] = clusters(s.x.values, s.y.values, 2.5)
    g = s.groupby('lab').agg(n_ep=('plan', 'nunique'), peak=('snr', lambda v: (v * sign).max()))
    for t in (6, 8, 10, 15, 20):
        for k in (1, 2, 3):
            rows.append(('+' if sign > 0 else '-', t, k, int(((g.peak >= t) & (g.n_ep >= k)).sum())))
r = pd.DataFrame(rows, columns=['sign', 'snr', 'min_epochs', 'n']).pivot_table(index=['snr', 'min_epochs'], columns='sign', values='n')
print(r.to_string()); r.to_csv('notes/figures/sn1084/real/multi_epoch_far.csv')
