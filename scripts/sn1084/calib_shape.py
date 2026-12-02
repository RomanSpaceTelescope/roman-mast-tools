import sys, glob, numpy as np; sys.path.insert(0, 'scripts/sn1084'); from shape import shape
from scipy.spatial import cKDTree
R = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/transients/diff'
out = {'inj': [], 'bpos': [], 'bneg': []}
for t in ['x03y04', 'x04y05', 'x05y04', 'x02y05', 'x04y03']:
    for kind in ['inject', 'detect']:
        f = f'{R}/{kind}/{t}.npz'
        try: z = np.load(f)
        except Exception: continue
        z = {k: z[k] for k in z.files}
        si = np.full(len(z['snr']), -1); si[z['has_stamp']] = np.arange(z['has_stamp'].sum())
        base = (z['nexp'] >= 2) & (z['dipole'] <= .4) & (si >= 0)
        if kind == 'inject':
            d, _ = cKDTree(z['truth'][:, :2]).query(np.c_[z['x'], z['y']])
            sets = {'inj': base & (d < 1.5) & (z['snr'] > 6)}
        else:
            sets = {'bpos': base & (z['snr'] > 6) & (z['ref_snr'] < 3), 'bneg': base & (z['snr'] < -6) & (z['ref_snr'] < 3)}
        for k, m in sets.items():
            for i in np.nonzero(m)[0][:3000]:
                D = z['stamps'][si[i]][2].astype(float) * np.sign(z['snr'][i])
                out[k].append(shape(D))
for k, v in out.items():
    v = np.array(v); np.save(f'notes/figures/sn1084/real/shape_{k}.npy', v)
    print(k, len(v), 'elong pct 50/90/99', np.nanpercentile(v[:, 0], [50, 90, 99]).round(2), 'sharp 50/99', np.nanpercentile(v[:, 1], [50, 99, 99.9]).round(2))
