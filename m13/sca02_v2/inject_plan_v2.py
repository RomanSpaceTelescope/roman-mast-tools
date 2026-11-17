# v2 port of sca02/dia_inject_plan.py: pixel-injection plan for dia.py / scene.py (M13_INJECT).
# Stars: v2 master, measured in the clean A run, clean (dia_target & unsaturated), 200-5000 DN/s, > 80 % coverage, in the
# DIA test tiles, >= 12 px from each other. Each gets one box dip (depth x duration grid) at a random time (> 1 h from the ends).
#   python inject_plan_v2.py CLEAN_LCDIR OUT.csv [N_PER_COMBO=100]
import sys
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
S = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02_v2/dia'
lcd, out = sys.argv[1], sys.argv[2]; N = int(sys.argv[3]) if len(sys.argv) > 3 else 100
m = pd.read_csv(f'{S}/master_sca02_v2.csv')
z = np.load(f'{lcd}/lightcurves.npz', allow_pickle=True)
ids = z['measured']; F = z['F'][ids]; mjd = z['mjd']
cov = np.isfinite(F).mean(1); fn = m.flux_nat.values[ids]
ok = (cov > 0.8) & (fn > 200) & (fn < 5000) & (m.saturated.astype(str) != 'True').values[ids] \
     & (m.near_saturated.astype(str) != 'True').values[ids]
cand = np.random.default_rng(7).permutation(ids[ok])
xy = np.c_[m.x_nat.values, m.y_nat.values]
combos = [(d, t) for d in (0.005, 0.01, 0.02, 0.05) for t in (30, 120)]
need = N * len(combos); taken = []
for i in cand:
    if taken and np.min(np.hypot(*(xy[taken] - xy[i]).T)) < 12:
        continue
    taken.append(i)
    if len(taken) == need:
        break
taken = np.array(taken)
cmb = np.array(combos * (len(taken) // len(combos) + 1))[:len(taken)]
t0 = np.random.default_rng(8).uniform(mjd.min() + 1 / 24, mjd.max() - 1 / 24, len(taken))
pd.DataFrame(dict(id=taken, depth=cmb[:, 0], dur_min=cmb[:, 1].astype(int), t0_mjd=t0, flux_nat=m.flux_nat.values[taken],
                  tile=[f'{int(m.y_nat[i] // 512)}_{int(m.x_nat[i] // 512)}' for i in taken])).to_csv(out, index=False)
print(len(taken), 'injected stars of', len(cand), 'candidates ->', out)
