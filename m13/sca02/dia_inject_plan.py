# Pixel-injection plan for dia.py (M13_INJECT): stars of the DIA search selection in the test tiles (clean, 200-5000
# DN/s, > 80 % coverage in <lc>), >= 12 px from each other and from any other injected star; each gets one box dip
# (depth x duration from the grid below) at a random time inside the data (> 1 h from the ends).
#   python dia_inject_plan.py LCDIR OUT.csv [N_PER_COMBO=150]
import sys
import numpy as np, pandas as pd
from scipy.spatial import cKDTree
S = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work/sca02'
lcd, out = sys.argv[1], sys.argv[2]; N = int(sys.argv[3]) if len(sys.argv) > 3 else 150
m = pd.read_csv(f'{S}/master_sca02.csv')
z = np.load(f'{lcd}/lightcurves.npz', allow_pickle=True)
ids = z['measured']; F = z['F'][ids]; mjd = z['mjd']
cov = np.isfinite(F).mean(1)
fn = m.flux_nat.values[ids]
ok = (cov > 0.8) & (fn > 200) & (fn < 5000) & (m.saturated.astype(str) != 'True').values[ids] \
     & (m.near_saturated.astype(str) != 'True').values[ids]
cand = ids[ok]
rng = np.random.default_rng(7)
cand = rng.permutation(cand)
tr = cKDTree(np.c_[m.x_nat, m.y_nat]); taken = []
xy = np.c_[m.x_nat.values, m.y_nat.values]
combos = [(d, t) for d in (0.005, 0.01, 0.02, 0.05) for t in (30, 120)]
need = N * len(combos)
for i in cand:
    if taken and np.min(np.hypot(*(xy[taken] - xy[i]).T)) < 12:
        continue
    taken.append(i)
    if len(taken) == need:
        break
taken = np.array(taken)
cmb = np.array(combos * (len(taken) // len(combos) + 1))[:len(taken)]
t0 = rng.uniform(mjd.min() + 1 / 24, mjd.max() - 1 / 24, len(taken))
pd.DataFrame(dict(id=taken, depth=cmb[:, 0], dur_min=cmb[:, 1].astype(int), t0_mjd=t0, flux_nat=m.flux_nat.values[taken],
                  tile=[f'{int(m.y_nat[i] // 512)}_{int(m.x_nat[i] // 512)}' for i in taken])).to_csv(out, index=False)
print(len(taken), 'injected stars of', len(cand), 'candidates ->', out)
