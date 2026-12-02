"""How hard were the PID 1011 RCS flats (obs 1-12) that precede the obs-13 dark sequence?

For each L1 uncal ramp: median over the central 3000x3000 px of
  slope   = (read 6 - read 1)/(5 * 3.16 s)   (early, linear part)    [DN/s]
  Q_lin   = slope * (t_last - t_0)  = charge a linear detector would get [DN]
  Q_end   = read_last - read_0       (what the ADC/well actually recorded) [DN]
  sat_frac: fraction of pixels whose last-read increment is < 10 % of the early one
Writes a JSON line per ramp.
"""
import json, os, sys
import numpy as np, roman_datamodels as rdm
from astroquery.mast import MastMissions
FT = 3.16247
m = MastMissions(mission='roman'); m.login(token=os.environ['MAST_API_TOKEN'])
for sca in map(int, sys.argv[1].split(',')):
    for obs, exp in [(1, 5), (6, 5), (12, 5)]:
        fs = f'r0101101001001{obs:03d}001_{exp:04d}_wfi{sca:02d}_dark'
        with rdm.open(m.read_product(f'{fs}_uncal.asdf')) as d:
            cube = np.asarray(d.data[:, 548:3548, 548:3548], dtype=np.float32)
            start = str(d.meta.exposure.start_time.isot)
        n = cube.shape[0]
        early = (cube[5] - cube[0]) / 5
        last = cube[-1] - cube[-2]
        slope = early / FT
        out = dict(sca=sca, obs=obs, exp=exp, start=start, nreads=n,
                   slope=float(np.median(slope)),
                   Q_lin=float(np.median(slope * FT * (n - 1))),
                   Q_end=float(np.median(cube[-1] - cube[0])),
                   raw_last=float(np.median(cube[-1])),
                   sat_frac=float(np.mean(last < 0.1 * early)),
                   Q_lin_p95=float(np.percentile(slope * FT * (n - 1), 95)))
        print(json.dumps(out), flush=True)
        del cube
