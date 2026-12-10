"""Which input L2 SCAs make the dark streaks? For each probe point (mosaic px
on the crop grid), find every F158 input SCA that covers it (gwcs), cut a
detector stamp, and measure the dark band: median profile across the streak
direction projected to the detector, depth in % of the SCA's sky."""
import sys, csv, os, json
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from astropy.io import fits
from astropy.wcs import WCS

mos, inputs_csv, l2dir, out = sys.argv[1:5]
w = WCS(fits.getheader(mos))
# probe points on streak A (y ~ 3980) and B (y ~ 1670), plus control rows 150 px away
PROBES = {'A1': (6800, 3980), 'A2': (7800, 3980), 'A3': (9300, 3980),
          'B1': (3800, 1670), 'B2': (4900, 1670), 'B3': (6100, 1670)}
sky = {k: w.pixel_to_world_values(x, y) for k, (x, y) in PROBES.items()}
rows = list(csv.DictReader(open(inputs_csv)))
BAD = 1 | 8 | 512 | 1024 | 2048 | 4096


def one(r):
    import roman_datamodels as rdm
    v, e, s = r['visit_id'], int(r['exposure']), int(r['in_sca'])
    f = f"{l2dir}/r{v}_{e:04d}_wfi{s:02d}_f158_cal.asdf"
    if not os.path.exists(f):
        return []
    res = []
    with rdm.open(f) as dm:
        g = dm.meta.wcs
        hits = {}
        for k, (ra, dec) in sky.items():
            x, y = g.world_to_pixel_values(ra, dec)
            if 60 <= x < 4028 and 60 <= y < 4028:
                hits[k] = (float(x), float(y))
        if not hits:
            return []
        data = np.asarray(dm.data, dtype=np.float32); dq = np.asarray(dm.dq)
        good = (dq & BAD) == 0
        skyv = float(np.nanmedian(data[::8, ::8][good[::8, ::8]]))
        # streak direction on the detector: mosaic +x mapped through the wcs
        for k, (x, y) in hits.items():
            mx, my = PROBES[k]
            ra2, de2 = w.pixel_to_world_values(mx + 100, my)
            x2, y2 = g.world_to_pixel_values(ra2, de2)
            ang = np.degrees(np.arctan2(y2 - y, x2 - x))
            xi, yi = int(round(x)), int(round(y))
            st = np.where(good, data, np.nan)[yi - 60:yi + 60, xi - 60:xi + 60]
            # profile across the streak: if streak ~ along detector x, take row medians; ~ along y, column medians
            along_x = abs(np.cos(np.radians(ang))) > abs(np.sin(np.radians(ang)))
            prof = np.nanmedian(st, axis=1 if along_x else 0)
            c = prof[50:70]; ref = np.r_[prof[:25], prof[-25:]]
            depth = (np.nanmedian(c) - np.nanmedian(ref)) / skyv * 100
            res.append(dict(probe=k, visit=v, exp=e, sca=s, x=round(x, 1), y=round(y, 1),
                            angle_deg=round(float(ang), 1), along='x' if along_x else 'y',
                            sky=skyv, depth_pct=float(depth), min_pct=float((np.nanmin(c) - np.nanmedian(ref)) / skyv * 100)))
    return res


with ProcessPoolExecutor(int(os.environ.get('SLURM_CPUS_PER_TASK', 8))) as ex:
    allr = [x for rr in ex.map(one, rows, chunksize=8) for x in rr]
keys = list(allr[0].keys())
with open(f'{out}/streak_inputs.csv', 'w') as fh:
    cw = csv.DictWriter(fh, keys); cw.writeheader(); cw.writerows(allr)
for k in PROBES:
    rr = sorted([x for x in allr if x['probe'] == k], key=lambda x: x['depth_pct'])
    print(k, len(rr), 'inputs; darkest:')
    for x in rr[:5]:
        print('   ', x)
