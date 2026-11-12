# Cross-check of the forced CrowdPhot light curves: plain small-aperture photometry at the same
# per-exposure positions (step4_all/parts/*.csv, x/y = refined native px of that exposure)
import os, sys, time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np, asdf
from astropy.table import Table
from photutils.aperture import CircularAperture, CircularAnnulus, ApertureStats, aperture_photometry
sys.path.insert(0, '/home/mrizzo/roman-mast-tools')
import roman_crowdphot as rcp

W = Path(__file__).resolve().parent
L2 = Path('/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/l2_mast/F146_wfi02')
R_AP = [float(r) for r in os.environ.get('M13_RAP', '1.5,2.5').split(',')]   # native px
R_IN, R_OUT = 6.0, 10.0
DUMO = os.environ.get('M13_DUMO') == '1'                  # add the L2 dumo array (jump correction) to data
OUT = W / os.environ.get('M13_OUTDIR', 'aper_dumo' if DUMO else 'aper') / 'parts'; OUT.mkdir(parents=True, exist_ok=True)
# guide-window pixels hold 0 and carry only GW_AFFECTED_DATA, which BAD_DQ_BITS lacks
from roman_datamodels.dqflags import pixel as _P
BAD_BITS = rcp.BAD_DQ_BITS | int(_P.GW_AFFECTED_DATA)
area = None

def one(part):
    global area
    name = part.stem
    dst = OUT / f'{name}.csv'
    if dst.exists():
        return name, 0
    p = Table.read(part)
    af = asdf.open(L2 / f'r{name}_wfi02_f146_cal.asdf', lazy_load=True, memmap=False)
    r = af['roman']
    x0, x1 = int(p['x'].min()) - 15, int(p['x'].max()) + 16
    y0, y1 = int(p['y'].min()) - 15, int(p['y'].max()) + 16
    s = np.s_[y0:y1, x0:x1]
    d = np.array(r['data'][s], np.float64)
    if DUMO:
        d += np.array(r['dumo'][s], np.float64)
    e = np.array(r['err'][s], np.float64); dq = np.array(r['dq'][s])
    if area is None:
        with asdf.open(rcp.crds_references('WFI02', 'F146', str(r['meta']['exposure']['start_time']),
                                           ('area',))['area']) as fa:
            area = np.array(fa['roman']['data'], np.float64)
    af.close()
    a = area[s]; d *= a; e *= a                                 # same units as the CrowdPhot run
    bad = ((dq & BAD_BITS) != 0) | ~np.isfinite(d) | ~np.isfinite(e)
    xy = np.c_[p['x'] - x0, p['y'] - y0]
    sky = ApertureStats(d, CircularAnnulus(xy, R_IN, R_OUT), mask=bad, sum_method='center').median
    cols = {'id': p['id'], 'x': p['x'], 'y': p['y'], 'sky': sky}
    for rap in R_AP:
        ap = CircularAperture(xy, rap)
        t = aperture_photometry(np.where(bad, 0, d), ap, error=np.where(bad, 0, e))
        nbad = aperture_photometry(bad.astype(float), ap)['aperture_sum']
        cols[f'f{rap:g}'] = np.asarray(t['aperture_sum']) - sky * ap.area
        cols[f'e{rap:g}'] = np.asarray(t['aperture_sum_err'])
        cols[f'bad{rap:g}'] = np.asarray(nbad)
    Table(cols).write(dst, overwrite=True)
    return name, len(p)

if __name__ == '__main__':
    parts = sorted((W / 'step4_all' / 'parts').glob('*.csv'))
    parts = [q for q in parts if not q.name.endswith('_astro.json')]
    if 'SLURM_ARRAY_TASK_ID' in os.environ:                    # task K of M13_NTASK takes parts[K::N]
        parts = parts[int(os.environ['SLURM_ARRAY_TASK_ID'])::int(os.environ.get('M13_NTASK', 1))]
    if os.environ.get('M13_OBS'):                               # e.g. '004,005': only these observations
        obs = os.environ['M13_OBS'].split(',')
        parts = [q for q in parts if q.name[13:16] in obs]
    if len(sys.argv) > 1:
        parts = parts[:int(sys.argv[1])]
    t0 = time.time()
    with ThreadPoolExecutor(int(os.environ.get('M13_THREADS', 8))) as ex:
        for k, (n, c) in enumerate(ex.map(one, parts)):
            if k % 20 == 0:
                print(k, n, c, f'{time.time() - t0:.0f} s', flush=True)
