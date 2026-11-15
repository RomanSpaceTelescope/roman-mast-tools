"""Own AB zeropoints from the roman-technical-information effective areas
(v8, 2024-03-01, per SCA), compared with what the L2 calibration implies.

python -I notes/work_absflux/effarea_zp.py EFFAREA_DIR CALSPEC_DIR ABSFLUX_DIR [--date 2026-10-27]

Per SCA x filter:
  R0     = e-/s for an AB = 0 source = 3631 Jy / h * int A(lam) dlam / lam
  zp_e   = 2.5 log10 R0  (mag = -2.5 log10(e-/s) + zp_e)
  L2 data are MJy/sr = DN/s * photmjsr (CRDS photom), DN = e- / gain (CRDS gain, median
  over the SCA). roman-phot uses zp_ab = -2.5 log10(1e6 Omega) + 8.90 on the MJy/sr data, so
  on the same measured flux
  dzp    = mag_own - mag_romanphot = zp_e - zp_ab + 2.5 log10(photmjsr / gain)
  gain_implied = gain for which dzp = 0 = R0 * photmjsr * Omega / 3631e-6.
Then the CALSPEC standards (standards_detections.csv): synthetic mags re-done with the
effective-area band (photon weighting, as roman_ice.band_weights), and
resid_own = mag_ab + dzp - syn_effarea, per detection, summarised per filter x SCA.
"""
import argparse, csv, glob, os, sys
from collections import defaultdict

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import roman_flat  # noqa: E402
from roman_phot_rezp import Photom  # noqa: E402
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import standards as stds  # noqa: E402

FILTERS = ['F062', 'F087', 'F106', 'F129', 'F146', 'F158', 'F184', 'F213']
H = 6.62607015e-34
F0 = 3631e-26          # W/m2/Hz


def read_effarea(d):
    out = {}
    for sca in range(1, 19):
        t = _ecsv(glob.glob(os.path.join(d, f'Roman_effarea_v8_SCA{sca:02d}_*.ecsv'))[0])
        out[sca] = (t['Wave'], {f: t[f] for f in FILTERS})
    return out


def _ecsv(path):
    """{column: array} (the files' YAML header doesn't parse in astropy)."""
    lines = [ln for ln in open(path) if not ln.startswith('#') and ln.strip()]
    names = [c.strip() for c in lines[0].split(',')]
    a = np.loadtxt(lines[1:], delimiter=',')
    return {n: a[:, i] for i, n in enumerate(names)}


def flight_qe_effarea(ea, preflight_csv, h5):
    """A_v8 x QE_flight / QE_preflight per SCA (pre-flight = the DCL QE in
    roman-technical-information FPSPerformance, SCU n = WFIn; flight = QE2a
    qe_median). Ratio 1 outside the range both cover."""
    import h5py
    pre = _ecsv(preflight_csv)
    with h5py.File(h5, 'r') as f:
        lq, scas, qmed = f['wavelength'][:], [int(s) for s in f['sca'][:]], f['qe_median'][:]
    out = {}
    for sca, (lam, cur) in ea.items():
        q = qmed[scas.index(sca)]
        g = np.isfinite(q)
        nm = lam * 1e3
        inside = (nm >= max(lq[g][0], pre['wavelength'][0])) & (nm <= min(lq[g][-1], pre['wavelength'][-1]))
        r = np.where(inside, np.interp(nm, lq[g], q[g]) / np.interp(nm, pre['wavelength'], pre[f'SCU {sca}']), 1.0)
        out[sca] = (lam, {f: cur[f] * r for f in FILTERS})
    return out


def band(lam, a):
    return np.trapezoid(a / lam, lam)


def syn_ab(lam, a, slam, fnu):
    if lam[a > 0][0] < slam[0] or lam[a > 0][-1] > slam[-1]:
        return np.nan
    f = np.interp(lam, slam, fnu)
    return -2.5 * np.log10(np.trapezoid(f * a / lam, lam) / band(lam, a)) - 48.6


def wcsv(path, rows):
    with open(path, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print('wrote', path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('effarea')
    ap.add_argument('calspec')
    ap.add_argument('absflux')
    ap.add_argument('--date', default='2026-10-27')
    ap.add_argument('--qe', help='flight QE h5 (QE2a): A_v8 x QE_flight / QE_preflight')
    ap.add_argument('--preflight-qe', help='WFI_Quantum_efficiency.ecsv (default in EFFAREA_DIR)')
    ap.add_argument('--tag', default='v8')
    args = ap.parse_args()

    ea = read_effarea(args.effarea)
    if args.qe:
        ea = flight_qe_effarea(ea, args.preflight_qe or os.path.join(args.effarea, 'WFI_Quantum_efficiency.ecsv'),
                               args.qe)
    photom = Photom(['operational'])
    zrows, dzp = [], {}
    for sca in range(1, 19):
        g, gname = roman_flat.gain_map(sca, args.date + 'T12:00:00')
        ok = np.isfinite(g) & (g > 0)
        gmed = float(np.median(g[ok]))
        lam, cur = ea[sca]
        for f in FILTERS:
            c = photom.candidates(f'WFI{sca:02d}', f, args.date)[0]
            r0 = F0 / H * band(lam, cur[f])
            zp_e = 2.5 * np.log10(r0)
            d = zp_e + 2.5 * np.log10(1e6 * c['area']) - 8.90 + 2.5 * np.log10(c['photmjsr'] / gmed)
            dzp[(sca, f)] = d
            piv = np.sqrt(np.trapezoid(cur[f] * lam, lam) / band(lam, cur[f]))
            zrows.append(dict(sca=sca, filter=f, pivot_um=round(piv, 4), r0_e_s=f'{r0:.5e}',
                              zp_e=round(zp_e, 4), photmjsr=c['photmjsr'], area_sr=c['area'],
                              photom_file=c['file'], gain_median=round(gmed, 4), gain_file=gname,
                              gain_implied=round(r0 * c['photmjsr'] * c['area'] / 3631e-6, 4),
                              zp_ab_romanphot=round(-2.5 * np.log10(1e6 * c['area']) + 8.90, 4),
                              dzp=round(d, 4)))
        del roman_flat._GAIN_CACHE[gname]
    wcsv(os.path.join(args.absflux, f'effarea_zp_{args.tag}.csv'), zrows)

    seds = {n: stds.calspec_fnu(args.calspec, n) for n in stds.STANDARDS}
    syn = {}
    out = defaultdict(list)
    drows = []
    with open(os.path.join(args.absflux, 'standards_detections.csv')) as fh:
        for r in csv.DictReader(fh):
            if not r['sca'] or not r['mag_ab']:
                continue
            sca, f, n = int(float(r['sca'])), r['filter'], r['standard']
            key = (n, sca, f)
            if key not in syn:
                lam, cur = ea[sca]
                syn[key] = {k: syn_ab(lam, cur[f], *seds[n][k]) for k in ('model', 'stis')}
            m = float(r['mag_ab'])
            res = m + dzp[(sca, f)] - syn[key]['model']
            drows.append(dict(standard=n, exp_label=r['exp_label'], exp_start=r['exp_start'],
                              filter=f, sca=sca, mag_ab=m, dzp=dzp[(sca, f)],
                              syn_effarea_model=syn[key]['model'], syn_effarea_stis=syn[key]['stis'],
                              syn_stpsf_model=float(r['syn_model']),
                              dmag_old=float(r['dmag_model']), dmag_own=res))
            out[(f, sca)].append((float(r['dmag_model']), res))
    wcsv(os.path.join(args.absflux, f'effarea_standards_detections_{args.tag}.csv'), drows)
    srows = []
    for (f, sca), v in sorted(out.items(), key=lambda t: (FILTERS.index(t[0][0]), t[0][1])):
        v = np.array(v)
        srows.append(dict(filter=f, sca=sca, n=len(v), dzp=round(dzp[(sca, f)], 4),
                          dmag_old_median=round(float(np.median(v[:, 0])), 4),
                          dmag_own_median=round(float(np.median(v[:, 1])), 4)))
    wcsv(os.path.join(args.absflux, f'effarea_standards_sca_{args.tag}.csv'), srows)
    for f in FILTERS:
        s = [r for r in srows if r['filter'] == f]
        o = np.array([r['dmag_old_median'] for r in s]); w = np.array([r['dmag_own_median'] for r in s])
        dz = np.array([r['dzp'] for r in s])
        print(f'{f}: old median {np.median(o):+.3f} rms {np.std(o):.3f} | dzp median {np.median(dz):+.3f} '
              f'rms {np.std(dz):.3f} corr(old,-dzp) {np.corrcoef(o, -dz)[0, 1]:+.2f} | '
              f'own median {np.median(w):+.3f} rms {np.std(w):.3f}')


if __name__ == '__main__':
    main()
