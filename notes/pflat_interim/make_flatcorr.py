"""Flat-correction folders for roman-mosaic --flat-correction, one filter:
  links/{interim,crds}_F/  per-SCA symlinks (names with wfiNN, for roman-lflat merge)
  swap_F/flatcorr_scaNN.fits  C = CRDS / interim (the user's flow: L2 x CRDS flat / interim flat), no L-flat
Usage: FILTER PASS OUT_ROOT"""
import sys, os, json, numpy as np
sys.path.insert(0, '/efs/roman_shared/mrizzo/roman-mast-tools')
import roman_lflat as rl
from roman_crowdphot import crds_file
filt, pas, root = sys.argv[1:4]
IF = '/mnt/roman-s3-romcom/activities/CAR-94-Science-Monitor/interim_refflats'
fmap = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'flatmap_01061.json')))['01061']
li, lc, sw = (os.path.join(root, d) for d in (f'links/interim_{filt}_pass{pas}', f'links/crds1061_{filt}', f'swap_{filt}_pass{pas}'))
for d in (li, lc, sw): os.makedirs(d, exist_ok=True)
names = {}
for sca in range(1, 19):
    p = f'{IF}/roman_flat_wfi{sca:02d}_{filt}_pass{pas}.asdf'
    b = crds_file(list(fmap[f'{filt.lower()}_{sca:02d}'])[0]); names[sca] = os.path.basename(b)
    for src, d, n in ((p, li, os.path.basename(p)), (b, lc, f'crds_wfi{sca:02d}_{os.path.basename(b)}')):
        if not os.path.lexists(os.path.join(d, n)): os.symlink(src, os.path.join(d, n))
    P, pdq = rl.read_flat(p); B, bdq = rl.read_flat(b)
    ok = np.isfinite(P) & np.isfinite(B) & (P > 0) & (B > 0)
    C = np.where(ok, B / np.where(ok, P, 1), 1.0).astype(np.float32)
    rl.write_correction(os.path.join(sw, f'flatcorr_sca{sca:02d}.fits'), C,
                        {'SCA': sca, 'FILTER': filt, 'PFLAT': os.path.basename(p)[:60], 'BASEFLAT': names[sca][:60],
                         'COMMENT': 'C = CRDS flat / interim flat. Multiply the L2 data (and err) by this array.'})
    print(filt, sca, 'C median %.4f' % np.median(C[::8, ::8]), flush=True)
json.dump(dict(filter=filt, kind='swap', pflat=li, base_flat=lc, pass_=pas, base_names=names),
          open(os.path.join(sw, 'flatcorr.json'), 'w'), indent=1)
