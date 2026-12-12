"""Does the measured mosaic aperture correction become robust with a small normalisation radius?
Measured EE(3.75)/EE(r_norm) on deep and shallow tiles for r_norm = 10, 15, 45 px vs STPSF (WFI10 centre).
If the 45 px bias is sky confusion, r_norm = 10 should give the STPSF ratio in deep tiles too."""
import sys, numpy as np, pandas as pd
sys.path.insert(0, '.')
from astropy.io import fits
from roman_photometry import measure_aperture_correction as mac, make_aperture_correction as mk
R = '/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084'
cases = [('F158_n213', 'x03y03'), ('F158_n213', 'x02y06'), ('F158_n213', 'x01y01'), ('F158_n213', 'x03y01'),
         ('F184_n108', 'x03y03'), ('F184_n108', 'x02y04'), ('F184_n108', 'x04y01'), ('F129_n48', 'x04y04'), ('F129_n48', 'x02y02')]
st = {}
for lab, t in cases:
    f = lab[:4]
    if f not in st:
        st[f] = {r: 1 / float(mk(f, 'WFI10', r, image_shape=(4088, 4088))(2043.5, 2043.5)[0]) for r in (3.75, 10, 15, 45)}
    p = pd.read_csv(f'{R}/mosaic_phot/filter_{lab}/filter_{lab}_point_sources.csv', usecols=['tile', 'x_mosaic', 'y_mosaic', 'bs_flag'])
    h = fits.open(f'{R}/mosaics_deep1deg2_satjump_20261211/filter_{lab}/tiles/filter_{lab}_{t}.fits')
    sci = h[0].data.astype(float); sci = np.nan_to_num(sci - np.nanmedian(sci))
    q = p[(p.tile == t) & p.bs_flag.isna()]
    x = q.x_mosaic.values - h[0].header['MOSX0']; y = q.y_mosaic.values - h[0].header['MOSY0']
    out = []
    for rn in (10, 15, 45):
        r = mac(sci, x, y, 3.75, r_norm_pix=rn, half=max(60, rn + 15))
        out.append(f'r_norm={rn}: meas {r["ee_rel"]:.3f} stpsf {st[f][3.75] / st[f][rn]:.3f} (N={r["n_stars"]})')
    print(lab, t, ' | '.join(out), flush=True)
