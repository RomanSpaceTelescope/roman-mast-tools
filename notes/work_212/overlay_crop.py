import sys, numpy as np
import roman_datamodels as rdm
from astropy.table import Table
sys.path.insert(0, '/workspace/roman_mast_tools/.claude/worktrees/issue-212')
import roman_phot
f, csv, out = sys.argv[1:4]
t = Table.read(csv)
x0, y0 = int(t['x0'][0]), int(t['y0'][0])
m = rdm.open(f)
img = np.asarray(m.data[y0:y0 + 1024, x0:x0 + 1024], float) * float(m.meta.photometry.conversion_megajanskys)
t['x'] = t['x'] - x0; t['y'] = t['y'] - y0
for mode in ('good', 'all'):
    roman_phot.make_sca_overlay_png(img, t, None, out.replace('.png', f'_{mode}.png'), sca_num=2, detector='WFI02',
                                    title='1055 F213 exp 1 (1024 px box)', decimation=1, crowdphot_mode=mode,
                                    bkg_level=float(np.nanmedian(img)), bkg_rms=0.0)
# old-style circles for comparison
t2 = t.copy(); t2['flux_method'] = 'psf'
roman_phot.make_sca_overlay_png(img, t2, None, out.replace('.png', '_circles.png'), sca_num=2, detector='WFI02',
                                title='1055 F213 exp 1 (1024 px box)', decimation=1,
                                bkg_level=float(np.nanmedian(img)), bkg_rms=0.0)
