import numpy as np, sys
from astropy.table import Table
sys.path.insert(0, '/workspace/roman_mast_tools/.claude/worktrees/issue-212')
import roman_crowdphot as rcp
t = Table.read('crop_scored.fits'); q = np.asarray(t['cp_bright_q'], float)
mag = np.asarray(t['mag_ab'], float); iexp = np.asarray(t['iexp']); star = np.asarray(t['star'])
flag = np.asarray(t['cp_flag']).astype(str)
x = np.asarray(t['x']); y = np.asarray(t['y'])
A = iexp < 4
x0 = 594; y0 = 1537
inner = A & (x > x0 + 15) & (x < x0 + 1009) & (y > y0 + 15) & (y < y0 + 1009)
nA = np.bincount(star[A], minlength=star.max() + 1)
single = nA[star] == 1
spread = np.asarray(t['cp_spread_model'], float); rel = np.asarray(t['cp_chisq_rel'], float)
snr = np.asarray(t['snr_psf'], float)
print('pointing A detections (inner box):', inner.sum(), ' single-exposure share', single[inner].mean().round(4))
def rep(name, sel):
    k = inner & sel
    print(f'{name:30s} n={k.sum():6d} ({k.sum()/inner.sum():5.1%}) single={single[k].mean():6.1%}  by mag 16-20 {single[k&(mag<20)].mean():5.1%} 20-22 {single[k&(mag>=20)&(mag<22)].mean():5.1%} 22+ {single[k&(mag>=22)].mean():5.1%}')
rep('all', np.ones(len(t), bool))
for r in ('',) + rcp.FLAG_REASONS:
    rep(f'cp_flag={r!r}', flag == r)
rep('good & halo q>0.3', (flag == '') & (q > 10 ** -0.5))
rep('good & halo q>1', (flag == '') & (q > 1))
rep('good & q<=0.3', (flag == '') & (q <= 10 ** -0.5))
for T in (2, 3, 5, 10):
    rep(f'chisq_rel>{T}', rel > T)
rep('snr<10', snr < 10)
rep('good & snr<10', (flag == '') & (snr < 10))
rep('good & snr 10-20', (flag == '') & (snr >= 10) & (snr < 20))
rep('good & snr>=20', (flag == '') & (snr >= 20))
