import sys, numpy as np
from astropy.table import Table
sys.path.insert(0, '/workspace/roman_mast_tools/.claude/worktrees/issue-212')
import roman_crowdphot as rcp
t = Table.read(sys.argv[1])
mag = np.asarray(t['mag_ab'], float); z = np.asarray(t['z'], float); use = np.asarray(t['use'], bool)
iexp = np.asarray(t['iexp']); star = np.asarray(t['star'])
med_star = mag - z * np.asarray(t['mag_err'], float)
dm = mag - med_star
def per_exp_trend(v, stat='median'):
    out = np.full(len(t), np.nan)
    for i in np.unique(iexp):
        k = iexp == i
        out[k] = rcp.chisq_trend(mag[k], v[k])
    return out
def per_exp_spread(v):
    """(v - median at mag) / robust scatter at mag"""
    out = np.full(len(t), np.nan)
    for i in np.unique(iexp):
        k = iexp == i
        m = rcp.chisq_trend(mag[k], v[k])
        s = rcp.chisq_trend(mag[k], np.abs(v[k] - m)) * 1.4826
        out[k] = (v[k] - m) / s
    return out
chisq = np.asarray(t['cp_chisq'], float); q = np.asarray(t['cp_qfit_z'], float)
spread = np.asarray(t['cp_spread_model'], float); sharp = np.asarray(t['cp_sharpness'], float)
crowd = np.asarray(t['cp_crowding'], float)
rel_c = chisq / per_exp_trend(chisq)
rel_q = q / per_exp_trend(q)
ds = per_exp_spread(spread); dsh = per_exp_spread(sharp)
jump = (np.asarray(t['dq_pix']).astype(np.int64) & 4) != 0
base = use & (mag > 18) & (mag < 22)
out1 = np.abs(z) > 4
out2 = np.abs(dm) > 0.1
print('N base', base.sum(), 'outlier frac |z|>4', out1[base].mean().round(4), '|dm|>0.1', out2[base].mean().round(4))
def rep(name, bad):
    b = bad & base
    kept_b = 1 - b.sum() / base.sum()
    print(f'{name:28s} removed {1-kept_b:6.1%}  catches {np.sum(out1&b)/np.sum(out1&base):6.1%} of |z|>4, '
          f'{np.sum(out2&b)/np.sum(out2&base):6.1%} of |dm|>0.1;  left |z|>4 {np.mean(out1[base&~bad]):6.2%} |dm|>.1 {np.mean(out2[base&~bad]):6.2%};'
          f' removed 15-18: {np.mean(bad[use&(mag>15)&(mag<18)]):5.1%}  22-24: {np.mean(bad[(mag>22)&(mag<24)]):5.1%}')
for T in (2, 3, 4):
    rep(f'chisq_rel>{T}', ~(rel_c <= T))
for T in (2, 3, 4):
    rep(f'qfit_rel>{T}', ~(rel_q <= T))
for k in (3, 4, 5):
    rep(f'spread dev>+{k}', ds > k)
for k in (3, 4, 5):
    rep(f'spread dev<-{k}', ds < -k)
for k in (3, 4, 5):
    rep(f'|sharp dev|>{k}', np.abs(dsh) > k)
rep('jump', jump)
rep('crowding>1', crowd > 1)
rep('chisq_rel>3 | |dspread|>4', ~(rel_c <= 3) | (np.abs(ds) > 4))
rep('qfit_rel>3 | |dspread|>4', ~(rel_q <= 3) | (np.abs(ds) > 4))
rep('qfit_rel>2.5 | |dspread|>4 | jump', ~(rel_q <= 2.5) | (np.abs(ds) > 4) | jump)
rep('qfit_rel>3 | |dspread|>4 | jump', ~(rel_q <= 3) | (np.abs(ds) > 4) | jump)
rep('chisq_rel>3 | |dspread|>4 | jump', ~(rel_c <= 3) | (np.abs(ds) > 4) | jump)
rep('both rel>3 | |dspread|>4 | jump', ~(rel_c <= 3) | ~(rel_q <= 3) | (np.abs(ds) > 4) | jump)
print('median qfit_z per mag:', ' '.join(f'{a}:{np.nanmedian(q[(mag>=a)&(mag<a+1)]):.1f}' for a in range(14, 25)))
print('median spread per mag:', ' '.join(f'{a}:{np.nanmedian(spread[(mag>=a)&(mag<a+1)]):.4f}' for a in range(14, 25)))
print('rstd spread per mag:', ' '.join(f'{a}:{1.4826*np.nanmedian(np.abs(spread-np.nanmedian(spread))[(mag>=a)&(mag<a+1)]):.4f}' for a in range(14, 25)))
print('jump frac per mag:', ' '.join(f'{a}:{jump[(mag>=a)&(mag<a+1)].mean():.3f}' for a in range(14, 25)))
print('corr log rel_c vs log rel_q (base):', np.corrcoef(np.log(rel_c[base]), np.log(rel_q[base]))[0, 1].round(3))
