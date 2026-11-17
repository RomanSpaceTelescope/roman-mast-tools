# Do v2 DIA options A and B recover the v1 variables?  Targets: the 22 v1 candidates (var/candidates_final.csv) and the v1
# catalogued variables with a nearby unsaturated star (var/known_variables_match.csv, sep < 1 px).  Each target is matched by
# detector position (< 1 px) to the v2 master and its light curve compared in v1 DIA (sca02/dia), v2-A (dia_A_var), v2-B (dia_B_var):
# coverage, robust rms, Lomb-Scargle 0.3-12 h (as var/ls.py, dither aliases masked), and the deepest 30-min dip.
#   python var_recover_v2.py <outdir>  -> <outdir>/var_recover_v2.csv, var_recover_v2_ls.png, var_recover_v2_lc.png
import sys
from pathlib import Path
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.timeseries import LombScargle
from scipy.spatial import cKDTree
W = Path('/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_work'); R = Path('/home/mrizzo/roman-mast-tools/m13/sca02/var')
OUT = Path(sys.argv[1]); OUT.mkdir(parents=True, exist_ok=True)
m1 = pd.read_csv(W / 'sca02/master_sca02.csv'); m2 = pd.read_csv(W / 'sca02_v2/dia/master_sca02_v2.csv')
cand = pd.read_csv(R / 'candidates_final.csv'); kn = pd.read_csv(R / 'known_variables_match.csv')
kn = kn[kn.id.notna() & (kn.sep < 1) & ~kn.near_sat.astype(bool)]
T = [dict(name=f'cand {r.id} {r.type}', kind='candidate', id1=int(r.id), note=str(r.signal)) for r in cand.itertuples()]
T += [dict(name=r.name, kind='known ' + str(r.otype), id1=int(r.id), note='') for r in kn.itertuples()]
T = pd.DataFrame(T).drop_duplicates('id1')
T['x'], T['y'], T['flux1'] = m1.x_nat.values[T.id1], m1.y_nat.values[T.id1], m1.flux_nat.values[T.id1]
d, j = cKDTree(np.c_[m2.x_nat, m2.y_nat]).query(np.c_[T.x, T.y])
T['id2'] = np.where(d < 1, j, -1); T['sep2'] = d
print(f'{len(T)} targets; matched to a v2 master source: {(T.id2 >= 0).sum()}')

Z = {'v1': np.load(W / 'sca02/dia/lc/lightcurves.npz', allow_pickle=True),
     'v2-A': np.load(W / 'sca02_v2/dia/dia_A_var/lc/lightcurves.npz', allow_pickle=True),
     'v2-B': np.load(W / 'sca02_v2/dia/dia_B_var/lc/lightcurves.npz', allow_pickle=True)}
exps = list(Z['v1']['exps']); assert all(list(z['exps']) == exps for z in Z.values())
mjd = Z['v1']['mjd']; t = (mjd - mjd.min()) * 24
point = np.array([e[16:19] + e[19:] for e in exps])
fr = np.linspace(1 / 12, 1 / 0.3, 4000)

def analyse(F):
    """F: one light curve (720). dither-corrected ratio, rms, LS, deepest 30-min dip."""
    F = F.astype(np.float64); r = F / np.nanmedian(F)
    for p in np.unique(point):
        k = point == p; r[k] /= np.nanmedian(r[k])
    ok = np.isfinite(r); cov = ok.mean()
    if ok.sum() < 300: return dict(cov=cov), r
    med = np.nanmedian(r); s = 1.4826 * np.nanmedian(np.abs(r - med))
    o = ok & (np.abs(r - med) < 6 * s + 0.02)
    ls = LombScargle(t[o], r[o]); pw = ls.power(fr, method='fast'); q = np.argmax(pw)
    rs = pd.Series(np.where(ok, r, np.nan)).rolling(3, center=True, min_periods=2).median().values   # ~3 exposures ~ 30 min
    return dict(cov=cov, rms=s, period_h=1 / fr[q], ls_power=pw[q], ls_over_med=pw[q] / np.median(pw),
                ls_amp=np.ptp(ls.model(t[o], fr[q])), dip=1 - np.nanmin(rs)), r

rows, curves = [], {}
for i, tg in T.reset_index(drop=True).iterrows():
    for name, z in Z.items():
        idx = tg.id1 if name == 'v1' else tg.id2
        meas = z['measured']
        if idx < 0 or idx not in set(meas):
            rows.append(dict(target=tg['name'], method=name, status='not measured' if idx >= 0 else 'not in v2 master')); continue
        st, r = analyse(z['F'][idx]); curves[(i, name)] = r
        rows.append(dict(target=tg['name'], kind=tg.kind, note=tg.note, flux=tg.flux1, method=name, status='ok', **st))
D = pd.DataFrame(rows); D.to_csv(OUT / 'var_recover_v2.csv', index=False)
pd.set_option('display.width', 250); pd.set_option('display.max_colwidth', 40)
print(D.groupby('method').status.value_counts().unstack(fill_value=0))
P = D[D.status == 'ok'].pivot(index='target', columns='method', values=['ls_over_med', 'ls_amp', 'period_h', 'dip', 'rms'])
print(P.to_string(float_format=lambda v: f'{v:.3g}'))
# --- plots
ok3 = D[D.status == 'ok'].groupby('target').method.nunique(); both = ok3[ok3 == 3].index
fig, a = plt.subplots(1, 3, figsize=(14, 4.2))
for ax, col, lab in zip(a, ['ls_amp', 'ls_over_med', 'dip'], ['LS model amplitude', 'LS power / median', 'deepest 30-min dip']):
    for mth, c in (('v2-A', 'C1'), ('v2-B', 'C2')):
        x = P.loc[both, (col, 'v1')]; y = P.loc[both, (col, mth)]
        ax.loglog(x.clip(1e-4), y.clip(1e-4), 'o', color=c, label=mth)
    lim = ax.get_xlim(); ax.plot(lim, lim, 'k:', lw=.8); ax.set_xlabel(f'v1 {lab}'); ax.set_ylabel(f'v2 {lab}'); ax.legend()
fig.suptitle(f'v1 variables re-measured in v2 DIA ({len(both)} targets measured by all three)'); fig.tight_layout(); fig.savefig(OUT / 'var_recover_v2_ls.png', dpi=130)
big = P.loc[both].sort_values(('ls_over_med', 'v1'), ascending=False).index[:8]
ti = {tg['name']: i for i, tg in T.reset_index(drop=True).iterrows()}
fig, a = plt.subplots(len(big), 1, figsize=(12, 1.8 * len(big)), sharex=True)
for ax, nm in zip(np.atleast_1d(a), big):
    for k, (mth, c) in enumerate((('v1', 'k'), ('v2-A', 'C1'), ('v2-B', 'C2'))):
        ax.plot(t, curves[(ti[nm], mth)] + 0.0 * k, '.', ms=2, color=c, label=mth, alpha=.7)
    ax.set_ylabel(nm[:18], fontsize=6); lo, hi = np.nanpercentile(curves[(ti[nm], 'v1')], [1, 99]); ax.set_ylim(lo - .01, hi + .01)
np.atleast_1d(a)[0].legend(ncol=3, fontsize=7); np.atleast_1d(a)[-1].set_xlabel('hours'); fig.tight_layout(); fig.savefig(OUT / 'var_recover_v2_lc.png', dpi=120)
