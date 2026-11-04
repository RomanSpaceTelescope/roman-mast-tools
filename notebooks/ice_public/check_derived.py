#!/usr/bin/env python
"""Checks of a derived release (make_derived_release.py) before adopting it.

1. r(lambda): focal-plane median and per-SCA spread of the detector reflectance,
   |r|, arg r and R = |r|^2, for the source release, the derived one and v1 (the
   release that matched F062 best), with the LED bands and filter ranges marked;
   max change of R inside / outside the LED bands; ice response P(lambda) at the last
   1043 epoch. -> r_lambda.png, r_lambda.csv
2. Keep rule: bootstrap over SCAs of the leave-one-SCA-out CV rms per filter, base vs
   the variant, and the paired difference. -> keep_rule.csv

    python -I check_derived.py DERIVED_DIR BASE_FIT_DIR VARIANT_FIT_DIR VARIANT OUT_DIR
"""
import glob
import json
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
import roman_ice_public as rip      # noqa: E402

der, base_dir, var_dir, var, out = sys.argv[1:6]
os.makedirs(out, exist_ok=True)
FILTERS = ('f062', 'f087', 'f106', 'f129', 'f146', 'f158', 'f184', 'f213')

# ----------------------------------------------------------------- 1. r(lambda)
lam = np.arange(480.0, 2340.0, 1.0)
g = ((np.arange(8) + 0.5) * 4096 / 8).astype(int)
gx, gy = [v.ravel() for v in np.meshgrid(g, g)]
models = {}
for name, ver in (('v3', 'v3'), ('derived', der), ('v1', 'v1')):
    m, core, man = rip.load_release(ver)
    per = []
    for sca in range(1, 19):
        r = m.reflectance(np.full(gx.size, sca), gx, gy, lam)        # (n, L)
        per.append(np.nanmedian(r.real, 0) + 1j * np.nanmedian(r.imag, 0))
    models[name] = (m, np.array(per))
leds = models['v3'][0].led_nodes_nm
rows = []
for name, (m, R) in models.items():
    for sca in range(18):
        for j in range(0, lam.size, 5):
            rows.append(dict(model=name, sca=sca + 1, lam_nm=lam[j], r_re=R[sca, j].real,
                             r_im=R[sca, j].imag))
pd.DataFrame(rows).to_csv(os.path.join(out, 'r_lambda.csv'), index=False)
in_led = np.zeros(lam.size, bool)
for j in range(leds.shape[0]):
    in_led |= (lam >= leds[j].min()) & (lam <= leds[j].max())
R3, Rd = np.abs(models['v3'][1]) ** 2, np.abs(models['derived'][1]) ** 2
dR = Rd - R3
rep = dict(max_abs_dR_in_led=float(np.nanmax(np.abs(dR[:, in_led]))),
           max_abs_dR_outside=float(np.nanmax(np.abs(dR[:, ~in_led]))),
           max_abs_dphase_rad=float(np.nanmax(np.abs(np.angle(models['derived'][1] / models['v3'][1])))),
           R_range_v3=[float(np.nanmin(R3)), float(np.nanmax(R3))],
           R_range_derived=[float(np.nanmin(Rd)), float(np.nanmax(Rd))],
           derived_R_negative_or_gt1=bool(np.any(Rd < 0) or np.any(Rd > 1)))
for lo, hi in ((480, 600), (645, 794), (871, 986), (1368, 1428), (1745, 2340)):
    s = (lam >= lo) & (lam < hi)
    rep[f'max_abs_dR_{lo}_{hi}'] = float(np.nanmax(np.abs(dR[:, s])))
    rep[f'max_abs_dphase_{lo}_{hi}'] = float(np.nanmax(np.abs(np.angle(
        models['derived'][1][:, s] / models['v3'][1][:, s]))))

fig, axs = plt.subplots(3, 1, figsize=(11, 10), sharex=True)
cols = {'v3': 'C0', 'derived': 'C3', 'v1': 'C2'}
labels = {'v3': 'v3', 'derived': f'v3 + {var}', 'v1': 'v1'}
for name, (m, R) in models.items():
    for ax, y in zip(axs, (np.abs(R) ** 2, np.unwrap(np.angle(R), axis=1))):
        med = np.nanmedian(y, 0)
        ax.plot(lam, med, color=cols[name], lw=1.2, label=labels[name])
        ax.fill_between(lam, np.nanpercentile(y, 10, 0), np.nanpercentile(y, 90, 0),
                        color=cols[name], alpha=0.15, lw=0)
for sca in range(18):
    axs[2].plot(lam, dR[sca] * 100, color='C3', lw=0.5, alpha=0.6)
axs[2].axhline(0, color='k', lw=0.5)
for ax in axs:
    for j in range(leds.shape[0]):
        ax.axvspan(leds[j].min(), leds[j].max(), color='gold', alpha=0.25, lw=0)
    for lo, hi in ((645, 794),):
        ax.axvspan(lo, hi, color='grey', alpha=0.08, lw=0)
axs[0].set_ylabel('R = |r|^2 (SCA medians, 10-90 %)')
axs[1].set_ylabel('arg r (rad, unwrapped)')
axs[2].set_ylabel(f'R({var}) - R(v3) (%, per SCA)')
axs[2].set_xlabel('wavelength (nm)  [gold: LED bands; grey: LED1-LED2 gap]')
axs[0].legend()
axs[0].set_title(f'detector reflectance: v3, v3 + {var} (stars + RCS), v1')
fig.tight_layout()
fig.savefig(os.path.join(out, 'r_lambda.png'), dpi=120)

# ----------------------------------------------------------------- 2. keep rule
def sca_scores(d, v):
    t = []
    for p in glob.glob(os.path.join(d, 'fits', f'{v}__sca_*.json')):
        j = json.load(open(p))
        for s in j['scores']:
            if s['set'] == 'test':
                t.append(dict(sca=int(j['fold'].split(':')[1]), filter=s['filter'], n=s['n'],
                              sq=s['rms_pct'] ** 2 * s['n']))
    return pd.DataFrame(t)


b = sca_scores(base_dir, 'base')
v = sca_scores(var_dir, var)
rng = np.random.default_rng(1)
krows = []
for f in FILTERS:
    bb = b[b['filter'] == f].set_index('sca').sort_index()
    vv = v[v['filter'] == f].set_index('sca').sort_index()
    scas = bb.index.intersection(vv.index).to_numpy()
    cv = lambda t, s: np.sqrt(t.loc[s, 'sq'].sum() / t.loc[s, 'n'].sum())
    boots = []
    for _ in range(2000):
        s = rng.choice(scas, scas.size)
        boots.append((cv(bb, s), cv(vv, s)))
    boots = np.array(boots)
    diff = boots[:, 1] - boots[:, 0]
    krows.append(dict(filter=f, base_cv=cv(bb, scas), variant_cv=cv(vv, scas),
                      base_err=boots[:, 0].std(), variant_err=boots[:, 1].std(),
                      diff=cv(vv, scas) - cv(bb, scas), diff_err=diff.std(),
                      p_worse=float(np.mean(diff > 0))))
k = pd.DataFrame(krows)
k['verdict'] = np.where(k['diff'] < -k.diff_err, 'better',
                        np.where(k['diff'] > k.diff_err, 'WORSE', 'same'))
k.to_csv(os.path.join(out, 'keep_rule.csv'), index=False)
rep['keep_rule'] = k.round(4).to_dict('records')
json.dump(rep, open(os.path.join(out, 'checks.json'), 'w'), indent=1)
print(json.dumps({x: y for x, y in rep.items() if x != 'keep_rule'}, indent=1))
print(k.round(4).to_string(index=False))
