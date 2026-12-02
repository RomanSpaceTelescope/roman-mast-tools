"""Can you see star-mode CRNL in star cutouts? One SCA, all 3 pointings, LED 300 and 3000.
R = N_e - O_other - kP_run (run's own pedestal), template/centroids from O_t; one global shift per
exposure removed through the ePSF. Model M = tool's CRNL model at that SCA's joint alpha, k.
usage: python scripts/lolo34/star_cutouts_crnl.py RUN_DIR SCA FIG_DIR"""
import json, os, sys
import numpy as np
from astropy.io import fits
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, os.getcwd()); sys.path.insert(0, os.path.join(os.getcwd(), 'scripts', 'lolo34'))
import roman_lolo_fit as L
import stacks as ST

run, SCA, fd = sys.argv[1], int(sys.argv[2]), sys.argv[3]; os.makedirs(fd, exist_ok=True)
R0 = ST.R; IN_AP = ST.IN_AP
LEVS = (300, 3000)
c44 = lambda a: 100 * (10 ** (4.4 * (a - 1)) - 1)
infos = L.read_inventory(f'{run}/lolo_files.csv')
sets = {s.label: s for s in L.find_sets(infos)}
rd = lambda f: L.read_arrays(f, None, 'data')
data = {c: dict(Rn=[], Mn=[], Sn=[], F=[]) for c in LEVS + (0,)}
alphas = []
for p in (1, 2, 3):
    lab = f'0102406034001002001_f106_p{p}'
    ls = sets[lab]
    fj = json.load(open(f'{run}/{lab}/sca_{SCA:02d}/fit.json'))
    al = fj['joint']['star']['alpha']; alphas.append((al, fj['joint']['star']['alpha_err']))
    kk = {l['counts']: fj['joint']['star']['k'][i] for i, l in enumerate(fj['levels'])}
    O = [rd(f) for f in ls.exposures(ls.off_visit, SCA)]
    bad0 = L.bad_mask(O[0][2], O[1][2]) | ~np.isfinite(O[0][0]) | ~np.isfinite(O[1][0])
    sky = [float(np.nanmedian(o[0][~bad0])) for o in O]
    tpl = []
    for t in (0, 1):
        d = ST.template(O[t][0], O[t][1], bad0, sky[t])
        E = ST.build_epsf(d['T'] / d['F'][:, None, None], d['x0'], d['y0'])
        for _ in range(3):
            d['x0'], d['y0'], _a = ST.fit_centroids(E, d['T'] / d['F'][:, None, None], d['sig'] / d['F'][:, None, None], d['x0'], d['y0'])
            E = ST.build_epsf(d['T'] / d['F'][:, None, None], d['x0'], d['y0'])
        d['E'] = E; tpl.append(d)
    # lamp-off null: O2 - O1 on stars of O1 (centroids from O1: only for display, no shift removal)
    d = tpl[0]
    Rs = ST.stamps(O[1][0], d['y'], d['x']) - ST.stamps(O[0][0], d['y'], d['x'])
    Ss = np.hypot(ST.stamps(O[1][1], d['y'], d['x']), ST.stamps(O[0][1], d['y'], d['x']))
    c = np.nanmedian(Rs[:, ST.ANN], 1)
    data[0]['Rn'].append((Rs - c[:, None, None]) / d['F'][:, None, None]); data[0]['Sn'].append(Ss / d['F'][:, None, None])
    data[0]['Mn'].append(np.zeros_like(Rs)); data[0]['F'].append(d['F'])
    for v in ls.on_visits:
        fl = ls.exposures(v, SCA); cnt = fl[0].counts
        if cnt not in LEVS:
            continue
        Nall = [rd(f) for f in fl]
        kP = ((Nall[0][0] + Nall[1][0]) / 2 - (O[0][0] + O[1][0]) / 2
              - fits.getdata(f'{run}/{lab}/sca_{SCA:02d}/delta_minus_pedestal_counts{cnt}.fits')).astype(np.float32)
        for N in Nall:
            parts = []
            for t, o in ((0, 1), (1, 0)):
                d = tpl[t]
                Rs = ST.stamps(N[0] - kP, d['y'], d['x']) - ST.stamps(O[o][0], d['y'], d['x'])
                Ss = np.hypot(ST.stamps(N[1], d['y'], d['x']), ST.stamps(O[o][1], d['y'], d['x']))
                Rn, sn = Rs / d['F'][:, None, None], Ss / d['F'][:, None, None]
                f = ST.shift_fit(d['E'], Rn, sn, d['x0'], d['y0'])
                parts.append((d, Rn, sn, f))
            F_all = np.concatenate([q[0]['F'] for q in parts])
            br = F_all > np.percentile(F_all, 66)
            gx = np.median(np.concatenate([q[3]['dx'] for q in parts])[br]); gy = np.median(np.concatenate([q[3]['dy'] for q in parts])[br])
            for d, Rn, sn, f in parts:
                Rn = Rn - ST.shift_model(d['E'], d['x0'], d['y0'], np.full(len(Rn), gx), np.full(len(Rn), gy))
                # model: what the fitted CRNL predicts on these pixels (as the tool's star_residuals)
                S = d['T'] + sky[tpl.index(d)]
                Ps = ST.stamps(kP, d['y'], d['x']) / kk[cnt]
                M = L.delta_model(S, L.true_pedestal(Ps, sky[tpl.index(d)], al, kk[cnt]), al) - kk[cnt] * Ps
                data[cnt]['Rn'].append(Rn); data[cnt]['Sn'].append(sn); data[cnt]['Mn'].append(M / d['F'][:, None, None]); data[cnt]['F'].append(d['F'])
            print(f'p{p} {cnt}:{fl.index(N) + 1 if False else ""} global shift ({gx:+.3f},{gy:+.3f})', flush=True)
        del Nall, kP
    del O
for c in data:
    for k in data[c]:
        data[c][k] = np.concatenate(data[c][k])
a = np.array(alphas); aw = 1 / a[:, 1] ** 2; al_m = float((a[:, 0] * aw).sum() / aw.sum())
print(f'SCA {SCA}: alpha per pointing {a[:, 0].round(5)}, mean {al_m:.5f} = {c44(al_m):+.2f} % per 4.4 dex')

cut = np.s_[:, R0 - 5:R0 + 6, R0 - 5:R0 + 6]
# ---- figure
fig = plt.figure(figsize=(22, 20))
gs = fig.add_gridspec(4, 1, height_ratios=[2.2, 1.2, 1.2, 1.6], hspace=0.25)
# 1. individual cutouts, LED 3000, R/sigma, 48 stars spread over flux
d3 = data[3000]; F = d3['F']; o = np.argsort(F); pick = o[np.linspace(0, len(o) - 1, 48).astype(int)]
g1 = gs[0].subgridspec(4, 12, wspace=0.05, hspace=0.25)
for i, j in enumerate(pick):
    ax = fig.add_subplot(g1[i // 12, i % 12])
    ax.imshow((d3['Rn'][j] / d3['Sn'][j])[R0 - 5:R0 + 6, R0 - 5:R0 + 6], origin='lower', cmap='RdBu_r', vmin=-3, vmax=3)
    ap = 100 * np.nansum(d3['Rn'][j][IN_AP]); mp = 100 * np.nansum(d3['Mn'][j][IN_AP])
    ax.set_title(f'F={F[j]:.0f}\n{ap:+.1f}% (model {mp:+.1f})', fontsize=6.5); ax.set_xticks([]); ax.set_yticks([])
fig.text(0.5, 0.905, f'(1) individual stars, LED 3000, R/σ (±3): faint → bright. Title: lamp-off flux (DN/s, 3-px), '
         f'aperture ΣR/F and the CRNL model\'s prediction', ha='center', fontsize=11)
# 2-3. flux-bin stacks: data, model, data - model, for LED 300 and 3000
edges = np.geomspace(np.percentile(data[3000]['F'], 1), np.percentile(data[3000]['F'], 99.5), 7)
for row, c in ((1, 300), (2, 3000)):
    dd = data[c]
    g = gs[row].subgridspec(3, 6, wspace=0.05, hspace=0.15)
    for b in range(6):
        sel = (dd['F'] >= edges[b]) & (dd['F'] < edges[b + 1])
        st = 100 * np.nanmedian(dd['Rn'][sel][cut], 0); mo = 100 * np.nanmedian(dd['Mn'][sel][cut], 0)
        for r_, (im, lab) in enumerate(((st, 'data'), (mo, 'model'), (st - mo, 'data − model'))):
            ax = fig.add_subplot(g[r_, b]); ax.imshow(im, origin='lower', cmap='RdBu_r', vmin=-0.6, vmax=0.6)
            ax.set_xticks([]); ax.set_yticks([])
            if r_ == 0: ax.set_title(f'LED {c}: F {edges[b]:.0f}–{edges[b + 1]:.0f} DN/s, n={sel.sum()}', fontsize=8)
            if b == 0: ax.set_ylabel(lab, fontsize=8)
fig.text(0.5, 0.635, '(2) median R/F per flux bin (±0.6 %), one global shift per exposure removed; model = roman-lolo CRNL at this SCA\'s α', ha='center', fontsize=11)
# 4. aperture flux change vs flux
g4 = gs[3].subgridspec(1, 3, wspace=0.25)
for i, c in enumerate((0, 300, 3000)):
    ax = fig.add_subplot(g4[i]); dd = data[c]
    ap = 100 * np.nansum(dd['Rn'][:, IN_AP], 1); mp = 100 * np.nansum(dd['Mn'][:, IN_AP], 1)
    ax.scatter(dd['F'], ap, s=2, c='0.75', rasterized=True, label='each star')
    e = np.geomspace(np.percentile(dd['F'], 1), np.percentile(dd['F'], 99.5), 12); xc = np.sqrt(e[:-1] * e[1:])
    med = [np.median(ap[(dd['F'] >= e[k]) & (dd['F'] < e[k + 1])]) for k in range(11)]
    err = [1.2533 * 1.4826 * np.median(np.abs(ap[q] - np.median(ap[q]))) / np.sqrt(q.sum()) for q in [((dd['F'] >= e[k]) & (dd['F'] < e[k + 1])) for k in range(11)]]
    ax.errorbar(xc, med, err, fmt='ko-', ms=4, label='binned median (data)')
    if c:
        mm = [np.median(mp[(dd['F'] >= e[k]) & (dd['F'] < e[k + 1])]) for k in range(11)]
        ax.plot(xc, mm, 'r-', lw=2, label=f'model, α = {al_m:.4f} ({c44(al_m):+.1f} % per 4.4 dex)')
    ax.axhline(0, color='b', lw=1, ls='--', label='α = 1 (linear)')
    ax.set(xscale='log', ylim=(-4, 4), xlabel='lamp-off star flux, 3-px aperture (DN/s)', ylabel='Σ_{r≤3} R/F (%)',
           title='lamp-off null: O2 − O1' if c == 0 else f'LED {c} (pedestal ≈ {c / 10:.0f} DN/s)')
    ax.grid(alpha=.3); ax.legend(fontsize=7)
fig.text(0.5, 0.335, '(3) star flux change on − off in the 3-px aperture, every star of 3 pointings × 2 exposures × 2 lamp-off halves',
         ha='center', fontsize=11)
fig.suptitle(f'SCA {SCA:02d}, program 1024 pass 34 F106: is the star-mode CRNL visible? (3-dither pedestal run, joint '
             f'α = {al_m:.4f}, {c44(al_m):+.2f} % per 4.4 dex)', fontsize=13, y=0.93)
fig.savefig(f'{fd}/star_cutouts_crnl_sca{SCA:02d}.png', dpi=90, bbox_inches='tight')
print('wrote', f'{fd}/star_cutouts_crnl_sca{SCA:02d}.png')

# ---- dedicated median-stack figure: fainter half of the stars, big panels + radial profiles
def radial(img):
    r = np.hypot(*np.mgrid[-R0:R0 + 1, -R0:R0 + 1]).round().astype(int)
    return np.array([np.nanmean(img[r == k]) for k in range(R0 + 1)])

out = {}
fig, ax = plt.subplots(3, 4, figsize=(17, 12.5), gridspec_kw=dict(height_ratios=[1, 1, 0.9]))
for row, c in enumerate((3000, 300)):
    dd, dn = data[c], data[0]
    faint = dd['F'] < np.median(dd['F']); fn = dn['F'] < np.median(dn['F'])
    st = 100 * np.nanmedian(dd['Rn'][faint], 0); mo = 100 * np.nanmedian(dd['Mn'][faint], 0)
    nu = 100 * np.nanmedian(dn['Rn'][fn], 0)
    ns = 100 * 1.2533 * 1.4826 * np.nanmedian(np.abs(dd['Rn'][faint] - st / 100), 0) / np.sqrt(faint.sum())
    out.update({f'{c}_data': st, f'{c}_model': mo, f'{c}_noise': ns, 'null': nu})
    v = max(0.3, float(np.nanpercentile(np.abs(mo), 99.5)) * 1.2)
    for k, (im, lab) in enumerate(((st, f'data (median of {faint.sum()} stars)'), (mo, f'model, α = {al_m:.4f}'),
                                   (st - mo, 'data − model'), (nu, 'lamp-off null O2 − O1'))):
        h = ax[row, k].imshow(im[R0 - 6:R0 + 7, R0 - 6:R0 + 7], origin='lower', cmap='RdBu_r', vmin=-v, vmax=v)
        ax[row, k].set_title(f'LED {c}: {lab}', fontsize=9); ax[row, k].set_xticks([]); ax[row, k].set_yticks([])
        a_ = np.nansum(im[IN_AP]); ax[row, k].text(0.03, 0.03, f'Σ r≤3: {a_:+.2f} %', transform=ax[row, k].transAxes, fontsize=9)
    fig.colorbar(h, ax=ax[row, :].tolist(), fraction=0.015, label='median R/F (% of star flux per px)')
    a = ax[2, row * 2]; rr = np.arange(R0 + 1)
    a.errorbar(rr, radial(st), radial(ns) / np.sqrt(np.maximum(1, 2 * np.pi * rr)), fmt='ko-', ms=4, label='data')
    a.plot(rr, radial(mo), 'r-', lw=2, label='CRNL model'); a.plot(rr, radial(nu), 'b:', label='lamp-off null')
    a.axhline(0, color='.5', lw=.8); a.axvline(3, color='.7', lw=.8)
    a.set(xlabel='radius (px)', ylabel='azimuthal mean of R/F (%)', title=f'LED {c}: radial profile, fainter half'); a.grid(alpha=.3); a.legend(fontsize=8)
    a = ax[2, row * 2 + 1]
    for b, (lo, hi) in enumerate(zip(np.percentile(dd['F'], [0, 25, 50, 75]), np.percentile(dd['F'], [25, 50, 75, 100]))):
        q = (dd['F'] >= lo) & (dd['F'] <= hi)
        a.plot(rr, radial(100 * np.nanmedian(dd['Rn'][q], 0)), 'o-', ms=3, color=f'C{b}', label=f'data F {lo:.0f}–{hi:.0f}')
        a.plot(rr, radial(100 * np.nanmedian(dd['Mn'][q], 0)), '--', color=f'C{b}')
    a.axhline(0, color='.5', lw=.8); a.set(xlabel='radius (px)', title=f'LED {c}: by flux quartile (dashed = model)'); a.grid(alpha=.3); a.legend(fontsize=7)
fig.suptitle(f'SCA {SCA:02d}: median stacked star of the on − off difference (fainter half; 3 pointings, one global shift per '
             f'exposure removed), CRNL {c44(al_m):+.2f} % per 4.4 dex', fontsize=12)
fig.savefig(f'{fd}/median_stack_star_sca{SCA:02d}.png', dpi=100, bbox_inches='tight')
np.savez_compressed(f'{fd}/median_stack_star_sca{SCA:02d}.npz', alpha=al_m, **out)
print('wrote', f'{fd}/median_stack_star_sca{SCA:02d}.png')
