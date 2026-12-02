"""Predict ghost-order fluxes from the STPSF WFI09 throughput curves (lossless-filter picture).

Assumptions (stated so they can be argued with):
  * system throughput T_sys(lam) = T_f(lam) * T_rest(lam); T_rest varies slowly across one
    filter, so T_f = T_sys / max(T_sys) * TPEAK (TPEAK = in-band peak filter transmission).
  * one surface carries the filter coating and is lossless: r_coat = 1 - T_f / t_AR ~ 1 - T_f;
    the other surface is AR-coated with reflectance r_AR (one number for all filters).
  * order n = n extra round trips:  F_n / F_star = r_AR^n < (1 - T_f)^n >,
    where <.> is the average over the light that reaches the detector directly,
    weight w(lam) = S_phot(lam) * T_sys(lam), S_phot = photon spectrum of the star (black body).
usage: filter_bounce_predict.py BOUNCE_CSV OUT.png [TEFF] [TPEAK]
"""
import sys, csv, numpy as np
from astropy.io import fits
from scipy.optimize import minimize_scalar
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams["font.family"] = "serif"
bcsv, out = sys.argv[1:3]
TEFF = float(sys.argv[3]) if len(sys.argv) > 3 else 4000.0     # Gaia BP-RP = 1.74 -> ~4000 K giant
TPEAK = float(sys.argv[4]) if len(sys.argv) > 4 else 0.95
FILTS = ["F087", "F146", "F158", "F213"]
fc = dict(F087="C0", F146="C3", F158="C2", F213="C1")
B = list(csv.DictReader(open(bcsv)))


def curve(f):
    t = fits.open(f"/home/mrizzo/stpsf-data/WFI/filters/WFI09/{f}_throughput.fits")[1].data
    lam = t["WAVELENGTH"] * 1e-4; T = t["THROUGHPUT"]          # micron
    return lam, T


def moments(f, nmax=5):
    lam, T = curve(f)
    Tf = np.clip(T / T.max() * TPEAK, 0, 1)
    x = 1.4388e4 / (lam * TEFF)
    S = lam ** -4 / np.expm1(x)                                  # photons per d(lam), B_lam * lam
    w = S * T
    return np.array([np.trapz(w * (1 - Tf) ** n, lam) / np.trapz(w, lam) for n in range(1, nmax + 1)]), lam, Tf, w


meas = {f: (np.mean([float(r["F1_over_star"]) for r in B if r["filter"] == f]),
            np.mean([float(r["q"]) for r in B if r["filter"] == f]),
            np.mean([float(r["F2_over_star"]) for r in B if r["filter"] == f])) for f in FILTS}
M = {f: moments(f) for f in FILTS}


def pred(f, rAR):
    m = M[f][0]; n = np.arange(1, 6)
    return rAR ** n * m


def cost(lr):   # fit orders 1 and 2 of all filters in log
    r = np.exp(lr)
    return sum((np.log(pred(f, r)[0]) - np.log(meas[f][0])) ** 2 +
               (np.log(pred(f, r)[1]) - np.log(meas[f][2])) ** 2 for f in FILTS)


best = minimize_scalar(cost, bounds=(np.log(1e-3), np.log(1.0)), method="bounded")
rAR = float(np.exp(best.x))
print(f"Teff={TEFF:.0f} K  TPEAK={TPEAK}  best r_AR = {rAR:.4f}  (rms log err {np.sqrt(best.fun/8):.2f})")
for f in FILTS:
    p = pred(f, rAR)
    print(f"{f}: <(1-Tf)>={M[f][0][0]:.4f} <(1-Tf)^2>={M[f][0][1]:.4f}  pred F1={p[0]:.2e} q_eff={p[1]/p[0]:.3f}"
          f" | meas F1={meas[f][0]:.2e} q={meas[f][1]:.3f}")
    # rAR needed per filter from F1 alone
    print(f"      r_AR from F1 alone = {meas[f][0]/M[f][0][0]:.4f}; from q alone = "
          f"{meas[f][1] * M[f][0][0] / M[f][0][1]:.4f}")

fig, ax = plt.subplots(1, 3, figsize=(18, 5.3))
for f in FILTS:
    lam, Tf, w = M[f][1], M[f][2], M[f][3]
    ax[0].plot(lam, Tf, color=fc[f], lw=2, label=f)
    ax[0].plot(lam, w / w.max() * (1 - Tf) ** 2 / max(((1 - Tf) ** 2 * w / w.max()).max(), 1e-9) * 0.5,
               color=fc[f], lw=1, ls="--")
ax[0].set_xlabel("wavelength [$\\mu$m]"); ax[0].set_ylabel("filter transmission $T_f$ (STPSF WFI09, scaled)")
ax[0].set_title("solid: $T_f$;  dashed: where order-2 ghost light comes from\n"
                "($w\\,(1-T_f)^2$, scaled): the band edges", fontsize=10)
ax[0].legend(); ax[0].set_xlim(0.7, 2.4)
n = np.arange(1, 6)
for f in FILTS:
    ax[1].semilogy(n, pred(f, rAR), "-", color=fc[f], lw=2, label=f"{f} predicted")
    bb = [r for r in B if r["filter"] == f]
    ax[1].semilogy(n, np.mean([[float(r[f"F{k}_over_star"]) for k in n] for r in bb], 0), ":", color=fc[f], lw=2)
    ax[1].semilogy([1], [meas[f][0]], "o", color=fc[f], mec="k")
ax[1].set_xlabel("ghost order n"); ax[1].set_ylabel("ghost flux / star flux"); ax[1].set_ylim(1e-8, 1e-2)
ax[1].set_title(f"solid: lossless-filter prediction, one $r_{{AR}}$ = {rAR:.3f}\n"
                "dotted: fitted bounce model (points: order 1)", fontsize=10)
ax[1].legend(fontsize=8)
x = np.arange(len(FILTS))
ax[2].bar(x - 0.2, [meas[f][1] for f in FILTS], 0.4, color=[fc[f] for f in FILTS], label="measured q")
ax[2].bar(x + 0.2, [pred(f, rAR)[1] / pred(f, rAR)[0] for f in FILTS], 0.4, color=[fc[f] for f in FILTS],
          alpha=0.4, hatch="//", label="predicted F2/F1")
ax[2].set_xticks(x); ax[2].set_xticklabels(FILTS); ax[2].set_ylabel("flux ratio per extra round trip")
ax[2].set_title("decline per order: measured vs predicted", fontsize=10); ax[2].legend()
fig.suptitle(f"Lossless-filter ghost prediction from STPSF throughput (T$_{{eff}}$ = {TEFF:.0f} K, peak $T_f$ = {TPEAK})", fontsize=13)
fig.tight_layout(); fig.savefig(out, dpi=95)
