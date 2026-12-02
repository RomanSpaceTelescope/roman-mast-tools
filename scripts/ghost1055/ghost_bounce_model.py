"""Multiple-bounce ghost model fitted to the halo-subtracted residual of each frame.

Physical picture (filter = plate with two partly reflecting surfaces):
  ghost order n = light that made n extra round trips inside the filter
  * flux     F_n = F_star * A * q**n         q = R1*R2 (round-trip reflectance), A = rest
  * centre   c_n = star + c0 + n * d         (fixed lateral walk per round trip, tilted beam)
  * radius   R_n = R0 + n * rho              (fixed extra defocus per round trip)
  * shape    uniform pupil disk (struts ignored), soft 1.5-px edge
  fitted with a local constant background b, on pixels > 150 px from the star, not
  masked, inside the union of the order-1..NMAX disks grown by 40 px.

usage: python ghost_bounce_model.py MEASDIR CIRCLES_JSON OUTDIR
  MEASDIR      : ghost_measure.py output (*_resid.npz, ghost_results.csv for the star flux)
  CIRCLES_JSON : refine_circles.py output (start values for d, rho, R0)
Writes bounce_fit.csv (one row per frame) and per-frame data/model/residual figures.
"""
import sys, os, csv, glob, json, numpy as np
from scipy.optimize import least_squares
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams["font.family"] = "serif"
NMAX = 5          # orders modelled (order 5 is predicted, partly off the residual box)
STAR0 = (2232.46, 1854.09)
STEP = 2          # use every 2nd pixel in x and y (speed)


def disks(p, xx, yy, sx, sy, nmax=NMAX):
    dx, dy, c0x, c0y, R0, rho, lnA, lnq, b = p
    out = []
    for n in range(1, nmax + 1):
        cx, cy = sx + c0x + n * dx, sy + c0y + n * dy
        R = max(R0 + n * rho, 3.0)
        r = np.hypot(xx - cx, yy - cy)
        shape = 1.0 / (1.0 + np.exp((r - R) / 1.5))
        out.append((n, cx, cy, R, shape))
    return out


def model(p, xx, yy, sx, sy, fstar, nmax=NMAX):
    *_, lnA, lnq, b = p
    m = np.full(xx.shape, b, float)
    for n, cx, cy, R, shape in disks(p, xx, yy, sx, sy, nmax):
        sb = fstar * np.exp(lnA + n * lnq) / (np.pi * R ** 2)
        m += sb * shape
    return m


def main():
    meas, circ, out = sys.argv[1:4]; os.makedirs(out, exist_ok=True)
    C = json.load(open(circ))
    cen = np.array([c["refined"][:2] for c in C], float) - np.array(STAR0)
    rad = np.array([c["refined"][2] for c in C], float)
    n = np.arange(1, len(C) + 1)
    # start values from straight-line fits of the user/refined circles vs order
    dx0, c0x0 = np.polyfit(n, cen[:, 0], 1); dy0, c0y0 = np.polyfit(n, cen[:, 1], 1)
    rho0, R00 = np.polyfit(n, rad, 1)
    print(f"start: d=({dx0:.1f},{dy0:.1f}) c0=({c0x0:.1f},{c0y0:.1f}) rho={rho0:.1f} R0={R00:.1f}")
    star = {r["label"]: (r["filter"], float(r["star_flux_wing_dns"]))
            for r in csv.DictReader(open(f"{meas}/ghost_results.csv"))}
    rows = []
    for f in sorted(glob.glob(f"{meas}/*_resid.npz")):
        lab = os.path.basename(f).replace("_resid.npz", "")
        filt, fstar = star[lab]
        z = np.load(f)
        cut, mod0, spk = z["cut"], z["model"], z["spk"]
        xa, ya, sx, sy = int(z["xa"]), int(z["ya"]), float(z["sx"]), float(z["sy"])
        good = (cut != 0) & ~spk & np.isfinite(cut)
        resid = cut - mod0
        yy, xx = np.indices(cut.shape); xx = (xx + xa).astype(float); yy = (yy + ya).astype(float)
        p0 = np.array([dx0, dy0, c0x0, c0y0, R00, rho0, np.log(3e-4), np.log(0.3), 0.0])
        # fit region from the start geometry (fixed during the fit)
        reg = np.zeros(cut.shape, bool)
        for nn, cx, cy, R, _ in disks(p0, xx, yy, sx, sy):
            reg |= np.hypot(xx - cx, yy - cy) < R + 40
        m = reg & good & (np.hypot(xx - sx, yy - sy) > 150)
        m[::STEP, :] &= True; sub = np.zeros_like(m); sub[::STEP, ::STEP] = True; m &= sub
        X, Y, D = xx[m], yy[m], resid[m]
        # robust scale for the residuals (halo leftovers are not Gaussian)
        sig = 1.4826 * np.median(np.abs(D - np.median(D)))

        def fun(p):
            return (model(p, X, Y, sx, sy, fstar) - D) / sig

        lo = [dx0 - 30, dy0 - 30, -40, -40, -60, rho0 - 25, np.log(1e-7), np.log(1e-4), -5]
        hi = [dx0 + 30, dy0 + 30, 40, 40, 60, rho0 + 25, np.log(1e-1), np.log(0.99), 5]
        res = least_squares(fun, p0, bounds=(lo, hi), loss="soft_l1", f_scale=2.0)
        p = res.x
        J = res.jac; cov = np.linalg.pinv(J.T @ J) * np.mean(res.fun ** 2)
        pe = np.sqrt(np.diag(cov))
        dx, dy, c0x, c0y, R0, rho, lnA, lnq, b = p
        row = dict(label=lab, filter=filt, dx=dx, dy=dy, step_px=np.hypot(dx, dy),
                   c0x=c0x, c0y=c0y, R0=R0, rho=rho, A=np.exp(lnA), q=np.exp(lnq),
                   q_err=np.exp(lnq) * pe[7], A_err=np.exp(lnA) * pe[6], bkg=b,
                   **{f"F{k}_over_star": np.exp(lnA + k * lnq) for k in range(1, NMAX + 1)},
                   sum_over_star=sum(np.exp(lnA + k * lnq) for k in range(1, NMAX + 1)),
                   R_per_surface_if_equal=np.sqrt(np.exp(lnq)), cost=res.cost, npix=int(m.sum()))
        rows.append(row)
        print(lab, filt, f"q={row['q']:.3f}+-{row['q_err']:.3f} A={row['A']:.2e} "
              f"F1={row['F1_over_star']:.2e} step={row['step_px']:.1f} rho={rho:.1f} R0={R0:.1f}", flush=True)
        # figure: data / model / data-model around the ghosts
        from scipy import ndimage
        full_m = model(p, xx, yy, sx, sy, fstar)
        dat = ndimage.median_filter(np.where(good, resid, 0), 5)
        fig, ax = plt.subplots(1, 3, figsize=(18, 6.2))
        ext = (xa, xa + cut.shape[1], ya, ya + cut.shape[0])
        vmax = np.percentile(full_m[reg] - b, 99) if reg.any() else 1
        for a, img, t in [(ax[0], np.where(good, dat, np.nan), "data (image $-$ halo)"),
                          (ax[1], full_m, f"bounce model: q = {row['q']:.2f}, A = {row['A']:.1e}"),
                          (ax[2], np.where(good, dat - full_m, np.nan), "data $-$ model")]:
            a.imshow(img, origin="lower", cmap="gray_r", vmin=-0.3 * vmax, vmax=vmax, extent=ext)
            for nn, cx, cy, R, _ in disks(p, np.zeros(1), np.zeros(1), sx, sy):
                a.add_patch(plt.Circle((cx, cy), R, fill=False, color=f"C{nn}", lw=1.2))
            a.set_xlim(sx - 100, sx + 950); a.set_ylim(sy - 650, sy + 250); a.set_title(t)
            a.plot(sx, sy, "b+", ms=14)
        fig.suptitle(f"{lab} {filt}"); fig.tight_layout()
        fig.savefig(f"{out}/{lab}_bounce.png", dpi=75); plt.close(fig)
    with open(f"{out}/bounce_fit.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)


if __name__ == "__main__":
    main()
