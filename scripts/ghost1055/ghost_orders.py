"""Joint fit of the 4 ghost orders (user-marked circles, F146 0001) in every frame.

usage: python ghost_orders.py MEASDIR OUTDIR
MEASDIR = output of ghost_measure.py (per-frame *_resid.npz + ghost_results.csv).

Model inside the fit region (union of the 4 disks grown by 60 px):
    resid(x, y) = sum_k a_k * disk_k(x, y) + b0 + b1*(x - xs) + b2*(y - ys)
disk_k = 1 inside circle k. The overlaps are shared correctly: a pixel inside orders 2 and 3
gets a_2 + a_3. Ghost flux_k = a_k * area_k (DN/s), with masked pixels (spikes, detector
blobs) simply left out of the fit.
Error: rotate the whole 4-disk pattern about the star by 14 other angles (avoiding
the real ghosts), refit, and take the MAD scatter of each order's flux. The median of the
rotated fits is NOT subtracted: the halo has bright/dark sectors between spikes, so that
median measures halo structure, and subtracting it made every flux negative (orders run 1).
"""
import sys, os, csv, glob, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams["font.family"] = "serif"

STAR0 = (2232.46, 1854.09)                       # F146 0001 star position
import json as _json
ORDERS_USER = [("1", 2366, 1798, 75), ("2", 2489, 1749, 121),
               ("3", 2624, 1705, 180), ("4", 2757, 1652, 250)]   # read off the user's marked PNG
ORDERS = ORDERS_USER
if os.environ.get("GHOST_CIRCLES"):                               # refine_circles.py output
    ORDERS = [(r["order"], *r["refined"]) for r in _json.load(open(os.environ["GHOST_CIRCLES"]))]
COLS = ["C3", "C2", "C0", "C1"]


def fit(resid, good, xx, yy, discs, sx, sy, rmin=150):
    """Background = median of the ring 20-80 px outside the union of disks (r > rmin from the
    star); then non-negative least squares for the disk amplitudes on union pixels (r > rmin).
    (v1 fitted a plane jointly: the plane soaked up the inner-halo sectors and drove the disks
    negative.)"""
    from scipy.optimize import nnls
    from scipy import ndimage
    D = [(np.hypot(xx - x, yy - y) < R) for (x, y, R) in discs]
    union = np.any(D, axis=0)
    far = np.hypot(xx - sx, yy - sy) > rmin
    dist_out = ndimage.distance_transform_edt(~union)
    ring = (dist_out > 20) & (dist_out < 80) & good & far
    bg = np.median(resid[ring]) if ring.sum() > 100 else 0.0
    m = union & good & far
    A = np.column_stack([d[m].astype(float) for d in D])
    a, _ = nnls(A, resid[m] - bg)
    coef = np.concatenate([a, [bg]])
    return np.array([a[k] * np.pi * discs[k][2] ** 2 for k in range(len(discs))]), coef


def main():
    meas, out = sys.argv[1], sys.argv[2]; os.makedirs(out, exist_ok=True)
    star = {}
    for r in csv.DictReader(open(f"{meas}/ghost_results.csv")):
        star[r["label"]] = (r["filter"], float(r["star_flux_wing_dns"]), float(r["star_mag_wing"]),
                            float(r["star_mag_wing_err"]), float(r["star_mag_2mass"]))
    rows = []
    for f in sorted(glob.glob(f"{meas}/*_resid.npz")):
        lab = os.path.basename(f).replace("_resid.npz", "")
        filt, fstar, mstar, mstar_e, m2m = star[lab]
        z = np.load(f)
        cut, model, spk = z["cut"], z["model"], z["spk"]
        xa, ya, sx, sy = int(z["xa"]), int(z["ya"]), float(z["sx"]), float(z["sy"])
        good = (cut != 0) & ~spk & np.isfinite(cut)
        resid = np.where(good, cut - model, 0.0)
        yy, xx = np.indices(cut.shape); xx = xx + xa; yy = yy + ya
        # ghost pattern moves with the star (same offsets as in F146 0001)
        discs = [(x - STAR0[0] + sx, y - STAR0[1] + sy, R) for (_, x, y, R) in ORDERS]
        flux, coef = fit(resid, good, xx, yy, discs, sx, sy)
        trials = []
        for ang in np.deg2rad(np.arange(60, 330, 18)):       # 15 angles, away from the ghosts
            c, s = np.cos(ang), np.sin(ang)
            rd = [(sx + c * (x - sx) - s * (y - sy), sy + s * (x - sx) + c * (y - sy), R)
                  for (x, y, R) in discs]
            if all(R < x - xa < cut.shape[1] - R and R < y - ya < cut.shape[0] - R for x, y, R in rd):
                trials.append(fit(resid, good, xx, yy, rd, sx, sy)[0])
        trials = np.array(trials)
        off = np.median(trials, axis=0)
        err = 1.4826 * np.median(np.abs(trials - off), axis=0)
        fl = flux.copy()   # direct fit; rotated fits only give the error (their median is halo structure, not sky)
        tot, tot_e = fl.sum(), np.sqrt(np.sum(err ** 2))
        for k, (name, *_r) in enumerate(ORDERS + [("total", 0, 0, 0)]):
            v, e = (fl[k], err[k]) if k < 4 else (tot, tot_e)
            ratio = v / fstar
            rows.append(dict(label=lab, filter=filt, order=name, flux_dns=v, flux_err=e,
                             rot_median=(off[k] if k < 4 else off.sum()),
                             sb_dns_per_pix=(coef[k] if k < 4 else np.nan), ntrials=len(trials),
                             star_mag_wing=mstar, star_mag_2mass=m2m, ratio=ratio,
                             ratio_err=abs(ratio) * np.hypot(e / v if v else np.nan, mstar_e / 1.0857),
                             dmag=-2.5 * np.log10(ratio) if ratio > 0 else np.nan))
        print(lab, filt, "rot_median/star:", " ".join(f"{o/fstar:.1e}" for o in off), "|", " ".join(f"o{k+1}={fl[k]/fstar:.2e}+-{err[k]/fstar:.1e}" for k in range(4)),
              f"tot={tot/fstar:.2e}", flush=True)
        mod = np.zeros_like(resid)
        for k, (x, y, R) in enumerate(discs):
            mod += coef[k] * (np.hypot(xx - x, yy - y) < R)
        mod += coef[4]
        from scipy import ndimage
        sm = ndimage.median_filter(resid, 7)
        fig, ax = plt.subplots(1, 3, figsize=(18, 6.2))
        ext = (xa, xa + cut.shape[1], ya, ya + cut.shape[0]); v = 0.4 if filt == "F146" else 0.25
        for a, img, t in [(ax[0], sm, "data: image - halo"), (ax[1], mod, "4-disk model"),
                          (ax[2], np.where(good, sm - mod, np.nan), "data - model")]:
            a.imshow(np.arcsinh(img / 0.05), origin="lower", cmap="gray_r", vmin=-3, vmax=np.arcsinh(v / 0.05), extent=ext)
            for (x, y, R), col in zip(discs, COLS):
                a.add_patch(plt.Circle((x, y), R, fill=False, color=col, lw=1.5))
            a.set_xlim(sx - 150, sx + 850); a.set_ylim(sy - 550, sy + 300); a.set_title(t); a.plot(sx, sy, "b+", ms=14)
        fig.suptitle(f"{lab}: " + "  ".join(f"order {k+1}: {fl[k]/fstar:.1e}" for k in range(4)))
        fig.tight_layout(); fig.savefig(f"{out}/{lab}_orders.png", dpi=80); plt.close(fig)
        if lab.endswith("0001_wfi09_f146"):
            np.savez_compressed(f"{out}/f146_0001_fit.npz", resid=resid.astype(np.float32),
                                good=good, xa=xa, ya=ya, sx=sx, sy=sy, coef=coef)
    with open(f"{out}/ghost_orders.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)


if __name__ == "__main__":
    main()
