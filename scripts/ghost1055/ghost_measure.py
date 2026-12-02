"""Measure the optical ghost of the G=6.3 red giant on WFI09, program 1055 EP1.

usage: python ghost_measure.py OUTDIR file1_cal.asdf [file2 ...]

For each L2 frame with the star on the chip:
  1. halo model  = azimuthal median of the image around the star, in 4-px rings
                   (the median ignores the ghost and the thin spikes, which fill
                   only a small part of each ring)
  2. residual    = image - halo model      -> the ghost stands out
  3. ghost       = brightest smoothed blob in the residual at 80-600 px from the star;
                   centre + radius from the residual's radial profile around it;
                   flux = sum(residual in r<R_ap) - (residual median in an annulus) * npix;
                   error = scatter of the same aperture placed at 16 other angles
                   at the same distance from the star (empirical, includes halo errors)
  4. star flux, two ways:
     a) wing ratio: the star's background-subtracted ring profile at 25-70 px over that
        of two in-chip reference stars (2MASS AAA, J=11.9, 12.1) at r=35-80 px (global sky subtracted), times the
        reference star's 2MASS-predicted flux;
     b) its own 2MASS J,H,K (quality D, saturated: +-0.2-0.3 mag)
     Both converted to image units with the L2 photometry keywords.
Writes ghost_results.csv and per-frame figures.
"""
import sys, os, json, numpy as np, asdf
from scipy import ndimage
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams["font.family"] = "serif"

STAR = dict(ra=250.76759258663205, dec=36.509679961435864, J=4.214, H=3.486, K=3.134,
            eJ=0.294, eH=0.220, eK=0.328, RP=5.361)
REFS = [dict(ra=250.789568, dec=36.475277, J=11.940, H=11.535, K=11.474,
             eJ=0.022, eH=0.022, eK=0.020),
        dict(ra=250.726192, dec=36.543121, J=12.149, H=11.885, K=11.816,
             eJ=0.022, eH=0.022, eK=0.020)]
# by-eye initial ghost apertures (detector x, y, radius) per filter; refined by centroiding
GHOSTS = {"F146": [("A", 2400, 1730, 130), ("B", 2650, 1670, 215)],
          }
# the compact blobs at (2275,1815) and (2253,1750) are detector features (present with the
# star off-chip), so every filter is measured in the F146 pupil-ghost apertures
for _f in ["F087", "F158", "F213"]:
    GHOSTS[_f] = GHOSTS["F146"]
DETMASK = [(2595, 1455, 65), (2275, 1815, 25), (2253, 1750, 18)]    # fixed detector blemish (seen with the star off-chip)
# 2MASS Vega->AB offsets (Cohen+03 / Blanton+07), Gaia RP Vega->AB (Riello+21, ~0.36)
AB_OFF = dict(RP=0.36, J=0.91, H=1.39, K=1.85)
LAM = dict(RP=0.78, J=1.235, H=1.662, K=2.159)
PIVOT = dict(F062=0.620, F087=0.869, F106=1.060, F129=1.293, F158=1.577,
             F184=1.842, F213=2.125, F146=1.464)
STAR.pop("RP")  # RP not used (Gaia RP saturated-ish and outside most bands); J,H,K only


def ab_at(src, filt):
    """AB mag at the filter pivot: linear interpolation in log(lambda) of RP,J,H,K (AB)."""
    bands = [b for b in ["RP", "J", "H", "K"] if b in src]
    lx = np.log([LAM[b] for b in bands]); m = np.array([src[b] + AB_OFF[b] for b in bands])
    return float(np.interp(np.log(PIVOT[filt]), lx, m))


def ab_err(src, filt):
    lam = PIVOT[filt]
    if lam < LAM["J"]:
        return float(np.hypot(src["eJ"], 0.05))
    if lam < LAM["H"]:
        return float(np.hypot(src["eJ"], src["eH"]) / np.sqrt(2))
    return float(np.hypot(src["eH"], src["eK"]) / np.sqrt(2))


def ring_profile(img, x0, y0, rmax, dr=4, good=None):
    yy, xx = np.indices(img.shape)
    r = np.hypot(xx - x0, yy - y0)
    ok = np.isfinite(img) & (r < rmax)
    if good is not None:
        ok &= good
    rb = (r[ok] / dr).astype(int)
    med = ndimage.median(img[ok], labels=rb, index=np.arange(rb.max() + 1))
    rc = (np.arange(len(med)) + 0.5) * dr
    return r, rc, np.asarray(med)


def load(f):
    with asdf.open(f, lazy_load=False, memmap=False) as af:
        r = af["roman"]
        d = np.asarray(r["data"], float); dq = np.asarray(r["dq"])
        w = r["meta"]["wcs"]
        filt = r["meta"]["instrument"]["optical_element"]
        phot = {k: float(v) for k, v in dict(r["meta"]["photometry"]).items() if v is not None}
        sx, sy = w.invert(STAR["ra"], STAR["dec"], with_bounding_box=False)
        refs = [tuple(map(float, w.invert(q["ra"], q["dec"], with_bounding_box=False))) for q in REFS]
    return d, dq, filt, phot, (float(sx), float(sy)), refs


def flux_to_ab(flux, phot):
    """flux = sum of L2 pixels (DN/s) -> AB mag via conversion_megajanskys and pixel_area."""
    jy = flux * phot["conversion_megajanskys"] * 1e6 * phot["pixel_area"]
    return -2.5 * np.log10(jy / 3631.0)


def ab_to_flux(mag, phot):
    return 10 ** (-0.4 * (mag - flux_to_ab(1.0, phot)))


def spike_mask(resid, r, th, rmin=250, rmax=990, nb=1440, k=4.0, grow=2):
    """Angular bins that are bright at all radii = diffraction spikes (thin radial lines).
    Uses the median residual per 0.25-deg bin over two radial ranges; a bin is a spike if
    it is > k*MAD above the median in BOTH ranges (ghosts occupy only one radius range)."""
    b = ((th + np.pi) / (2 * np.pi) * nb).astype(int) % nb
    flags = []
    for r1, r2 in [(rmin, 600), (800, rmax)]:
        m = (r > r1) & (r < r2) & np.isfinite(resid)
        med = ndimage.median(resid[m], labels=b[m], index=np.arange(nb))
        med = np.nan_to_num(np.asarray(med), nan=0)
        mad = 1.4826 * np.median(np.abs(med - np.median(med)))
        flags.append(med > np.median(med) + k * mad)
    bad = flags[0] & flags[1]
    bad = ndimage.binary_dilation(bad, iterations=grow)   # (no wrap at the seam; fine here)
    return bad[b], bad


def main():
    out = sys.argv[1]; os.makedirs(out, exist_ok=True)
    rows = []
    for f in sys.argv[2:]:
        lab = os.path.basename(f).replace("_cal.asdf", "")
        d, dq, filt, phot, (sx, sy), refs = load(f)
        print(lab, filt, "phot:", phot, "star", sx, sy, "refs", refs, flush=True)
        H = 1000
        x0, y0 = int(round(sx)), int(round(sy))
        ya, xa = max(y0 - H, 0), max(x0 - H, 0)
        cut = d[ya:y0 + H, xa:x0 + H].copy(); cdq = dq[ya:y0 + H, xa:x0 + H]
        cut[(cdq & 1) > 0] = np.nan
        yy, xx = np.indices(cut.shape)
        for (mx, my, mr) in DETMASK:
            cut[np.hypot(xx - (mx - xa), yy - (my - ya)) < mr] = np.nan
        cx, cy = sx - xa, sy - ya
        r = np.hypot(xx - cx, yy - cy); th = np.arctan2(yy - cy, xx - cx)
        # 1) halo model: azimuthal median in 4-px rings
        _, rc, med = ring_profile(cut, cx, cy, H, dr=4)
        model = np.interp(r, rc, med)
        resid0 = cut - model
        # 2) spike mask by angle, then redo the halo model without spikes
        spk, spk_bins = spike_mask(resid0, r, th)
        good = ~spk & np.isfinite(cut)
        _, rc, med = ring_profile(cut, cx, cy, H, dr=4, good=good)
        model = np.interp(r, rc, med)
        resid = np.where(good, cut - model, np.nan)
        smr = ndimage.gaussian_filter(np.nan_to_num(resid), 6) / np.maximum(
            ndimage.gaussian_filter(good.astype(float), 6), 1e-3)
        # 3) ghost apertures
        excl = np.zeros(cut.shape, bool)
        def apflux(px, py, R, ex=None):
            rr = np.hypot(xx - px, yy - py)
            a = rr < R; ann = (rr > R + 15) & (rr < R + 45)
            if ex is not None:
                a &= ~ex; ann &= ~ex
            ntot = a.sum(); v = resid[a]; ok = np.isfinite(v)
            bk = np.nanmedian(resid[ann])
            return np.nanmean(v[ok] - bk) * ntot, ok.sum() / max(ntot, 1)
        comps = []
        for (name, gx0, gy0, R) in GHOSTS.get(filt, []):
            gx, gy = gx0 - xa, gy0 - ya
            for _ in range(0):        # (centroiding disabled: it drifts onto the halo core)
                m = (np.hypot(xx - gx, yy - gy) < R) & (smr > 0) & (r > 40)
                wgt = smr[m]; gx = np.sum(xx[m] * wgt) / wgt.sum(); gy = np.sum(yy[m] * wgt) / wgt.sum()
            flux, frac = apflux(gx, gy, R, excl)
            dist = np.hypot(gx - cx, gy - cy); ang0 = np.arctan2(gy - cy, gx - cx)
            trials = []
            for a in ang0 + np.linspace(0, 2 * np.pi, 20)[2:-2]:   # skip neighbours of the ghost
                px, py = cx + dist * np.cos(a), cy + dist * np.sin(a)
                if R < px < cut.shape[1] - R and R < py < cut.shape[0] - R:
                    trials.append(apflux(px, py, R)[0])
            trials = np.array(trials)
            gerr = 1.4826 * np.median(np.abs(trials - np.median(trials)))
            goff = np.median(trials)
            excl |= np.hypot(xx - gx, yy - gy) < R
            comps.append(dict(name=name, gx=gx, gy=gy, R=R, dist=dist, flux=flux - goff,
                              err=gerr, offset=goff, frac=frac, ntrial=len(trials),
                              sb=flux / (np.pi * R ** 2)))
        # 4a) wing ratio vs each in-chip reference star (r = 20-60 px)
        def wings(x, y):
            xi, yi = int(round(x)), int(round(y)); h = 120
            if not (h < xi < 4088 - h and h < yi < 4088 - h):
                return None
            c = d[yi - h:yi + h, xi - h:xi + h].copy(); q = dq[yi - h:yi + h, xi - h:xi + h]
            c[(q & 3) > 0] = np.nan
            _, rcc, pm = ring_profile(c, x - (xi - h), y - (yi - h), h, dr=3)
            return rcc, pm - SKY
        global SKY
        SKY = float(np.nanmedian(d[::4, ::4][(dq[::4, ::4] == 0)]))
        ws = wings(sx, sy)
        wr_all, mstar_w_list = [], []
        for q, (rx, ry) in zip(REFS, refs):
            wr = wings(rx, ry)
            if ws is None or wr is None:
                continue
            rcc, ps = ws; _, pr = wr
            sel = (rcc > 35) & (rcc < 80) & (pr > 0) & (ps > 0)
            k = ps[sel] / pr[sel]
            ratio = np.median(k); ratio_e = 1.2533 * np.std(k) / np.sqrt(len(k))
            mref = ab_at(q, filt)
            mstar = mref - 2.5 * np.log10(ratio)
            mstar_w_list.append((mstar, np.hypot(ab_err(q, filt), 1.0857 * ratio_e / ratio)))
            wr_all.append((rcc, pr, ratio, q["J"]))
        mw = np.array(mstar_w_list)
        if len(mw):
            wt = 1 / mw[:, 1] ** 2
            mstar_w = np.sum(mw[:, 0] * wt) / wt.sum()
            # error: max of formal and half the spread between references
            mstar_w_e = max(1 / np.sqrt(wt.sum()), 0.5 * np.ptp(mw[:, 0]))
        else:
            mstar_w = mstar_w_e = np.nan
        mstar_2m, mstar_2m_e = ab_at(STAR, filt), ab_err(STAR, filt)
        fstar_w = ab_to_flux(mstar_w, phot); fstar_2m = ab_to_flux(mstar_2m, phot)
        tot = dict(name="total", flux=sum(c["flux"] for c in comps),
                   err=np.sqrt(sum(c["err"] ** 2 for c in comps)))
        for c in comps + ([tot] if len(comps) > 1 else []):
            row = dict(label=lab, filter=filt, component=c["name"], star_x=sx, star_y=sy,
                       ghost_x=c.get("gx", np.nan) + xa, ghost_y=c.get("gy", np.nan) + ya,
                       ghost_dx=c.get("gx", np.nan) - cx, ghost_dy=c.get("gy", np.nan) - cy,
                       ghost_dist_px=c.get("dist", np.nan), ghost_R_px=c.get("R", np.nan),
                       unmasked_frac=c.get("frac", np.nan),
                       ghost_flux_dns=c["flux"], ghost_flux_err=c["err"],
                       ghost_mag_ab=flux_to_ab(c["flux"], phot),
                       ghost_sb_dns_per_pix=c.get("sb", np.nan),
                       star_mag_wing=mstar_w, star_mag_wing_err=mstar_w_e,
                       star_wing_mags=";".join(f"{m:.3f}" for m in mw[:, 0]) if len(mw) else "",
                       star_mag_2mass=mstar_2m, star_mag_2mass_err=mstar_2m_e,
                       star_flux_wing_dns=fstar_w,
                       ratio_wing=c["flux"] / fstar_w, ratio_2mass=c["flux"] / fstar_2m)
            row["ratio_wing_err"] = row["ratio_wing"] * np.hypot(c["err"] / c["flux"], mstar_w_e / 1.0857)
            row["dmag"] = -2.5 * np.log10(row["ratio_wing"])
            rows.append(row)
            print(json.dumps({k: (round(v, 6) if isinstance(v, float) else v) for k, v in row.items()}), flush=True)
        np.savez_compressed(f"{out}/{lab}_resid.npz", resid=np.nan_to_num(smr).astype(np.float32),
                            cut=np.nan_to_num(cut).astype(np.float32), model=model.astype(np.float32),
                            xa=xa, ya=ya, sx=sx, sy=sy, spk=spk)
        # figure
        fig, ax = plt.subplots(1, 3, figsize=(17, 5.8))
        ext = (xa, xa + cut.shape[1], ya, ya + cut.shape[0])
        s = np.nanpercentile(np.abs(resid[(r > 200) & (r < 650)]), 60)
        ax[0].imshow(np.arcsinh((cut - np.nanmedian(d)) / s), origin="lower", cmap="magma",
                     vmin=-1, vmax=8, extent=ext); ax[0].set_title(f"{filt} L2 image (DN/s, asinh)")
        ax[1].imshow(np.where(spk, np.nan, smr), origin="lower", cmap="RdBu_r",
                     vmin=-3 * s, vmax=3 * s, extent=ext)
        ax[1].set_title("image - halo model (spikes masked, smoothed)")
        ax[2].imshow(np.where(spk, np.nan, smr), origin="lower", cmap="RdBu_r",
                     vmin=-3 * s, vmax=3 * s, extent=ext)
        for c, col in zip(comps, ["k", "g"]):
            ax[2].add_patch(plt.Circle((c["gx"] + xa, c["gy"] + ya), c["R"], fill=False, color=col, lw=1.5))
            ax[2].text(c["gx"] + xa + c["R"] * 0.7, c["gy"] + ya + c["R"] * 0.7, c["name"], color=col, fontsize=13)
        tr = rows[-1]["ratio_wing"]
        ax[2].set_title(f"ghost apertures; total ghost/star = {tr:.2e} ($\\Delta m$ = {-2.5*np.log10(tr):.2f})")
        for a in ax:
            a.plot(sx, sy, "c+", ms=14); a.set_xlabel("x [px]")
        ax[0].set_ylabel("y [px]")
        fig.suptitle(lab); fig.tight_layout(); fig.savefig(f"{out}/{lab}_ghost.png", dpi=90)
        plt.close(fig)
        if ws is not None and wr_all:
            fig, a = plt.subplots(figsize=(6.5, 4.6))
            a.loglog(ws[0], ws[1], "C3-", lw=2, label="G = 6.3 star")
            for i, (rcc, pr, ratio, J) in enumerate(wr_all):
                a.loglog(rcc, pr * ratio, f"C{i}--", label=f"ref J = {J:.2f}  x {ratio:.0f}")
            a.axvspan(35, 80, color="0.9"); a.legend(); a.set_xlabel("radius [px]")
            a.set_ylabel("ring median - bkg [DN/s/px]"); a.set_title(f"{filt}: wing scaling (grey = fit range)")
            fig.tight_layout(); fig.savefig(f"{out}/{lab}_wings.png", dpi=100); plt.close(fig)
    import csv
    with open(f"{out}/ghost_results.csv", "w", newline="") as fh:
        wtr = csv.DictWriter(fh, fieldnames=list(rows[0])); wtr.writeheader(); wtr.writerows(rows)


if __name__ == "__main__":
    main()
