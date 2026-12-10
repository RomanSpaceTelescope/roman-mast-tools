"""Photometric transfer: brightness of the saturated G = 6.3 star on WFI09 (PID 1055 EP1) from
fainter Gaia DR3 stars (MAST copy of gaiadr3.gaia_source) in the same frame.

For each isolated, unsaturated Gaia star: total count rate F (DN/s, r = 6 px aperture x
aperture correction to r = 20 px from the field stars x STPSF EE(r < 20 px)), m_inst = -2.5 log10 F.
Fit  G - m_inst = ZP + a (BP-RP) + b (BP-RP)^2  and evaluate at the bright star's G and BP-RP:
F_star = 10**(-0.4 (G_star - ZP - a c - b c^2)).

usage:
  gaia_transfer.py fetch OUTDIR CAL.asdf
  gaia_transfer.py measure OUTDIR FILTER CAL.asdf [CAL.asdf ...]
"""
import sys, os, json, numpy as np
import asdf
from astropy.table import Table
from astropy.io import fits
import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.time import Time

STAR_ID = 1328050965069314944
STAR_XY = (2232.46, 1854.09)          # F087 0001; positions move by < 2 px between dithers here


def load(fn):
    with asdf.open(fn, lazy_load=False, memmap=False) as af:
        r = af["roman"]
        return (np.asarray(r["data"], float), np.asarray(r["dq"]), np.asarray(r["err"], float),
                r["meta"]["wcs"], r["meta"]["exposure"]["start_time"])


def fetch(out, cal):
    sys.path.insert(0, os.getcwd())
    from roman_phot import query_gaia_region
    import roman_phot
    roman_phot._GAIA_COLS = roman_phot._GAIA_COLS + ['phot_bp_mean_mag', 'bp_rp', 'ruwe', 'parallax',
                                                    'phot_bp_rp_excess_factor', 'ipd_frac_multi_peak']
    d, dq, e, wcs, t0 = load(cal)
    ny, nx = d.shape
    ra, dec = wcs(nx / 2, ny / 2)
    t = query_gaia_region(float(ra), float(dec), 0.12, g_limit=20.0)
    t.write(f"{out}/gaia_field_mast.ecsv", overwrite=True)
    print(len(t), "Gaia stars from MAST; columns", t.colnames)


def phot(d, dq, x, y, r_ap, r_in, r_out):
    yy, xx = np.ogrid[:d.shape[0], :d.shape[1]]
    x0, x1, y0, y1 = int(x) - r_out - 2, int(x) + r_out + 3, int(y) - r_out - 2, int(y) + r_out + 3
    if x0 < 0 or y0 < 0 or x1 > d.shape[1] or y1 > d.shape[0]:
        return np.nan, np.nan, 1
    s = d[y0:y1, x0:x1]; q = dq[y0:y1, x0:x1]
    rr = np.hypot(xx[:, x0:x1] - x, yy[y0:y1] - y)
    good = np.isfinite(s) & ((q & 1) == 0)                    # DO_NOT_USE
    ann = good & (rr >= r_in) & (rr < r_out)
    sky = np.median(s[ann]); sig = 1.4826 * np.median(np.abs(s[ann] - sky))
    ap = rr < r_ap
    bad = np.sum(ap & ~good)
    f = np.sum(np.where(good, s, sky)[ap] - sky)              # bad pixels replaced by sky
    return f, sig * np.sqrt(ap.sum()), bad


def measure(out, filt, cals):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family": "serif", "font.size": 9})
    t = Table.read(f"{out}/gaia_field_mast.ecsv")
    f0 = lambda c: np.asarray(c.filled(np.nan) if hasattr(c, "filled") else c, float)
    G, BR, RUWE = f0(t["phot_g_mean_mag"]), f0(t["bp_rp"]), f0(t["ruwe"])
    pmra, pmdec = np.nan_to_num(f0(t["pmra"])), np.nan_to_num(f0(t["pmdec"]))
    sid_all = np.asarray(t["source_id"], np.int64)
    istar = int(np.where(sid_all == STAR_ID)[0][0])
    R_AP, R_IN, R_OUT, R_BIG = 6, 25, 40, 20
    rows = []
    for cal in cals:
        d, dq, e, wcs, t0 = load(cal)
        lab = os.path.basename(cal).replace("_cal.asdf", "")
        c = SkyCoord(f0(t["ra"]) * u.deg, f0(t["dec"]) * u.deg, pm_ra_cosdec=pmra * u.mas / u.yr,
                     pm_dec=pmdec * u.mas / u.yr, obstime=Time(2016.0, format="jyear"), frame="icrs")
        c = c.apply_space_motion(new_obstime=Time(t0))
        x, y = wcs.invert(c.ra.deg, c.dec.deg, with_bounding_box=False)
        x, y = np.asarray(x, float), np.asarray(y, float)
        for i in range(len(t)):
            if i == istar or not np.isfinite(x[i]) or not (45 < x[i] < 4043 and 45 < y[i] < 4043):
                continue
            dd = np.hypot(x - x[i], y - y[i]); dd[i] = 1e9
            near = np.nanmin(np.where(G < G[i] + 4, dd, 1e9))     # neighbours within 4 mag
            f6, e6, b6 = phot(d, dq, x[i], y[i], R_AP, R_IN, R_OUT)
            f20, e20, b20 = phot(d, dq, x[i], y[i], R_BIG, R_IN, R_OUT)
            yy, xx = int(round(y[i])), int(round(x[i]))
            sat = int(np.any(dq[yy - 2:yy + 3, xx - 2:xx + 3] & 2))
            rows.append(dict(label=lab, source_id=int(sid_all[i]), x=x[i], y=y[i], G=G[i], bp_rp=BR[i],
                             ruwe=RUWE[i], f6=f6, e6=e6, bad6=b6, f20=f20, e20=e20, bad20=b20, sat=sat,
                             near_px=float(near),
                             dist_star_px=float(np.hypot(x[i] - x[istar], y[i] - y[istar]))))
    T = Table(rows); T.write(f"{out}/transfer_{filt}.ecsv", overwrite=True)

    sall = T[(T["bad6"] == 0) & (T["near_px"] > 30) & (T["dist_star_px"] > 700)
             & (T["ruwe"] < 1.4) & np.isfinite(T["bp_rp"]) & (T["f6"] > 30 * T["e6"])]
    s = T[(T["sat"] == 0) & (T["bad6"] == 0) & (T["near_px"] > 30) & (T["dist_star_px"] > 700)
          & (T["ruwe"] < 1.4) & np.isfinite(T["bp_rp"]) & (T["f6"] > 30 * T["e6"])]
    ac = np.asarray(s["f20"] / s["f6"]); hi = np.asarray(s["f6"] > 300 * s["e6"]) & (s["bad20"] == 0)
    ac_med = float(np.median(ac[hi])); ac_sc = float(1.4826 * np.median(np.abs(ac[hi] - ac_med)))
    ee20 = ee_stpsf(filt, R_BIG)
    tot = np.asarray(s["f6"]) * ac_med / ee20
    y_ = np.asarray(s["G"]) + 2.5 * np.log10(tot)               # = G - m_inst
    c_ = np.asarray(s["bp_rp"])
    k = np.isfinite(y_)
    for _ in range(6):                                            # quadratic colour fit, 3 sigma clip
        p = np.polyfit(c_[k], y_[k], 2)
        r = y_ - np.polyval(p, c_); rms = 1.4826 * np.median(np.abs(r[k]))
        k = np.abs(r) < 3 * rms
    p1 = np.polyfit(c_[k], y_[k], 1)
    cs, gs = float(BR[istar]), float(G[istar])
    # bootstrap over stars (a star in 4 frames counts once)
    ids = np.unique(np.asarray(s["source_id"])[k]); rng = np.random.default_rng(1); boot = []
    sk = np.asarray(s["source_id"])
    for _ in range(500):
        pick = rng.choice(ids, len(ids)); m = np.concatenate([np.where(k & (sk == q))[0] for q in pick])
        boot.append(np.polyval(np.polyfit(c_[m], y_[m], 2), cs))
    zp2, zp1 = float(np.polyval(p, cs)), float(np.polyval(p1, cs))
    red = k & (c_ > 1.5)
    zpred = float(np.median(y_[red])) if red.sum() else np.nan
    res = dict(filter=filt, n_measurements=int(k.sum()), n_stars=int(len(ids)), n_frames=len(cals),
               n_red_stars=int(len(np.unique(sk[red]))), rms_mag=float(rms),
               apcorr_6_20=ac_med, apcorr_scatter=ac_sc, ee20_stpsf=float(ee20),
               quad=[float(v) for v in p], lin=[float(v) for v in p1], star_G=gs, star_bp_rp=cs,
               zp_star_quad=zp2, zp_star_quad_err=float(np.std(boot)), zp_star_lin=zp1,
               zp_star_red_median=zpred,
               star_total_dns_quad=float(10 ** (-0.4 * (gs - zp2))),
               star_total_dns_lin=float(10 ** (-0.4 * (gs - zp1))),
               star_total_dns_red=float(10 ** (-0.4 * (gs - zpred))))
    res["per_frame_star_dns"] = {}
    for l in np.unique(np.asarray(s["label"])):
        m = k & (np.asarray(s["label"]) == l)
        res["per_frame_star_dns"][str(l)] = float(10 ** (-0.4 * (gs - np.polyval(np.polyfit(c_[m], y_[m], 2), cs))))
    # check: DQ-SATURATED stars (slopes from the early unsaturated reads), not in the fit
    ss = sall[sall["sat"] == 1]
    tot_s = np.asarray(ss["f6"]) * ac_med / ee20
    r_s = np.asarray(ss["G"]) + 2.5 * np.log10(tot_s) - np.polyval(p, np.asarray(ss["bp_rp"]))
    res["satflag_check"] = {}
    for g0, g1 in [(12, 14), (14, 15), (15, 16), (16, 17.5)]:
        m = (ss["G"] >= g0) & (ss["G"] < g1) & np.isfinite(r_s)
        if m.sum():
            res["satflag_check"][f"G{g0}-{g1}"] = dict(n=int(m.sum()), median_resid=float(np.median(r_s[m])))
    json.dump(res, open(f"{out}/transfer_{filt}.json", "w"), indent=1); print(json.dumps(res, indent=1))

    fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.4))
    a = axs[0]
    a.scatter(c_[~k], y_[~k], s=4, c="0.7", lw=0); a.scatter(c_[k], y_[k], s=4, c="k", lw=0)
    xx_ = np.linspace(np.nanmin(c_[k]), max(np.nanmax(c_[k]), cs) + 0.1, 50)
    a.plot(xx_, np.polyval(p, xx_), c="C3", lw=0.8, label="quadratic")
    a.plot(xx_, np.polyval(p1, xx_), c="C1", lw=0.8, ls="--", label="linear")
    a.errorbar([cs], [zp2], yerr=[res["zp_star_quad_err"]], fmt="*", c="C0", ms=8, label="star colour")
    a.set_xlabel("Gaia BP$-$RP"); a.set_ylabel(f"G $-$ m$_{{\\rm inst}}$ ({filt})")
    a.set_ylim(np.median(y_[k]) - 0.8, np.median(y_[k]) + 0.8); a.legend(fontsize=7, frameon=False, loc="lower left")
    a = axs[1]
    r = y_ - np.polyval(p, c_)
    a.scatter(np.asarray(s["G"])[k], r[k], s=4, c="k", lw=0, label="fit stars")
    a.scatter(np.asarray(ss["G"]), r_s, s=4, c="C0", lw=0, label="DQ saturated (not fit)")
    a.axhline(0, c="C3", lw=0.8); a.legend(fontsize=7, frameon=False, loc="upper left")
    a.set_xlabel("Gaia G"); a.set_ylabel("residual [mag]"); a.set_ylim(-0.5, 0.5)
    a = axs[2]
    pred = 10 ** (-0.4 * (np.asarray(s["G"]) - np.polyval(p, c_)))
    a.loglog(pred[k], tot[k], ".", ms=2, c="k", label="Gaia stars (fit)")
    a.loglog(10 ** (-0.4 * (np.asarray(ss["G"]) - np.polyval(p, np.asarray(ss["bp_rp"])))), tot_s, ".", ms=2, c="C0", label="DQ saturated")
    a.plot([1, 3e8], [1, 3e8], c="C3", lw=0.8)
    a.plot([res["star_total_dns_quad"]], [res["star_total_dns_quad"]], "*", c="C0", ms=9, label="G = 6.3 star (transfer)")
    a.set_xlim(10, 3e8); a.set_ylim(10, 3e8)
    a.set_xlabel("predicted from Gaia [DN/s]"); a.set_ylabel("measured [DN/s]")
    a.legend(fontsize=7, loc="upper left", frameon=False)
    for a, l in zip(axs, "abc"):
        a.text(0.97, 0.06, f"({l})", transform=a.transAxes, ha="right")
    fig.tight_layout(); fig.savefig(f"{out}/transfer_{filt}.png", dpi=300); print("wrote fig")


def ee_stpsf(filt, r_pix):
    import stpsf
    wfi = stpsf.roman.WFI(); wfi.filter = filt; wfi.detector = "WFI09"
    wfi.detector_position = (2048, 2048)
    psf = wfi.calc_psf(fov_pixels=301, oversample=2)
    im = psf["DET_SAMP"].data
    cy, cx = np.unravel_index(np.argmax(im), im.shape)
    yy, xx = np.indices(im.shape)
    return float(im[np.hypot(xx - cx, yy - cy) < r_pix].sum() / im.sum())


if __name__ == "__main__":
    if sys.argv[1] == "fetch":
        fetch(sys.argv[2], sys.argv[3])
    else:
        measure(sys.argv[2], sys.argv[3], sys.argv[4:])
