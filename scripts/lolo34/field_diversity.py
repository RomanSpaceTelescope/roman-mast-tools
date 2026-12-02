"""Score candidate LOLO fields by the flux diversity of isolated stars (F106 roman-phot outputs).

score  ROOT OUT.csv [MAX_PER_PROGRAM]  -> one row per (exposure, SCA)
plot   OUT.csv FIGDIR                   -> ranking + per-bin curves, 1024 pass 27 highlighted

Isolated = bs_flag empty (no bright-star neighbour), and no other source (point or extended) within 12 px with flux > 5 % of the star
(the rule used by scripts/lolo34/diffs_stars.py). Fluxes are flux_corrected in DN/s.
"""
import glob, os, sys
import numpy as np, pandas as pd
from scipy.spatial import cKDTree

BINS = [10, 30, 100, 300, 1000, 3000, 10000]
LAB = ["10-30", "30-100", "100-300", "300-1k", "1k-3k", "3k-10k"]


def iso_mask(x, y, f, xa, ya, fa):
    t = cKDTree(np.c_[xa, ya])
    ok = np.ones(len(x), bool)
    for i, nb in enumerate(t.query_ball_point(np.c_[x, y], 12.0)):
        for j in nb:
            if (xa[j] != x[i] or ya[j] != y[i]) and fa[j] > 0.05 * f[i]:
                ok[i] = False
                break
    return ok


def score(root, out, maxper=4):
    rows = []
    dirs = sorted(glob.glob(f"{root}/0*/exposures/*_f106"))
    byprog = {}
    for d in dirs:
        byprog.setdefault(d.split("/")[-3], []).append(d)
    for prog, ds in byprog.items():
        # spread picks over visits: one per distinct visit id first
        seen, pick = set(), []
        for d in ds:
            v = os.path.basename(d)[:19]
            if v not in seen and os.path.exists(glob.glob(d + "/*_point_sources.csv")[0] if glob.glob(d + "/*_point_sources.csv") else "/x"):
                seen.add(v); pick.append(d)
        for d in (pick if prog == "01024" else pick[:maxper]):
            lab = os.path.basename(d)
            try:
                ps = pd.read_csv(glob.glob(d + "/*_point_sources.csv")[0], low_memory=False)
                ex = glob.glob(d + "/*_extended_sources.csv")
                ex = pd.read_csv(ex[0], low_memory=False) if ex else pd.DataFrame()
                ex = ex.rename(columns={"x_centroid": "x", "y_centroid": "y", "flux_kron": "flux_corrected"})
                if "sca" not in ex and "detector" in ex:
                    ex["sca"] = ex["detector"].astype(str).str[-2:].astype(int)
                if not {"x", "y", "sca", "flux_corrected"} <= set(ex):
                    ex = pd.DataFrame(columns=["x", "y", "sca", "flux_corrected"])
                sm = pd.read_csv(glob.glob(d + "/*_summary.csv")[0])
            except Exception as e:
                print("skip", lab, e); continue
            fcol = "flux_corrected"
            for sca, g in ps.groupby("sca"):
                g = g[np.isfinite(g[fcol]) & (g[fcol] > 0)]
                e = ex[ex["sca"] == sca]
                xa = np.r_[g.x.values, e.x.values if len(e) else []]
                ya = np.r_[g.y.values, e.y.values if len(e) else []]
                fe = np.nan_to_num(e[fcol].values.astype(float), nan=np.inf)
                fa = np.r_[g[fcol].values, fe]
                cand = g[g["bs_flag"].isna() | (g["bs_flag"].astype(str).isin(["0", "0.0", "False", ""]))] if "bs_flag" in g else g
                ok = iso_mask(cand.x.values, cand.y.values, cand[fcol].values, xa, ya, fa)
                h = np.histogram(cand[fcol].values[ok], BINS)[0]
                s = sm[sm.sca == sca].iloc[0] if (sm.sca == sca).any() else {}
                rows.append(dict(program=prog, exposure=lab, sca=int(sca),
                                 ra=np.nanmedian(g.ra), dec=np.nanmedian(g.dec),
                                 n_point=len(g), n_ext=len(e), n_iso=int(ok.sum()),
                                 n_bright_stars=s.get("n_bright_stars", np.nan),
                                 crowd_frac=s.get("crowd_frac", np.nan),
                                 bkg_mjysr=s.get("bkg_level_mjysr", np.nan),
                                 **{f"iso_{l}": int(v) for l, v in zip(LAB, h)}))
            print("done", lab, flush=True)
    pd.DataFrame(rows).to_csv(out, index=False)


def plot(csv, figdir):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    plt.rcParams["font.family"] = "serif"
    os.makedirs(figdir, exist_ok=True)
    d = pd.read_csv(csv)
    cols = [f"iso_{l}" for l in LAB]
    # per exposure: median over SCAs; per program: best exposure (a LOLO would target one pointing)
    e = d.groupby(["program", "exposure"]).agg(
        {**{c: "median" for c in cols}, "ra": "median", "dec": "median", "n_point": "median",
         "n_bright_stars": "median", "crowd_frac": "median", "bkg_mjysr": "median", "n_iso": "median"}).reset_index()
    e["bright_300_3k"] = e["iso_300-1k"] + e["iso_1k-3k"]
    # balance: how evenly stars fill the 5 bins 30..10k (geometric mean, +1)
    e["geo_mean_30_10k"] = np.exp(np.log(e[cols[1:]] + 1).mean(axis=1)) - 1
    c = SkyCoord(e.ra.values * u.deg, e.dec.values * u.deg)
    e["gal_b"] = c.galactic.b.deg; e["gal_l"] = c.galactic.l.deg
    e["ecl_lat"] = c.barycentrictrueecliptic.lat.deg
    e["is_p27"] = e.exposure.str.startswith("0102405027")
    e.to_csv(os.path.join(figdir, "field_diversity_per_exposure.csv"), index=False)
    best = e[~e.is_p27 | (e.bkg_mjysr < 1)].sort_values("geo_mean_30_10k", ascending=False).groupby("program").head(1)
    best = best.sort_values("geo_mean_30_10k", ascending=False)
    best.to_csv(os.path.join(figdir, "field_diversity_ranking.csv"), index=False)
    ref = e[e.is_p27].sort_values("bkg_mjysr").iloc[0]  # lamp-off pass 27 exposure (lamp-on rows are not a fair baseline)

    # money plot: isolated stars per SCA per flux bin, every program's best pointing vs pass 27
    fig, ax = plt.subplots(1, 2, figsize=(15, 6), gridspec_kw=dict(width_ratios=[1.3, 1]))
    xc = np.sqrt(np.array(BINS[:-1]) * np.array(BINS[1:]))
    top = best.head(8)
    for _, r in best.iterrows():
        ax[0].plot(xc, r[cols].values.astype(float), color="0.8", lw=0.8, zorder=1)
    for i, (_, r) in enumerate(top.iterrows()):
        if r.program == "01024":
            continue
        ax[0].plot(xc, r[cols].values.astype(float), "o-", lw=1.6, ms=4, zorder=3,
                   label=f"{r.program} (b={r.gal_b:+.0f}°)")
    ax[0].plot(xc, ref[cols].values.astype(float), "k-", lw=3, zorder=4, label="1024 pass 27 lamp-off (Kepler field)")
    ax[0].set_xscale("log"); ax[0].set_yscale("log")
    ax[0].set_xlabel("star flux in F106 (DN/s)"); ax[0].set_ylabel("isolated stars per SCA per bin (median over SCAs)")
    ax[0].set_title("(a) isolated-star flux distribution: best pointing per program")
    ax[0].legend(fontsize=8); ax[0].grid(alpha=0.3, which="both")
    for v in BINS: ax[0].axvline(v, color="0.9", lw=0.5, zorder=0)

    r = best.reset_index(drop=True)
    yy = np.arange(len(r))
    rel = r["geo_mean_30_10k"] / ref["geo_mean_30_10k"]
    relb = r["bright_300_3k"] / ref["bright_300_3k"]
    ax[1].barh(yy - 0.2, rel, 0.4, label="all bins 30 DN/s-10k (geometric mean)", color="#4477aa")
    ax[1].barh(yy + 0.2, relb, 0.4, label="bright end 300-3000 DN/s", color="#ee6677")
    ax[1].axvline(1, color="k", lw=1.5)
    ax[1].set_yticks(yy); ax[1].set_yticklabels([f"{p}  b={b:+.0f}°" for p, b in zip(r.program, r.gal_b)], fontsize=8)
    ax[1].invert_yaxis(); ax[1].set_xscale("log")
    ax[1].set_xlabel("isolated stars per SCA, relative to 1024 pass 27")
    ax[1].set_title("(b) ranking (1 = Kepler field)"); ax[1].legend(fontsize=8, loc="lower right")
    fig.tight_layout(); fig.savefig(os.path.join(figdir, "field_diversity_money.png"), dpi=130)
    print(best[["program", "exposure", "gal_l", "gal_b", "ecl_lat", "ra", "dec", "n_point", "crowd_frac",
                "n_bright_stars", "bkg_mjysr"] + cols + ["geo_mean_30_10k"]].to_string(index=False))


if __name__ == "__main__":
    if sys.argv[1] == "score":
        score(sys.argv[2], sys.argv[3], int(sys.argv[4]) if len(sys.argv) > 4 else 4)
    else:
        plot(sys.argv[2], sys.argv[3])
