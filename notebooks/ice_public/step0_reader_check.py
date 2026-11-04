"""Step 0: the public model's own band response vs the way roman_ice_prior uses it.

For each 1043 pass (EP3 P1..EP4 P5, times from the F158 exposure-1 metadata), each
filter (flat F_nu x per-SCA stpsf throughput) and an 8x8 superpixel sample per SCA:

  ours     roman_ice_prior: normal incidence (cos theta = 1, no chromatic Snell),
           no gray, plain weighted mean of S(d)/S(0)
  full     IceResponseModel.band_response(no_ice_weight=True, gray=True): cos theta,
           chromatic Snell, weight x S(0), per-decon gray
  full_ng  same, gray=False

for releases v1 and v3. Writes step0.csv (per SCA x filter x pass x version x
variant: median over the sample of the response vs no ice, and the change vs EP3 P1)
and plots.

    python step0_reader_check.py OUT_DIR
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
import roman_ice  # noqa: E402
import roman_ice_public  # noqa: E402

REL = Path("/mnt/smdc-rom-com-ops/rrn-ops/activities/car-190-rcs-spectro-trending/"
           "ice_response_model")
EXP = REPO / "s3-nexus/01043/exposures"
FILTERS = ("F062", "F087", "F106", "F129", "F146", "F158", "F184", "F213")
PASSES = [("EP3 P%d" % i, "01043030%02d001004001" % i) for i in range(1, 7)] + \
         [("EP4 P%d" % i, "01043040%02d001005001" % i) for i in range(1, 6)]


def load_release(v):
    """The release's own reader (its code snapshot), fresh modules per version."""
    d = REL / v
    sys.path.insert(0, str(d))
    for name in ("ice_response_core", "ice_response_model"):
        sys.modules.pop(name, None)
    spec = importlib.util.spec_from_file_location("ice_response_model", d / "ice_response_model.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules["ice_response_model"] = mod
    spec.loader.exec_module(mod)
    core = sys.modules["ice_response_core"]
    sys.path.remove(str(d))
    return mod.IceResponseModel(str(d / f"ice_response_model_{v}.h5")), core


def pass_times():
    import csv
    out = []
    for lab, vid in PASSES:
        f = EXP / f"{vid}_0001_f158" / f"{vid}_0001_f158_metadata.csv"
        r = next(csv.DictReader(open(f)))
        out.append((lab, np.datetime64(r["exp_start"][:19])))
    return out


def evaluate(m, core, times, sample=8):
    import pandas as pd
    g = (np.arange(sample) + 0.5) * 4096 / sample
    gx, gy = [v.ravel().astype(int) for v in np.meshgrid(g, g)]
    tstr = [str(t) for _, t in times]
    rows = []
    for sca in range(1, 19):
        s = np.full(gx.size, sca)
        sp = m.superpixel(s, gx, gy)
        d = m.thickness(s, gx, gy, tstr)                    # (n_sp, n_t)
        for f in FILTERS:
            lam_um, w = roman_ice.band_weights(f, sca)
            lam = lam_um * 1e3
            keep = (lam >= m.wavelength_nm[0]) & (lam <= m.wavelength_nm[-1])
            lam, w = lam[keep], w[keep]
            # ours: normal incidence, no gray, plain mean
            r = core.reflectance(m._amp[sp], m.wavelength_nm, m._mean, m._modes, lam)
            P0 = core.relative_response(r, lam, d, np.ones(sp.size), m.wavelength_nm, m._n,
                                        m._kappa, m._b, m._n_ref, False)   # (sp, L, T)
            ours = np.einsum("plt,l->pt", P0, w) / w.sum()
            # the model's own response (cos theta, chromatic Snell), weighted by S(0)
            Pf = m.response(s, gx, gy, tstr, lam, gray=False)            # (sp, T, L)
            _, _, b_l = core.optics_at(m.wavelength_nm, m._n, m._kappa, m._b, lam)
            W = w[None, :] * roman_ice_public.no_ice_transmission(core, r, b_l[None, :])
            full_ng = np.einsum("ptl,pl->pt", Pf, W) / W.sum(axis=1)[:, None]
            full = full_ng * m.gray(s, gx, gy, tstr)
            for name, P in (("ours", ours), ("full", full), ("full_ng", full_ng)):
                med = np.nanmedian(P, axis=0)
                for k, (lab, _) in enumerate(times):
                    rows.append(dict(sca=sca, filter=f, epoch=lab, variant=name,
                                     resp=med[k], change_pct=(med[k] / med[0] - 1) * 100,
                                     d_nm=float(np.nanmedian(d[:, k]))))
    return pd.DataFrame(rows)


def thickness_maps(m, times, out, version):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    n = 64
    g = ((np.arange(n) + 0.5) * 4096 / n).astype(int)
    gx, gy = [v.ravel() for v in np.meshgrid(g, g)]
    # focal-plane layout: 3 rows x 6 columns, as roman-phot's mosaic (top row 1,10? keep simple)
    order = [[3, 6, 9, 12, 15, 18], [2, 5, 8, 11, 14, 17], [1, 4, 7, 10, 13, 16]]
    tstr = [str(t) for _, t in times]
    maps = {s: m.thickness(np.full(gx.size, s), gx, gy, tstr).reshape(n, n, -1) for s in range(1, 19)}
    vmax = np.nanmax([np.nanmax(v) for v in maps.values()])
    for k, (lab, _) in enumerate(times):
        fig, ax = plt.subplots(3, 6, figsize=(12, 6.4))
        for i, row in enumerate(order):
            for j, s in enumerate(row):
                im = ax[i, j].imshow(maps[s][:, :, k], origin="lower", vmin=0, vmax=vmax,
                                     cmap="viridis")
                ax[i, j].set_title(f"WFI{s:02d}", fontsize=8)
                ax[i, j].set_xticks([]); ax[i, j].set_yticks([])
        fig.colorbar(im, ax=ax, shrink=0.8, label="ice thickness (nm)")
        fig.suptitle(f"{version}: ice thickness at {lab} ({tstr[k][:16]} UTC); "
                     "SCA layout schematic, detector frame")
        fig.savefig(out / f"thickness_{version}_{lab.replace(' ', '_')}.png", dpi=110)
        plt.close(fig)


def plots(t, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ep = list(dict.fromkeys(t.epoch))
    x = np.arange(len(ep))
    # 1. field median change vs pass, per filter: variants x versions
    fig, ax = plt.subplots(2, 4, figsize=(16, 7), sharex=True)
    sty = {("v1", "ours"): ("C0", "--"), ("v1", "full"): ("C0", "-"),
           ("v3", "ours"): ("C3", "--"), ("v3", "full"): ("C3", "-"), ("v3", "full_ng"): ("C3", ":")}
    for a, f in zip(ax.ravel(), sorted(set(t["filter"]), key=lambda s: int(s[1:]))):
        for (v, var), (c, ls) in sty.items():
            u = t[(t["filter"] == f) & (t.version == v) & (t.variant == var)]
            med = u.groupby("epoch").resp.median().reindex(ep)
            a.plot(x, (med - 1) * 100, color=c, ls=ls, label=f"{v} {var}")
        a.set_title(f)
        a.axvline(7.5, color="0.6", lw=0.8)          # decon 3 between EP4 P2 and P3
        a.axhline(0, color="k", lw=0.5)
        a.set_xticks(x, ep, rotation=60, fontsize=7)
    ax[0, 0].set_ylabel("response vs no ice (%)\nmedian over SCAs")
    ax[1, 0].set_ylabel("response vs no ice (%)")
    ax[0, 0].legend(fontsize=7)
    fig.suptitle("Public model band response (flat F_nu) at the 1043 passes; grey line = decon 3")
    fig.tight_layout()
    fig.savefig(out / "step0_response_field.png", dpi=120)
    plt.close(fig)
    # 2. difference full - ours (v3) per filter x pass, spread over SCAs
    fig, ax = plt.subplots(2, 4, figsize=(16, 7), sharex=True)
    for a, f in zip(ax.ravel(), sorted(set(t["filter"]), key=lambda s: int(s[1:]))):
        for var, c in (("full", "C3"), ("full_ng", "C1")):
            p = t[(t["filter"] == f) & (t.version == "v3")].pivot_table(
                index=["sca", "epoch"], columns="variant", values="resp")
            dif = ((p[var] - p["ours"]) * 100).unstack("epoch").reindex(columns=ep)
            a.plot(x, dif.T.values, color=c, alpha=0.25, lw=0.8)
            a.plot(x, dif.median(axis=0).values, color=c, lw=2, label=f"{var} - ours")
        a.set_title(f)
        a.axvline(7.5, color="0.6", lw=0.8)
        a.axhline(0, color="k", lw=0.5)
        a.set_xticks(x, ep, rotation=60, fontsize=7)
    ax[0, 0].set_ylabel("difference (% of flux)")
    ax[0, 0].legend(fontsize=7)
    fig.suptitle("v3: model's own band response minus roman_ice_prior's normal-incidence version "
                 "(thin = SCAs, thick = median)")
    fig.tight_layout()
    fig.savefig(out / "step0_full_minus_ours.png", dpi=120)
    plt.close(fig)
    # 3. v3 - v1 (full), change since EP3 P1 per SCA
    fig, ax = plt.subplots(2, 4, figsize=(16, 7), sharex=True)
    for a, f in zip(ax.ravel(), sorted(set(t["filter"]), key=lambda s: int(s[1:]))):
        p = t[(t["filter"] == f) & (t.variant == "full")].pivot_table(
            index=["sca", "epoch"], columns="version", values="change_pct")
        dif = (p["v3"] - p["v1"]).unstack("epoch").reindex(columns=ep)
        a.plot(x, dif.T.values, color="C2", alpha=0.3, lw=0.8)
        a.plot(x, dif.median(axis=0).values, color="C2", lw=2)
        a.set_title(f)
        a.axvline(7.5, color="0.6", lw=0.8)
        a.axhline(0, color="k", lw=0.5)
        a.set_xticks(x, ep, rotation=60, fontsize=7)
    ax[0, 0].set_ylabel("v3 - v1, change since EP3 P1 (%)")
    fig.suptitle("v3 minus v1 (model's own band response): change since EP3 P1, per SCA "
                 "(v1 data end 10-14: later passes are v1 extrapolations)")
    fig.tight_layout()
    fig.savefig(out / "step0_v3_minus_v1.png", dpi=120)
    plt.close(fig)


def main():
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    import pandas as pd
    times = pass_times()
    parts = []
    for v in ("v1", "v3"):
        m, core = load_release(v)
        print(m, flush=True)
        t = evaluate(m, core, times)
        t["version"] = v
        parts.append(t)
        thickness_maps(m, times, out, v)
        del m
    t = pd.concat(parts, ignore_index=True)
    t.to_csv(out / "step0.csv", index=False)
    plots(t, out)
    # summary: max |full - ours| per filter (v3), d at EP3 P1
    p = t[t.version == "v3"].pivot_table(index=["filter", "sca", "epoch"], columns="variant",
                                         values="resp")
    s = ((p["full"] - p["ours"]).abs() * 100).groupby("filter").agg(["median", "max"])
    print("v3 |full - ours| (% of flux) per filter:\n", s.round(3))
    print("v3 thickness at EP3 P1 (median over SCAs):",
          t[(t.version == "v3") & (t.epoch == "EP3 P1")].d_nm.median())


if __name__ == "__main__":
    main()
