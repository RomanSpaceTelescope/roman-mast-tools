"""Are the CAR-94 interim flats on one scale across SCAs?

Per SCA x LED x pass: median of the flat over dq == 0 pixels. Then the ratio of
medians between two passes, per SCA, against the v3 model's LED band response
ratio at the same SCA (median over a 16x16 superpixel sample). Common scale ->
the measured ratios follow the model's SCA-to-SCA pattern; per-SCA
normalisation -> all ratios ~1.

    python check_flat_scale.py OUT_DIR [--leds 3 5] [--passes 11 12 16 17]
"""
import argparse
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import asdf
import numpy as np

ROOT = Path("/mnt/roman-s3-romcom/activities/CAR-94-Science-Monitor")
REL = Path("/mnt/smdc-rom-com-ops/rrn-ops/activities/car-190-rcs-spectro-trending/"
           "ice_response_model/v3")
LED_FILTERS = ("F062", "F087", "F106", "F129", "F158", "F184")


def name(sca, led, p):
    suf = "" if p == 11 else f"_pass{p}"
    return f"roman_flat_wfi{sca:02d}_{LED_FILTERS[led - 1]}{suf}.asdf"


def stats(args):
    sca, led, p = args
    with asdf.open(ROOT / "interim_refflats" / name(sca, led, p), lazy_load=False,
                   memmap=False) as a:
        d = np.asarray(a["roman"]["data"], np.float64)
        ok = (np.asarray(a["roman"]["dq"]) == 0) & np.isfinite(d)
        v = d[ok]
    return dict(sca=sca, led=led, pass_=p, median=float(np.median(v)),
                mean=float(v.mean()), p05=float(np.percentile(v, 5)),
                p95=float(np.percentile(v, 95)), n_good=int(v.size))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--leds", type=int, nargs="+", default=[3, 5])
    ap.add_argument("--passes", type=int, nargs="+", default=[11, 12, 16, 17])
    ap.add_argument("--workers", type=int, default=6)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    import pandas as pd
    jobs = [(s, l, p) for s in range(1, 19) for l in a.leds for p in a.passes]
    with ThreadPoolExecutor(a.workers) as ex:
        rows = list(ex.map(stats, jobs))
    t = pd.DataFrame(rows)

    # model: LED band response at each pass's mid time, per SCA
    sys.path.insert(0, str(REL))
    import car94_flat_transfer as c
    import ice_response_model as irm
    m = irm.IceResponseModel(str(REL / "ice_response_model_v3.h5"))
    g = np.arange(128, 4096, 256)
    gx, gy = [v.ravel() for v in np.meshgrid(g, g)]
    mod = []
    for p in a.passes:
        times = c.pass_times(ROOT, 1, p)
        for led in a.leds:
            tm = np.datetime64(times[led]["mid_utc"][:19])
            for s in range(1, 19):
                L = m.led_band_response(np.full(gx.size, s), gx, gy, [str(tm)])[:, 0, led - 1]
                mod.append(dict(sca=s, led=led, pass_=p, t_mid=str(tm),
                                model_led=float(np.nanmedian(L))))
    t = t.merge(pd.DataFrame(mod), on=["sca", "led", "pass_"])
    t.to_csv(out / "flat_scale.csv", index=False)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    pairs = [(a.passes[i], a.passes[j]) for i in range(len(a.passes))
             for j in range(i + 1, len(a.passes))]
    fig, ax = plt.subplots(len(a.leds), 2, figsize=(12, 4 * len(a.leds)), squeeze=False)
    for i, led in enumerate(a.leds):
        u = t[t.led == led]
        for p in a.passes:
            v = u[u.pass_ == p].sort_values("sca")
            ax[i, 0].plot(v.sca, v["median"], "o-", label=f"pass {p}")
        ax[i, 0].set(title=f"LED{led} ({LED_FILTERS[led - 1]}): flat median per SCA",
                     xlabel="SCA", ylabel="median")
        ax[i, 0].legend(fontsize=8)
        for pa, pb in pairs:
            A = u[u.pass_ == pa].set_index("sca")
            B = u[u.pass_ == pb].set_index("sca")
            meas = (B["median"] / A["median"] - 1) * 100
            pred = (B["model_led"] / A["model_led"] - 1) * 100
            r = np.corrcoef(meas, pred)[0, 1]
            ax[i, 1].scatter(pred - pred.mean(), meas - meas.mean(), s=18,
                             label=f"{pa}->{pb}: r={r:.2f}, meas std {meas.std():.2f} %, "
                                   f"model std {pred.std():.2f} %")
        lim = ax[i, 1].get_xlim()
        ax[i, 1].plot(lim, lim, "k--", lw=0.8)
        ax[i, 1].set(title=f"LED{led}: SCA-to-SCA change of median (mean removed)",
                     xlabel="model change (%)", ylabel="flat median change (%)")
        ax[i, 1].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(out / "flat_scale.png", dpi=130)
    print(t.groupby(["led", "pass_"])["median"].describe()[["mean", "std", "min", "max"]])


if __name__ == "__main__":
    main()
