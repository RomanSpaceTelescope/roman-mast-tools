#!/usr/bin/env python3
"""
roman_telem_ice.py
------------------
Trend the RCS photodiodes (PD1/PD2) across the ice-monitor program
(APT 1039 by default).

Program structure this module assumes (checked against live MAST, 2026-09):
each *pass* of the program is one ice-monitor epoch (~15 min), made of a
fixed sequence of observations, one per RCS illumination step, one exposure
each.  The PD level differs a lot between steps (e.g. ~0.11 V vs ~0.40 V), so
trending is done per step: each step is compared with the same step in a
reference pass.

Instead of pulling PD telemetry continuously over weeks and shading the
program windows (`roman-telem rcs_pd --program-spans --program-filter 1039`),
this module:

  1. asks MAST for every exposure in the program and groups them into passes,
  2. queries the EDB *only* inside each pass window (plus a small pad),
     optionally caching each pass on disk,
  3. keeps the PD samples that fall inside an exposure, and
  4. reduces them to per-(pass, step) statistics with the percent change of
     each step relative to the same step in a reference pass (default: first).

Invoked from the `roman-telem --ice-monitor` CLI flag, or from Python:

    from roman_telem_ice import run_ice_trend
    exp_stats, step_stats = run_ice_trend(start="2026-09-01", plot_output="ice.png")
"""
from __future__ import annotations

import os
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass, field
from typing import List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd


DEFAULT_PROGRAM = 1039
DEFAULT_PD_MNEMONICS = ("WFI_MCE_SRCS_PD1_V", "WFI_MCE_SRCS_PD2_V")
PD_LABELS = {
    "WFI_MCE_SRCS_PD1_V": "PD1",
    "WFI_MCE_SRCS_PD2_V": "PD2",
}

# Categorical slots 1-8 in fixed order (one per illumination step).
_SERIES_COLORS = ("#2a78d6", "#eb6834", "#1baf7a", "#eda100",
                  "#e87ba4", "#008300", "#4a3aa7", "#e34948")


# ---------------------------------------------------------------------------
# Pass / exposure windows from MAST
# ---------------------------------------------------------------------------

@dataclass
class IceExposure:
    visit_id: str
    exposure: int
    step: str                      # segment/observation/visit within the pass
    optical_element: Optional[str]
    start: pd.Timestamp
    end: pd.Timestamp


@dataclass
class IcePass:
    """One ice-monitor epoch: every exposure sharing program/plan/pass."""
    pass_id: str                   # first 10 visit_id digits (PPPPPCCAAA)
    exposures: List[IceExposure] = field(default_factory=list)

    @property
    def start(self) -> pd.Timestamp:
        return min(e.start for e in self.exposures)

    @property
    def end(self) -> pd.Timestamp:
        return max(e.end for e in self.exposures)


def _naive(ts) -> pd.Timestamp:
    """EDB ObsTime is tz-naive UTC; normalize MAST timestamps to match."""
    ts = pd.Timestamp(ts)
    return ts.tz_convert("UTC").tz_localize(None) if ts.tz is not None else ts


def _split_visit_id(visit_id: str) -> Tuple[str, str]:
    """PPPPPCCAAASSSOOOVVV -> (pass_id 'PPPPPCCAAA', step 'SSS.OOO.VVV')."""
    v = str(visit_id)
    return v[:10], f"{v[10:13]}.{v[13:16]}.{v[16:19]}"


def query_ice_passes(
    program: int = DEFAULT_PROGRAM,
    start=None,
    end=None,
    *,
    detector: Optional[str] = "WFI04",   # one SCA is enough for timing
    kinds: Optional[str] = "all",
    token: Optional[str] = None,
    server: Optional[str] = None,
    verbose: bool = True,
) -> List[IcePass]:
    """Return the program's passes (with exposure windows) overlapping [start, end].

    `start`/`end` may be None to take every pass MAST knows about.
    """
    from roman_mast import list_data
    from roman_telem_mast import _exposure_time_window

    if verbose:
        print(f"[roman_telem_ice] Querying MAST for program {program} exposures")
    res = list_data(
        program=program,
        detector=detector,
        kinds=kinds,
        data_level=None,
        token=token,
        server=server,
    )

    t_lo = _naive(start) if start is not None else None
    t_hi = _naive(end) if end is not None else None

    passes: dict = {}
    for exp in res.exposures:
        win = _exposure_time_window(exp)
        if win is None:
            continue
        t0, t1 = _naive(win[0]), _naive(win[1])
        if (t_lo is not None and t1 < t_lo) or (t_hi is not None and t0 > t_hi):
            continue
        pass_id, step = _split_visit_id(exp.visit_id)
        p = passes.setdefault(pass_id, IcePass(pass_id=pass_id))
        p.exposures.append(IceExposure(
            visit_id=str(exp.visit_id),
            exposure=int(exp.exposure),
            step=step,
            optical_element=getattr(exp, "optical_element", None),
            start=t0,
            end=t1,
        ))

    out = sorted(passes.values(), key=lambda p: p.start)
    for p in out:
        p.exposures.sort(key=lambda e: e.start)

    if verbose:
        n_exp = sum(len(p.exposures) for p in out)
        print(f"[roman_telem_ice] {len(out)} pass(es), {n_exp} exposure(s) in window")
        if out:
            print(f"  first {out[0].pass_id} @ {out[0].start}, "
                  f"last {out[-1].pass_id} @ {out[-1].start}")
    return out


# ---------------------------------------------------------------------------
# PD telemetry, one short EDB query per pass
# ---------------------------------------------------------------------------

def _cache_path(cache_dir: str, pass_id: str, mnemonic: str) -> str:
    return os.path.join(cache_dir, f"{pass_id}_{mnemonic}.csv")


def fetch_pass_samples(
    passes: Sequence[IcePass],
    mnemonics: Sequence[str] = DEFAULT_PD_MNEMONICS,
    *,
    querier=None,
    api_token: Optional[str] = None,
    server: str = "mast",
    pad_seconds: float = 60.0,
    cache_dir: Optional[str] = None,
    max_workers: int = 4,
    max_retries: int = 3,
    retry_delay: float = 1.0,
    verbose: bool = True,
) -> pd.DataFrame:
    """Query each mnemonic over each pass window and return a long DataFrame
    with columns ObsTime, EUValue, mnemonic, pass_id.

    If `cache_dir` is given, each (pass, mnemonic) result is written there and
    re-used on later runs, so only new passes hit the EDB.  Passes that ended
    less than an hour ago are not cached (telemetry/exposures may still be
    arriving).  A cached pass is keyed only by pass id and mnemonic; delete the
    file if you change --ice-pad-seconds.
    """
    if querier is None:
        from roman_telem import MASTEngDBQuery
        querier = MASTEngDBQuery(api_token=api_token, server=server)

    if cache_dir:
        os.makedirs(cache_dir, exist_ok=True)
    pad = pd.Timedelta(seconds=pad_seconds)
    cache_cutoff = pd.Timestamp.now(tz="UTC").tz_localize(None) - pd.Timedelta(hours=1)

    def _one(p: IcePass, mnem: str) -> Tuple[pd.DataFrame, bool]:
        path = _cache_path(cache_dir, p.pass_id, mnem) if cache_dir else None
        if path and os.path.exists(path):
            df = pd.read_csv(path, parse_dates=["ObsTime"])
            cached = True
        else:
            df = querier._query_mnemonic_with_retries(
                mnem, p.start - pad, p.end + pad, "csv",
                max_retries=max_retries, retry_delay=retry_delay, verbose=False,
            )
            cached = False
            if df.empty or "ObsTime" not in df.columns:
                return pd.DataFrame(), cached
            df = df[["ObsTime", "EUValue"]].copy()
            if path and p.end < cache_cutoff:
                df.to_csv(path, index=False)
        df["mnemonic"] = mnem
        df["pass_id"] = p.pass_id
        return df, cached

    jobs = [(p, m) for p in passes for m in mnemonics]
    frames = []
    n_cached = 0
    with ThreadPoolExecutor(max_workers=max(1, max_workers)) as pool:
        futs = {pool.submit(_one, p, m): (p, m) for p, m in jobs}
        for i, fut in enumerate(as_completed(futs), 1):
            p, m = futs[fut]
            try:
                df, cached = fut.result()
            except Exception as e:
                if verbose:
                    print(f"✗ {p.pass_id} {m}: {e}")
                continue
            n_cached += cached
            if verbose and not cached:
                print(f"  [{i}/{len(jobs)}] {p.pass_id} {m}: {len(df)} samples")
            if not df.empty:
                frames.append(df)

    if verbose:
        print(f"[roman_telem_ice] {len(jobs) - n_cached} EDB queries, "
              f"{n_cached} from cache")
    if not frames:
        return pd.DataFrame(columns=["ObsTime", "EUValue", "mnemonic", "pass_id"])
    out = pd.concat(frames, ignore_index=True)
    out["ObsTime"] = pd.to_datetime(out["ObsTime"])
    out["EUValue"] = pd.to_numeric(out["EUValue"], errors="coerce")
    return out.sort_values(["mnemonic", "ObsTime"]).reset_index(drop=True)


# ---------------------------------------------------------------------------
# Reduction
# ---------------------------------------------------------------------------

def _stats(vals: np.ndarray) -> dict:
    return {
        "n": vals.size,
        "median": float(np.median(vals)),
        "mean": float(np.mean(vals)),
        "std": float(np.std(vals, ddof=1)) if vals.size > 1 else np.nan,
    }


def summarize_exposures(samples: pd.DataFrame,
                        passes: Sequence[IcePass]) -> pd.DataFrame:
    """Per-(exposure, mnemonic) statistics of the PD samples inside each exposure."""
    rows = []
    if samples.empty:
        return pd.DataFrame(rows)
    by_pass = {pid: g for pid, g in samples.groupby("pass_id")}
    for p in passes:
        ps = by_pass.get(p.pass_id)
        if ps is None:
            continue
        for e in p.exposures:
            inside = ps[(ps["ObsTime"] >= e.start) & (ps["ObsTime"] <= e.end)]
            for mnem, g in inside.groupby("mnemonic"):
                vals = g["EUValue"].dropna().to_numpy()
                if vals.size == 0:
                    continue
                rows.append({
                    "pass_id": p.pass_id,
                    "step": e.step,
                    "visit_id": e.visit_id,
                    "exposure": e.exposure,
                    "optical_element": e.optical_element,
                    "start": e.start,
                    "end": e.end,
                    "mnemonic": mnem,
                    **_stats(vals),
                })
    return pd.DataFrame(rows)


def summarize_steps(exp_stats: pd.DataFrame,
                    reference_pass: Optional[str] = None) -> pd.DataFrame:
    """Per-(pass, step, mnemonic) statistics and percent change relative to the
    same step in `reference_pass` (default: the earliest pass that has it).

    A step with several exposures uses the sample-weighted mean of their
    medians; `std` is the in-exposure sample scatter (pooled)."""
    if exp_stats.empty:
        return pd.DataFrame()

    rows = []
    for (pid, step, mnem), g in exp_stats.groupby(["pass_id", "step", "mnemonic"],
                                                  sort=False):
        w = g["n"].to_numpy(dtype=float)
        rows.append({
            "pass_id": pid, "step": step, "mnemonic": mnem,
            "start": g["start"].min(),
            "end": g["end"].max(),
            "n_exposures": len(g),
            "n_samples": int(w.sum()),
            "median": float(np.average(g["median"], weights=w)),
            "std": float(np.sqrt(np.nansum(g["std"] ** 2 * w) / w.sum())),
        })
    ss = pd.DataFrame(rows)
    ss["time"] = ss["start"] + (ss["end"] - ss["start"]) / 2
    ss = ss.sort_values(["mnemonic", "step", "time"]).reset_index(drop=True)

    if reference_pass is not None and reference_pass not in set(ss["pass_id"]):
        raise ValueError(f"reference pass {reference_pass!r} not in results")

    refs = []
    for (mnem, step), sub in ss.groupby(["mnemonic", "step"]):
        hit = sub[sub["pass_id"] == reference_pass] if reference_pass else sub.iloc[:0]
        row = hit.iloc[0] if not hit.empty else sub.iloc[0]
        refs.append({"mnemonic": mnem, "step": step,
                     "ref_pass": row["pass_id"], "ref_median": row["median"]})
    ss = ss.merge(pd.DataFrame(refs), on=["mnemonic", "step"], how="left")
    ss["change_pct"] = 100.0 * (ss["median"] / ss["ref_median"] - 1.0)
    return ss


# ---------------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------------

def _step_labels(steps: Sequence[str]) -> dict:
    """'001.003.001' -> 'obs 3' when segment/visit never vary, else full key."""
    parts = [s.split(".") for s in steps]
    simple = len({p[0] for p in parts}) == 1 and len({p[2] for p in parts}) == 1
    return {s: (f"obs {int(p[1])}" if simple else s) for s, p in zip(steps, parts)}


def _label_line_ends(ax, ends, min_sep_pt: float = 9.0) -> None:
    """Direct-label each line at its last point, nudging labels apart
    vertically so neighbours don't overprint.  `ends` = [(y, x, text), ...]."""
    if not ends:
        return
    ax.figure.canvas.draw()
    ends = sorted(ends)
    ys_px = [ax.transData.transform((0, y))[1] for y, _, _ in ends]
    sep_px = min_sep_pt * ax.figure.dpi / 72.0
    placed = []
    for y in ys_px:
        placed.append(max(y, placed[-1] + sep_px) if placed else y)
    for (y, x, text), y0, y1 in zip(ends, ys_px, placed):
        ax.annotate(text, (x, y), xytext=(6, (y1 - y0) * 72.0 / ax.figure.dpi),
                    textcoords="offset points", va="center",
                    fontsize=8, color="0.25", annotation_clip=False)


def plot_ice_trend(
    step_stats: pd.DataFrame,
    *,
    program: int = DEFAULT_PROGRAM,
    output: Optional[str] = None,
    show: bool = False,
    dpi: int = 130,
):
    """One panel per PD (shared axes): percent change of each illumination
    step vs. the same step in the reference pass.  Each line is labeled at its
    right end with the step name; the legend gives each step's reference level."""
    import matplotlib.pyplot as plt
    import matplotlib.dates as mdates

    if step_stats is None or step_stats.empty:
        raise ValueError("plot_ice_trend(): no step statistics to plot.")

    mnems = list(dict.fromkeys(step_stats["mnemonic"]))
    steps = sorted(step_stats["step"].unique())
    colors = {s: _SERIES_COLORS[i % len(_SERIES_COLORS)] for i, s in enumerate(steps)}
    labels = _step_labels(steps)

    fig, axes = plt.subplots(
        len(mnems), 1, figsize=(11, 3.6 * len(mnems) + 0.8), dpi=dpi,
        sharex=True, sharey=True, squeeze=False, layout="constrained",
    )
    axes = axes[:, 0]

    for ax, m in zip(axes, mnems):
        sub = step_stats[step_stats["mnemonic"] == m]
        ends = []
        for s in steps:
            d = sub[sub["step"] == s].sort_values("time")
            if d.empty:
                continue
            lab = f"{labels[s]} ({d['ref_median'].iloc[0]:.3f} V)"
            ax.plot(d["time"], d["change_pct"], "-o", color=colors[s],
                    lw=2, ms=4, label=lab)
            ends.append((d["change_pct"].iloc[-1], d["time"].iloc[-1], labels[s]))
        _label_line_ends(ax, ends)
        ax.axhline(0, color="0.5", lw=1, zorder=0)
        ax.set_title(f"{PD_LABELS.get(m, m)}  ({m})", loc="left", fontsize=10)
        ax.set_ylabel("Change vs. reference (%)")
        ax.grid(True, linestyle=":", alpha=0.4)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        ax.margins(x=0.06)
        ax.legend(title="Step (reference level)", fontsize=8, title_fontsize=8,
                  loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False)

    axes[-1].xaxis.set_major_locator(mdates.AutoDateLocator())
    axes[-1].xaxis.set_major_formatter(mdates.DateFormatter("%Y-%m-%d\nDOY %j"))

    n_pass = step_stats["pass_id"].nunique()
    t0 = step_stats["time"].min().strftime("%Y-%m-%d")
    t1 = step_stats["time"].max().strftime("%Y-%m-%d")
    ref = step_stats["ref_pass"].mode().iloc[0]
    fig.suptitle(
        f"RCS photodiode trend over ice monitor (program {program}): "
        f"{n_pass} passes, {t0} → {t1}\n"
        f"in-exposure median of each step vs. the same step in reference pass {ref}",
        fontsize=11,
    )

    if output:
        parent = os.path.dirname(os.path.abspath(output))
        os.makedirs(parent, exist_ok=True)
        fig.savefig(output, dpi=dpi, bbox_inches="tight")
        print(f"Saved plot to {output}")
    if show:
        plt.show()
    return fig


# ---------------------------------------------------------------------------
# One-call driver (used by `roman-telem --ice-monitor`)
# ---------------------------------------------------------------------------

def run_ice_trend(
    start=None,
    end=None,
    *,
    program: int = DEFAULT_PROGRAM,
    mnemonics: Sequence[str] = DEFAULT_PD_MNEMONICS,
    server: str = "mast",
    api_token: Optional[str] = None,
    mast_token: Optional[str] = None,
    pad_seconds: float = 60.0,
    cache_dir: Optional[str] = None,
    reference_pass: Optional[str] = None,
    max_retries: int = 3,
    retry_delay: float = 1.0,
    output: Optional[str] = None,
    plot_output: Optional[str] = None,
    show: bool = False,
    verbose: bool = True,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Find the program's passes, pull PD telemetry per pass, reduce, and
    optionally save CSVs / plot.  Returns (exposure_stats, step_stats).

    If `output` is given, step stats go to that path and exposure stats to
    `<stem>_exposures<ext>`.
    """
    passes = query_ice_passes(
        program, start, end,
        token=mast_token or os.environ.get("MAST_API_TOKEN"),
        verbose=verbose,
    )
    if not passes:
        print(f"No program {program} passes found in the requested window.")
        return pd.DataFrame(), pd.DataFrame()

    samples = fetch_pass_samples(
        passes, mnemonics,
        api_token=api_token, server=server,
        pad_seconds=pad_seconds, cache_dir=cache_dir,
        max_retries=max_retries, retry_delay=retry_delay,
        verbose=verbose,
    )
    exp_stats = summarize_exposures(samples, passes)
    step_stats = summarize_steps(exp_stats, reference_pass=reference_pass)

    if step_stats.empty:
        print("No PD samples fell inside any exposure window.")
        return exp_stats, step_stats

    if verbose:
        latest = step_stats.sort_values("time").groupby(["mnemonic", "step"]).tail(1)
        cols = ["mnemonic", "step", "ref_pass", "ref_median",
                "pass_id", "median", "change_pct"]
        print("\nLatest pass vs. reference, per step:")
        print(latest[cols].sort_values(["mnemonic", "step"])
              .to_string(index=False, float_format="%.5g"))

    if output:
        stem, ext = os.path.splitext(output)
        ext = ext or ".csv"
        step_stats.to_csv(stem + ext, index=False)
        exp_stats.to_csv(f"{stem}_exposures{ext}", index=False)
        print(f"Saved {len(step_stats)} step rows to {stem + ext} and "
              f"{len(exp_stats)} exposure rows to {stem}_exposures{ext}")

    if plot_output or show:
        plot_ice_trend(step_stats, program=program,
                       output=plot_output, show=show)

    return exp_stats, step_stats
