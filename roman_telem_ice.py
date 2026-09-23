#!/usr/bin/env python3
"""
roman_telem_ice.py
------------------
Trend the RCS photodiodes (PD1/PD2) across the ice-monitor program
(APT 1039 by default).

Instead of pulling PD telemetry continuously over weeks and shading the
program windows (`roman-telem rcs_pd --program-spans --program-filter 1039`),
this module:

  1. asks MAST for every exposure in the ice-monitor program,
  2. queries the EDB *only* inside each visit's time window (plus a small pad),
  3. keeps the PD samples that fall inside an exposure, and
  4. reduces them to per-exposure and per-visit statistics, with the percent
     change of each visit relative to a reference visit (default: the first).

Invoked from the `roman-telem --ice-monitor` CLI flag, or from Python:

    from roman_telem_ice import run_ice_trend
    exp_stats, visit_stats = run_ice_trend(start="2026-08-01", plot_output="ice.png")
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

# Categorical slots 1-2 (blue, orange), assigned in fixed order per mnemonic.
_SERIES_COLORS = ("#2a78d6", "#eb6834", "#1baf7a", "#eda100")


# ---------------------------------------------------------------------------
# Visit / exposure windows from MAST
# ---------------------------------------------------------------------------

@dataclass
class IceExposure:
    visit_id: str
    exposure: int
    optical_element: Optional[str]
    start: pd.Timestamp
    end: pd.Timestamp


@dataclass
class IceVisit:
    visit_id: str
    exposures: List[IceExposure] = field(default_factory=list)

    @property
    def start(self) -> pd.Timestamp:
        return min(e.start for e in self.exposures)

    @property
    def end(self) -> pd.Timestamp:
        return max(e.end for e in self.exposures)


def _naive(ts: pd.Timestamp) -> pd.Timestamp:
    """EDB ObsTime is tz-naive UTC; normalize MAST timestamps to match."""
    ts = pd.Timestamp(ts)
    return ts.tz_convert("UTC").tz_localize(None) if ts.tz is not None else ts


def query_ice_visits(
    program: int = DEFAULT_PROGRAM,
    start=None,
    end=None,
    *,
    detector: Optional[str] = "WFI04",   # one SCA is enough for timing
    kinds: Optional[str] = "all",
    token: Optional[str] = None,
    server: Optional[str] = None,
    verbose: bool = True,
) -> List[IceVisit]:
    """Return the program's visits (with exposure windows) overlapping [start, end].

    `start`/`end` may be None to take every visit MAST knows about.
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

    visits: dict = {}
    for exp in res.exposures:
        win = _exposure_time_window(exp)
        if win is None:
            continue
        t0, t1 = _naive(win[0]), _naive(win[1])
        if (t_lo is not None and t1 < t_lo) or (t_hi is not None and t0 > t_hi):
            continue
        v = visits.setdefault(exp.visit_id, IceVisit(visit_id=exp.visit_id))
        v.exposures.append(IceExposure(
            visit_id=exp.visit_id,
            exposure=int(exp.exposure),
            optical_element=getattr(exp, "optical_element", None),
            start=t0,
            end=t1,
        ))

    out = sorted(visits.values(), key=lambda v: v.start)
    for v in out:
        v.exposures.sort(key=lambda e: e.start)

    if verbose:
        n_exp = sum(len(v.exposures) for v in out)
        print(f"[roman_telem_ice] {len(out)} visit(s), {n_exp} exposure(s) in window")
        for v in out:
            print(f"  {v.visit_id}  {v.start} → {v.end}  ({len(v.exposures)} exp)")
    return out


# ---------------------------------------------------------------------------
# PD telemetry, one short EDB query per visit
# ---------------------------------------------------------------------------

def _cache_path(cache_dir: str, visit_id: str, mnemonic: str) -> str:
    return os.path.join(cache_dir, f"{visit_id}_{mnemonic}.csv")


def fetch_visit_samples(
    visits: Sequence[IceVisit],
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
    """Query each mnemonic over each visit window and return a long DataFrame
    with columns ObsTime, EUValue, mnemonic, visit_id.

    If `cache_dir` is given, each (visit, mnemonic) result is written there and
    re-used on later runs, so only new visits hit the EDB.  Visits that ended
    less than an hour ago are not cached (telemetry may still be arriving).
    """
    if querier is None:
        from roman_telem import MASTEngDBQuery
        querier = MASTEngDBQuery(api_token=api_token, server=server)

    if cache_dir:
        os.makedirs(cache_dir, exist_ok=True)
    pad = pd.Timedelta(seconds=pad_seconds)
    cache_cutoff = pd.Timestamp.utcnow().tz_localize(None) - pd.Timedelta(hours=1)

    def _one(visit: IceVisit, mnem: str) -> pd.DataFrame:
        path = _cache_path(cache_dir, visit.visit_id, mnem) if cache_dir else None
        if path and os.path.exists(path):
            df = pd.read_csv(path, parse_dates=["ObsTime"])
        else:
            df = querier._query_mnemonic_with_retries(
                mnem, visit.start - pad, visit.end + pad, "csv",
                max_retries=max_retries, retry_delay=retry_delay, verbose=False,
            )
            if df.empty or "ObsTime" not in df.columns:
                return pd.DataFrame()
            df = df[["ObsTime", "EUValue"]].copy()
            if path and visit.end < cache_cutoff:
                df.to_csv(path, index=False)
        df["mnemonic"] = mnem
        df["visit_id"] = visit.visit_id
        return df

    jobs = [(v, m) for v in visits for m in mnemonics]
    frames = []
    with ThreadPoolExecutor(max_workers=max(1, max_workers)) as pool:
        futs = {pool.submit(_one, v, m): (v, m) for v, m in jobs}
        for i, fut in enumerate(as_completed(futs), 1):
            v, m = futs[fut]
            try:
                df = fut.result()
            except Exception as e:
                if verbose:
                    print(f"✗ {v.visit_id} {m}: {e}")
                continue
            if verbose:
                print(f"  [{i}/{len(jobs)}] {v.visit_id} {m}: {len(df)} samples")
            if not df.empty:
                frames.append(df)

    if not frames:
        return pd.DataFrame(columns=["ObsTime", "EUValue", "mnemonic", "visit_id"])
    out = pd.concat(frames, ignore_index=True)
    out["ObsTime"] = pd.to_datetime(out["ObsTime"])
    out["EUValue"] = pd.to_numeric(out["EUValue"], errors="coerce")
    return out.sort_values(["mnemonic", "ObsTime"]).reset_index(drop=True)


# ---------------------------------------------------------------------------
# Reduction
# ---------------------------------------------------------------------------

def summarize_exposures(samples: pd.DataFrame,
                        visits: Sequence[IceVisit]) -> pd.DataFrame:
    """Per-(exposure, mnemonic) statistics of the PD samples inside each exposure."""
    rows = []
    if samples.empty:
        return pd.DataFrame(rows)
    by_visit = {vid: g for vid, g in samples.groupby("visit_id")}
    for v in visits:
        vs = by_visit.get(v.visit_id)
        if vs is None:
            continue
        for e in v.exposures:
            inside = vs[(vs["ObsTime"] >= e.start) & (vs["ObsTime"] <= e.end)]
            for mnem, g in inside.groupby("mnemonic"):
                vals = g["EUValue"].dropna().to_numpy()
                if vals.size == 0:
                    continue
                rows.append({
                    "visit_id": v.visit_id,
                    "exposure": e.exposure,
                    "optical_element": e.optical_element,
                    "start": e.start,
                    "end": e.end,
                    "mnemonic": mnem,
                    "n": vals.size,
                    "median": float(np.median(vals)),
                    "mean": float(np.mean(vals)),
                    "std": float(np.std(vals, ddof=1)) if vals.size > 1 else np.nan,
                })
    return pd.DataFrame(rows)


def summarize_visits(exp_stats: pd.DataFrame,
                     reference_visit: Optional[str] = None) -> pd.DataFrame:
    """Per-(visit, mnemonic) median of the exposure medians, spread across
    exposures, and percent change relative to `reference_visit` (default:
    the earliest visit)."""
    if exp_stats.empty:
        return pd.DataFrame()
    g = exp_stats.groupby(["visit_id", "mnemonic"], sort=False)
    vs = g.agg(
        start=("start", "min"),
        end=("end", "max"),
        n_exposures=("exposure", "nunique"),
        n_samples=("n", "sum"),
        median=("median", "median"),
        std=("median", "std"),
    ).reset_index()
    vs["time"] = vs["start"] + (vs["end"] - vs["start"]) / 2
    vs = vs.sort_values(["mnemonic", "time"]).reset_index(drop=True)

    ref_vid = reference_visit or vs.sort_values("time")["visit_id"].iloc[0]
    refs = vs.loc[vs["visit_id"] == ref_vid].set_index("mnemonic")["median"]
    if refs.empty:
        raise ValueError(f"reference visit {ref_vid!r} not in results")
    vs["ref_visit"] = ref_vid
    vs["ref_median"] = vs["mnemonic"].map(refs)
    vs["change_pct"] = 100.0 * (vs["median"] / vs["ref_median"] - 1.0)
    vs["change_pct_std"] = 100.0 * vs["std"] / vs["ref_median"]
    return vs


# ---------------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------------

def plot_ice_trend(
    visit_stats: pd.DataFrame,
    exp_stats: Optional[pd.DataFrame] = None,
    *,
    program: int = DEFAULT_PROGRAM,
    output: Optional[str] = None,
    show: bool = False,
    dpi: int = 130,
):
    """Two stacked panels sharing a time axis:
    top = PD voltage (visit median ± std across exposures, faint per-exposure dots);
    bottom = percent change of each visit vs. the reference visit."""
    import matplotlib.pyplot as plt
    import matplotlib.dates as mdates

    if visit_stats is None or visit_stats.empty:
        raise ValueError("plot_ice_trend(): no visit statistics to plot.")

    mnems = list(dict.fromkeys(visit_stats["mnemonic"]))
    colors = {m: _SERIES_COLORS[i % len(_SERIES_COLORS)] for i, m in enumerate(mnems)}

    fig, (ax_v, ax_p) = plt.subplots(
        2, 1, figsize=(11, 6.5), dpi=dpi, sharex=True,
        gridspec_kw={"height_ratios": [3, 2]}, layout="constrained",
    )

    for m in mnems:
        c = colors[m]
        lab = PD_LABELS.get(m, m)
        vs = visit_stats[visit_stats["mnemonic"] == m]
        if exp_stats is not None and not exp_stats.empty:
            es = exp_stats[exp_stats["mnemonic"] == m]
            t = es["start"] + (es["end"] - es["start"]) / 2
            ax_v.plot(t, es["median"], ".", color=c, alpha=0.25, ms=4, zorder=1)
        ax_v.errorbar(vs["time"], vs["median"], yerr=vs["std"].fillna(0),
                      fmt="o-", color=c, lw=2, ms=6, capsize=3, zorder=3,
                      label=f"{lab} ({m})")
        ax_p.errorbar(vs["time"], vs["change_pct"], yerr=vs["change_pct_std"].fillna(0),
                      fmt="o-", color=c, lw=2, ms=6, capsize=3, label=lab)

    ax_p.axhline(0, color="0.5", lw=1, zorder=0)

    ax_v.set_ylabel("PD voltage (V)")
    ax_p.set_ylabel("Change vs. reference visit (%)")
    ax_v.legend(loc="best", fontsize=9, frameon=False)
    ax_p.legend(loc="best", fontsize=9, frameon=False)
    for ax in (ax_v, ax_p):
        ax.grid(True, linestyle=":", alpha=0.4)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    ax_p.xaxis.set_major_locator(mdates.AutoDateLocator())
    ax_p.xaxis.set_major_formatter(mdates.DateFormatter("%Y-%m-%d\nDOY %j"))

    n_vis = visit_stats["visit_id"].nunique()
    t0 = visit_stats["time"].min().strftime("%Y-%m-%d")
    t1 = visit_stats["time"].max().strftime("%Y-%m-%d")
    ref_vid = visit_stats["ref_visit"].iloc[0]
    fig.suptitle(
        f"RCS photodiode trend over ice monitor (program {program})\n"
        f"{n_vis} visit(s), {t0} → {t1}; reference visit {ref_vid}; "
        f"error bars = std of exposure medians",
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
    reference_visit: Optional[str] = None,
    max_retries: int = 3,
    retry_delay: float = 1.0,
    output: Optional[str] = None,
    plot_output: Optional[str] = None,
    show: bool = False,
    verbose: bool = True,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Find the program's visits, pull PD telemetry per visit, reduce, and
    optionally save CSVs / plot.  Returns (exposure_stats, visit_stats).

    If `output` is given, visit stats go to that path and exposure stats to
    `<stem>_exposures<ext>`.
    """
    visits = query_ice_visits(
        program, start, end,
        token=mast_token or os.environ.get("MAST_API_TOKEN"),
        verbose=verbose,
    )
    if not visits:
        print(f"No program {program} visits found in the requested window.")
        return pd.DataFrame(), pd.DataFrame()

    samples = fetch_visit_samples(
        visits, mnemonics,
        api_token=api_token, server=server,
        pad_seconds=pad_seconds, cache_dir=cache_dir,
        max_retries=max_retries, retry_delay=retry_delay,
        verbose=verbose,
    )
    exp_stats = summarize_exposures(samples, visits)
    visit_stats = summarize_visits(exp_stats, reference_visit=reference_visit)

    if visit_stats.empty:
        print("No PD samples fell inside any exposure window.")
        return exp_stats, visit_stats

    if verbose:
        cols = ["visit_id", "mnemonic", "time", "n_exposures",
                "median", "std", "change_pct"]
        with pd.option_context("display.width", 140, "display.max_rows", 200):
            print(visit_stats[cols].to_string(index=False, float_format="%.5g"))

    if output:
        stem, ext = os.path.splitext(output)
        ext = ext or ".csv"
        visit_stats.to_csv(stem + ext, index=False)
        exp_stats.to_csv(f"{stem}_exposures{ext}", index=False)
        print(f"Saved {len(visit_stats)} visit rows to {stem + ext} and "
              f"{len(exp_stats)} exposure rows to {stem}_exposures{ext}")

    if plot_output or show:
        plot_ice_trend(visit_stats, exp_stats, program=program,
                       output=plot_output, show=show)

    return exp_stats, visit_stats
