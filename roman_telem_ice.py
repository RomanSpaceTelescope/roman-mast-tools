#!/usr/bin/env python3
"""
roman_telem_ice.py
------------------
Trend the RCS photodiodes (PD1/PD2) across the ice-monitor programs
(APT 1039, plus 1063 which augments it; DEFAULT_PROGRAMS).

Program structure this module assumes (checked against live MAST, 2026-09/10):
each *pass* of a program is one ice-monitor epoch, made of a fixed sequence
of observations, one per RCS illumination step.  1039: dark + LED bands 1-6,
one exposure each (~15 min, every few hours to days).  1063 (2026-09-24 to
09-27, between 1039 passes 37 and 38): the same seven, then 4 more darks and
4 more band-3 exposures, one pass every 24 min.  Only the first observation
of each illumination state in a pass is trended (later ones are flagged
`repeat`; they agree to < 0.005 %), so both programs measure the same thing.
The PD level differs a lot between steps (e.g. ~0.11 V vs ~0.40 V), so
trending is done per step: each step is compared with the same step in a
reference pass.  Passes from all programs are merged into one series in
time order.

Instead of pulling PD telemetry continuously over weeks and shading the
program windows (`roman-telem rcs_pd --program-spans --program-filter 1039`),
this module:

  1. asks MAST for every exposure in each program and groups them into
     passes (first 10 visit_id digits, unique across programs and plans),
  2. queries the EDB *only* inside each pass window (plus a small pad),
     optionally caching each pass on disk,
  3. keeps the PD samples that fall inside an exposure, and
  4. reduces them to per-(pass, step) statistics, subtracts each pass's
     dark from its LED steps, and computes the percent change of each step
     relative to the same step in a reference pass.  RCS power
     cycles (KNOWN_RCS_RESETS / --ice-reset-after) split the series into
     segments, each referenced to its own first pass, and
  5. plots one small panel per illumination state (dark, LED bands 1-6,
     labeled with center wavelength and matching WFI filter from MAST's
     `led` metadata) with PD1/PD2 overlaid (journal-width,
     vector output via .pdf/.svg).

Invoked from the `roman-telem --ice-monitor` CLI flag, or from Python:

    from roman_telem_ice import run_ice_trend
    exp_stats, step_stats = run_ice_trend(start="2026-09-01", plot_output="ice.png")
"""
from __future__ import annotations

import os
import textwrap
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass, field
from typing import List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd


DEFAULT_PROGRAM = 1039            # the ice monitor; bare pass numbers refer to it
DEFAULT_PROGRAMS = (1039, 1063)   # 1063: dense 24-min passes, 2026-09-24 to 09-27
DEFAULT_PD_MNEMONICS = ("WFI_MCE_SRCS_PD1_V", "WFI_MCE_SRCS_PD2_V")
PD_LABELS = {
    "WFI_MCE_SRCS_PD1_V": "PD1",
    "WFI_MCE_SRCS_PD2_V": "PD2",
}

# RCS LED package bands: band -> (matching WFI filter, measured center nm,
# measured FWHM range nm), at 200 K.  Source: roman_technical_information,
# data/WideFieldInstrument/RelativeCalibrationSystem/WFI_RCS_LEDP_centers_FWHM.ecsv
# (last updated 2025-Aug-29).  MAST's `led` column and the telemetry
# WFI_MCE_SRCS_BANK{1,2}SEL_LED{n} both number LEDs by this band.
RCS_LED_BANDS = {
    1: ("F062", 624, "618-627"),
    2: ("F087", 853, "845-858"),
    3: ("F106", 1039, "1021-1050"),
    4: ("F129", 1270, "1241-1293"),
    5: ("F158", 1481, "1448-1516"),
    6: ("F184", 1670, "1622-1706"),
}


# ---------------------------------------------------------------------------
# Pass / exposure windows from MAST
# ---------------------------------------------------------------------------

@dataclass
class IceExposure:
    visit_id: str
    exposure: int
    step: str                      # illumination state: 'dark', 'band1'..'band6'
                                   # (or observation key if MAST has no LED info)
    observation: str               # segment/observation/visit within the pass
    optical_element: Optional[str]
    start: pd.Timestamp
    end: pd.Timestamp
    led: Optional[int] = None      # RCS LED band from MAST (None for darks)
    exposure_type: Optional[str] = None
    repeat: bool = False           # state already observed earlier in the pass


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


def _query_led_states(program, detector, token, server, verbose) -> dict:
    """{(visit_id, start rounded to 1 s): (led, exposure_type)} from MAST.

    `led` / `exposure_type` aren't carried on roman_mast.Exposure, so this is
    one extra metadata query.  Returns {} (labels fall back to observation
    numbers) if it fails."""
    import roman_mast
    try:
        m = roman_mast.connect(token=token, server=server)
        kw = {"program": program}
        if detector:
            kw["detector"] = detector
        tab = m.query_criteria(**kw, select_cols=[
            "visit_id", "exposure_start_time", "led", "exposure_type"])
    except Exception as e:
        if verbose:
            print(f"⚠ Could not query MAST LED metadata ({e}); "
                  f"labeling steps by observation number.")
        return {}
    out = {}
    for row in tab:
        led = row["led"]
        try:
            led = int(led)
        except (TypeError, ValueError):
            led = None
        key = (str(row["visit_id"]),
               _naive(str(row["exposure_start_time"])).round("1s"))
        out[key] = (led, str(row["exposure_type"]))
    return out


def _state_key(led: Optional[int], exposure_type: Optional[str]) -> str:
    if led is None or "DARK" in (exposure_type or "").upper():
        return "dark"
    return f"band{led}"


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

    leds = _query_led_states(program, detector, token, server, verbose)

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
        pass_id, obs = _split_visit_id(exp.visit_id)
        led_info = leds.get((str(exp.visit_id), t0.round("1s")))
        led, etype = led_info if led_info else (None, None)
        p = passes.setdefault(pass_id, IcePass(pass_id=pass_id))
        p.exposures.append(IceExposure(
            visit_id=str(exp.visit_id),
            exposure=int(exp.exposure),
            step=_state_key(led, etype) if led_info else obs,
            observation=obs,
            optical_element=getattr(exp, "optical_element", None),
            start=t0,
            end=t1,
            led=led,
            exposure_type=etype,
        ))

    out = sorted(passes.values(), key=lambda p: p.start)
    for p in out:
        p.exposures.sort(key=lambda e: e.start)
        _flag_repeats(p)

    if verbose:
        n_exp = sum(len(p.exposures) for p in out)
        print(f"[roman_telem_ice] {len(out)} pass(es), {n_exp} exposure(s) in window")
        if out:
            print(f"  first {out[0].pass_id} @ {out[0].start}, "
                  f"last {out[-1].pass_id} @ {out[-1].start}")
    return out


def _flag_repeats(p: IcePass) -> None:
    """Mark exposures of a state already observed in an earlier observation of
    the pass (1063's trailing darks and band-3 exposures).  Exposures of the
    state's first observation all stay unflagged."""
    first_obs: dict = {}
    for e in p.exposures:
        first_obs.setdefault(e.step, e.observation)
        e.repeat = e.observation != first_obs[e.step]


def program_of(pass_id: str) -> int:
    """'0106302005' -> 1063 (the PPPPP field of the visit_id)."""
    return int(str(pass_id)[:5])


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
                    "program": program_of(p.pass_id),
                    "pass_id": p.pass_id,
                    "step": e.step,
                    "repeat": e.repeat,
                    "observation": e.observation,
                    "led": e.led,
                    "exposure_type": e.exposure_type,
                    "visit_id": e.visit_id,
                    "exposure": e.exposure,
                    "optical_element": e.optical_element,
                    "start": e.start,
                    "end": e.end,
                    "mnemonic": mnem,
                    **_stats(vals),
                })
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# RCS resets / segments
# ---------------------------------------------------------------------------

# Known RCS power cycles, keyed by the last pass *before* the reset (full pass
# id; the reset falls after that pass in time, whichever program comes next).
# Each reset starts a new segment that is re-referenced to its own first pass,
# so the reset offset isn't read as drift.  Override with --ice-reset-after.
KNOWN_RCS_RESETS = {
    "0103902011": "RCS power cycle between passes 11 and 13 (2026-09-13/14)",
}

# Passes still plotted (hollow markers) but never used as a reference: the
# first pass after RCS turn-on, where every LED state and both PDs sit off the
# otherwise flat pre-reset level.  Override with --ice-warmup-pass.
KNOWN_WARMUP_PASSES = {
    "0103902001": "first pass of the program; PDs still settling",
}


def pass_number(pass_id: str) -> int:
    """'0103902011' -> 11 (the AAA field of the visit_id)."""
    return int(str(pass_id)[7:10])


def _normalize_pass_ids(pass_ids: Sequence[str], known: Sequence[str],
                        program: int = DEFAULT_PROGRAM) -> List[str]:
    """Accept full 10-digit pass ids or bare pass numbers ('11').  A bare
    number refers to `program` (the first --ice-program); other programs'
    passes need the full id (1063 reuses pass numbers across plans)."""
    out = []
    for p in pass_ids:
        p = str(p).strip()
        if len(p) == 10:
            out.append(p)
            continue
        hits = [k for k in known
                if program_of(k) == program and pass_number(k) == int(p)]
        if not hits:
            raise ValueError(f"pass {p!r} of program {program} not found in the "
                             f"results (use the full 10-digit pass id for "
                             f"other programs)")
        if len(hits) > 1:
            raise ValueError(f"pass {p!r} is ambiguous ({', '.join(hits)}); "
                             f"use the full 10-digit pass id")
        out.extend(hits)
    return out


def missing_passes(pass_ids: Sequence[str]) -> List[str]:
    """Pass ids absent between the first and last pass present, per program
    and execution plan (pass numbers restart with each plan in 1063)."""
    groups: dict = {}
    for p in set(map(str, pass_ids)):
        groups.setdefault(p[:7], set()).add(pass_number(p))
    out = []
    for prefix, nums in sorted(groups.items()):
        out += [f"{prefix}{n:03d}"
                for n in sorted(set(range(min(nums), max(nums) + 1)) - nums)]
    return out


def format_passes(pass_ids: Sequence[str], program: int = DEFAULT_PROGRAM,
                  label_program: bool = False) -> str:
    """'passes 12 and 58–70' (consecutive numbers as ranges).  Passes of
    `program` are given by number, others by full id; with `label_program`
    each program's list is prefixed with it ('program 1039 passes 2 and 13')."""
    by_prog: dict = {}
    for p in sorted(set(map(str, pass_ids))):
        by_prog.setdefault(program_of(p), []).append(p)
    parts = []
    for prog in sorted(by_prog, key=lambda x: (x != program, x)):
        ids = by_prog[prog]
        if prog == program:
            nums = sorted({pass_number(p) for p in ids})
            items, i = [], 0
            while i < len(nums):
                j = i
                while j + 1 < len(nums) and nums[j + 1] == nums[j] + 1:
                    j += 1
                items.append(str(nums[i]) if j - i < 2 else f"{nums[i]}–{nums[j]}")
                if j - i == 1:
                    items.append(str(nums[j]))
                i = j + 1
            n = len(nums)
        else:
            items, n = ids, len(ids)
        word = "pass" if n == 1 else "passes"
        text = items[0] if len(items) == 1 else \
            f"{', '.join(items[:-1])} and {items[-1]}"
        parts.append(f"{'program ' + str(prog) + ' ' if label_program else ''}"
                     f"{word} {text}")
    return "; ".join(parts)


# ---------------------------------------------------------------------------
# Reduction (per step)
# ---------------------------------------------------------------------------

def summarize_steps(exp_stats: pd.DataFrame,
                    reference_pass: Optional[str] = None,
                    resets_after: Sequence[str] = (),
                    warmup_passes: Sequence[str] = (),
                    dark_subtract: bool = True,
                    include_repeats: bool = False,
                    reset_times: Optional[dict] = None) -> pd.DataFrame:
    """Per-(pass, step, mnemonic) statistics and percent change relative to the
    same step in a reference pass.

    Passes are split into segments at each RCS reset (`resets_after` = the last
    pass before a reset; every pass that starts after that pass ends is in the
    next segment, whatever its program).  `reset_times` ({pass_id: end time})
    covers reset passes missing from `exp_stats`; resets found in neither are
    ignored.  Every segment is referenced to its own first pass
    that is not in `warmup_passes` (warm-up passes stay in the table, flagged
    `warmup`), except the segment containing `reference_pass`, which uses it.

    If `dark_subtract` (default), each LED step's signal is its median minus
    the same PD's dark median from the same pass (`signal`, `dark_median`,
    `dark_pass`; the nearest pass in time if a pass has no dark), and the
    percent change is of that net signal.  The dark step itself is trended
    raw.  Without a dark step, or with dark_subtract=False, `signal` is the
    raw median.

    A step with several exposures uses the sample-weighted mean of their
    medians; `std` is the in-exposure sample scatter (pooled) and `sem` its
    standard error (dark SEM added in quadrature when subtracting).

    Exposures flagged `repeat` (a state observed again later in the same
    pass) are left out unless `include_repeats`."""
    if exp_stats.empty:
        return pd.DataFrame()
    if not include_repeats and "repeat" in exp_stats:
        exp_stats = exp_stats[~exp_stats["repeat"].astype(bool)]

    rows = []
    for (pid, step, mnem), g in exp_stats.groupby(["pass_id", "step", "mnemonic"],
                                                  sort=False):
        w = g["n"].to_numpy(dtype=float)
        std = float(np.sqrt(np.nansum(g["std"] ** 2 * w) / w.sum()))
        rows.append({
            "program": program_of(pid),
            "pass_id": pid, "step": step, "mnemonic": mnem,
            "observation": ",".join(sorted(set(g["observation"]))),
            "exposure_type": ",".join(sorted(set(map(str, g["exposure_type"])))),
            "start": g["start"].min(),
            "end": g["end"].max(),
            "n_exposures": len(g),
            "n_samples": int(w.sum()),
            "median": float(np.average(g["median"], weights=w)),
            "std": std,
            "sem": std / np.sqrt(w.sum()),
        })
    ss = pd.DataFrame(rows)
    ss["time"] = ss["start"] + (ss["end"] - ss["start"]) / 2
    ss = ss.sort_values(["mnemonic", "step", "time"]).reset_index(drop=True)

    all_passes = sorted(set(ss["pass_id"]))
    if reference_pass is not None:
        reference_pass = _normalize_pass_ids([reference_pass], all_passes,
                                             program_of(all_passes[0]))[0]
        if reference_pass not in all_passes:
            raise ValueError(f"reference pass {reference_pass!r} not in results")

    # Segment index = number of resets that end before this pass starts (by
    # time, so passes of different programs interleave correctly)
    pass_start = exp_stats.groupby("pass_id")["start"].min()
    pass_end = dict(reset_times or {})
    pass_end.update(exp_stats.groupby("pass_id")["end"].max())
    cuts = sorted(pass_end[r] for r in resets_after if r in pass_end)
    ss["segment"] = [sum(pass_start[p] > c for c in cuts) for p in ss["pass_id"]]

    ss["warmup"] = ss["pass_id"].isin(set(warmup_passes))

    # Per-pass dark subtraction for LED steps
    ss["signal"] = ss["median"]
    ss["signal_sem"] = ss["sem"]
    ss["dark_median"] = np.nan
    ss["dark_pass"] = None
    darks = ss[ss["step"] == "dark"]
    if dark_subtract and not darks.empty:
        is_led = ss["step"] != "dark"
        for mnem, dk in darks.groupby("mnemonic"):
            dk = dk.sort_values("time")
            sel = is_led & (ss["mnemonic"] == mnem)
            for i in ss.index[sel]:
                same = dk[dk["pass_id"] == ss.at[i, "pass_id"]]
                d = same.iloc[0] if not same.empty else \
                    dk.iloc[(dk["time"] - ss.at[i, "time"]).abs().argmin()]
                ss.at[i, "dark_median"] = d["median"]
                ss.at[i, "dark_pass"] = d["pass_id"]
                ss.at[i, "signal"] = ss.at[i, "median"] - d["median"]
                ss.at[i, "signal_sem"] = float(np.hypot(ss.at[i, "sem"], d["sem"]))
    ss["dark_subtracted"] = ss["dark_median"].notna()

    refs = []
    for (mnem, step, seg), sub in ss.groupby(["mnemonic", "step", "segment"]):
        hit = sub[sub["pass_id"] == reference_pass] if reference_pass else sub.iloc[:0]
        usable = sub[~sub["warmup"]]
        row = (hit.iloc[0] if not hit.empty
               else usable.iloc[0] if not usable.empty else sub.iloc[0])
        refs.append({"mnemonic": mnem, "step": step, "segment": seg,
                     "ref_pass": row["pass_id"], "ref_signal": row["signal"]})
    ss = ss.merge(pd.DataFrame(refs), on=["mnemonic", "step", "segment"], how="left")
    ss["change_pct"] = 100.0 * (ss["signal"] / ss["ref_signal"] - 1.0)
    ss["change_pct_sem"] = 100.0 * ss["signal_sem"] / ss["ref_signal"]
    return add_band_columns(ss)


# ---------------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------------

def _step_order(step: str):
    """Dark first, then LED bands by wavelength, then anything else."""
    if step == "dark":
        return (0, 0, step)
    if step.startswith("band") and step[4:].isdigit():
        return (1, int(step[4:]), step)
    return (2, 0, step)


def step_label(step: str) -> Tuple[str, str]:
    """(bold panel title, detail) for a step key, e.g.
    ('Band 3 · 1039 nm', 'F106, FWHM 1021-1050 nm')."""
    if step == "dark":
        return "Dark", "no LED"
    if step.startswith("band") and step[4:].isdigit():
        band = int(step[4:])
        if band in RCS_LED_BANDS:
            filt, center, fwhm = RCS_LED_BANDS[band]
            return f"Band {band} · {center} nm", f"{filt} · FWHM {fwhm.replace('-', '–')} nm"
        return f"Band {band}", ""
    parts = step.split(".")          # observation-key fallback
    return (f"Obs {int(parts[1])}" if len(parts) == 3 else step), ""


def add_band_columns(step_stats: pd.DataFrame) -> pd.DataFrame:
    """Add led_band / band_filter / band_center_nm columns from `step`."""
    band = step_stats["step"].str.extract(r"^band(\d+)$")[0].astype("Int64")
    step_stats["led_band"] = band
    step_stats["band_filter"] = band.map(
        lambda b: RCS_LED_BANDS[b][0] if pd.notna(b) and b in RCS_LED_BANDS else None)
    step_stats["band_center_nm"] = band.map(
        lambda b: RCS_LED_BANDS[b][1] if pd.notna(b) and b in RCS_LED_BANDS else None)
    return step_stats


# PD identity: color (categorical slots 1-2) + marker, so it survives
# grayscale print and color-vision deficiency.
_PD_STYLE = [
    {"color": "#2a78d6", "marker": "o"},
    {"color": "#eb6834", "marker": "s"},
    {"color": "#1baf7a", "marker": "^"},
    {"color": "#4a3aa7", "marker": "D"},
]

_PUB_RC = {
    "font.size": 8,
    "axes.titlesize": 8.5,
    "axes.labelsize": 8,
    "xtick.labelsize": 7,
    "ytick.labelsize": 7,
    "legend.fontsize": 7.5,
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.direction": "out",
    "ytick.direction": "out",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "savefig.dpi": 300,
    "pdf.fonttype": 42,    # embed TrueType so text stays editable
    "svg.fonttype": "none",
}


def plot_ice_trend(
    step_stats: pd.DataFrame,
    *,
    program: int = DEFAULT_PROGRAM,
    resets_after: Sequence[str] = (),
    title: bool = True,
    ytick_step: Optional[float] = 0.1,
    output: Optional[str] = None,
    show: bool = False,
):
    """Small multiples: one panel per illumination step (shared axes), PD1 and
    PD2 overlaid.  RCS resets are drawn as dashed lines, traces break there,
    and each segment is referenced to its own first pass.  The spare grid slot
    carries the key (PD legend, references, missing passes, error note).
    `program` may be a list; passes of programs after the first are drawn
    with smaller markers (1063's dense block).  `resets_after` is unused (the
    reset lines follow the `segment` column) and kept for compatibility.

    Y gridlines/ticks are every `ytick_step` percent (default 0.1 %), unless
    that would give more than 12 ticks; None uses matplotlib's automatic ticks.

    The figure is sized for a two-column journal page (7.2 in wide); use a
    .pdf/.svg `output` for vector graphics."""
    import matplotlib.pyplot as plt
    import matplotlib.dates as mdates
    from matplotlib.lines import Line2D

    if step_stats is None or step_stats.empty:
        raise ValueError("plot_ice_trend(): no step statistics to plot.")

    mnems = list(dict.fromkeys(sorted(step_stats["mnemonic"])))
    style = {m: _PD_STYLE[i % len(_PD_STYLE)] for i, m in enumerate(mnems)}
    steps = sorted(step_stats["step"].unique(), key=_step_order)
    programs = ([int(program)] if np.ndim(program) == 0
                else [int(x) for x in program])
    if "program" not in step_stats:
        step_stats = step_stats.assign(program=step_stats["pass_id"].map(program_of))
    present = sorted(set(step_stats["program"]),
                     key=lambda x: (programs.index(x) if x in programs else 99, x))
    primary = present[0]
    multi = len(present) > 1

    # Reset marker times: midway between the last pass of a segment and the
    # first of the next
    seg_t = step_stats.groupby("segment")["time"].agg(["min", "max"]).sort_index()
    reset_times = [seg_t["max"].iloc[k] + (seg_t["min"].iloc[k + 1] - seg_t["max"].iloc[k]) / 2
                   for k in range(len(seg_t) - 1)]

    n = len(steps)
    ncols = 2 if n > 1 else 1
    nrows = int(np.ceil((n + 1) / ncols))      # +1 slot for the key

    with plt.rc_context(_PUB_RC):
        fig, axes = plt.subplots(
            nrows, ncols, figsize=(7.2, 1.62 * nrows + (0.55 if title else 0.15)),
            sharex=True, sharey=True, squeeze=False, layout="constrained",
        )
        flat = list(axes.flat)

        for i, s in enumerate(steps):
            ax = flat[i]
            sub = step_stats[step_stats["step"] == s]
            levels = []
            for m in mnems:
                d = sub[sub["mnemonic"] == m].sort_values("time")
                if d.empty:
                    continue
                st = style[m]
                for _, seg in d.groupby("segment"):
                    ax.plot(seg["time"], seg["change_pct"], color=st["color"],
                            lw=1.1, zorder=2)
                    for prog, pg in seg.groupby("program"):
                        small = prog != primary
                        ok, wu = pg[~pg["warmup"]], pg[pg["warmup"]]
                        ax.plot(ok["time"], ok["change_pct"], ls="none",
                                color=st["color"], marker=st["marker"],
                                ms=1.4 if small else 2.8, mew=0, zorder=3)
                        ax.plot(wu["time"], wu["change_pct"], ls="none",
                                color=st["color"], marker=st["marker"],
                                ms=2.0 if small else 3.4, mew=0.9, mfc="white",
                                zorder=3)
                levels.append(f"{PD_LABELS.get(m, m)} {d['median'].median():.3f} V")
            ax.axhline(0, color="0.6", lw=0.6, zorder=0)
            for rt in reset_times:
                ax.axvline(rt, color="0.35", lw=0.8, ls=(0, (4, 3)), zorder=0)
            head, detail = step_label(s)
            ax.set_title(head, loc="left", fontweight="bold", pad=11)
            if detail:
                ax.text(0.0, 1.015, detail, transform=ax.transAxes,
                        ha="left", va="bottom", fontsize=6.5, color="0.35")
            ax.text(1.0, 1.015, "  ·  ".join(levels), transform=ax.transAxes,
                    ha="right", va="bottom", fontsize=6.5, color="0.35")
            ax.grid(True, axis="y", color="0.9", lw=0.5)
            if i % ncols == 0:
                ax.set_ylabel("Change (%)")

        # Show x tick labels on the lowest data panel of every column
        for c in range(ncols):
            col = [i for i in range(n) if i % ncols == c]
            for i in col:
                ax = flat[i]
                ax.tick_params(axis="x", labelbottom=(i == col[-1]))
        if ytick_step:
            lo, hi = flat[0].get_ylim()
            if (hi - lo) / ytick_step <= 12:
                from matplotlib.ticker import MultipleLocator
                flat[0].yaxis.set_major_locator(MultipleLocator(ytick_step))
        loc = mdates.AutoDateLocator(minticks=3, maxticks=6)
        flat[0].xaxis.set_major_locator(loc)
        flat[0].xaxis.set_major_formatter(mdates.ConciseDateFormatter(loc))

        # Key panel(s)
        for ax in flat[n:]:
            ax.set_axis_off()
        key = flat[n]
        handles = [Line2D([], [], color=style[m]["color"], marker=style[m]["marker"],
                          ms=4, lw=1.1, mew=0, label=f"{PD_LABELS.get(m, m)} ({m})")
                   for m in mnems]
        if reset_times:
            handles.append(Line2D([], [], color="0.35", lw=0.8, ls=(0, (4, 3)),
                                  label="RCS power cycle"))
        if step_stats["warmup"].any():
            handles.append(Line2D([], [], color="0.35", ls="none", marker="o",
                                  ms=4, mew=0.9, mfc="white",
                                  label="Warm-up pass (not a reference)"))
        if multi:
            handles.append(Line2D([], [], color="0.35", ls="none", marker="o",
                                  ms=4, mew=0, label=f"Program {primary}"))
            for prog in present[1:]:
                handles.append(Line2D([], [], color="0.35", ls="none", marker="o",
                                      ms=2, mew=0, label=f"Program {prog}"))
        leg = key.legend(handles=handles, loc="upper left", frameon=False,
                         borderaxespad=0, handlelength=2.2)

        ref_ids = sorted(set(step_stats["ref_pass"]))
        miss = missing_passes(step_stats["pass_id"].unique())
        max_err = float(step_stats["change_pct_sem"].max())
        def _passes(ids):
            return format_passes(ids, primary, label_program=multi)

        per_seg = " (one per RCS segment)" if len(ref_ids) > 1 else ""
        if step_stats["dark_subtracted"].any():
            notes = [
                "LED panels: median PD voltage during the exposure minus the "
                f"same pass's dark, relative to {_passes(ref_ids)}{per_seg}.",
                "Dark panel: raw dark voltage, same references.",
            ]
        else:
            notes = [
                "Each point: median PD voltage during the exposure, relative "
                f"to the same LED state in {_passes(ref_ids)}{per_seg}.",
            ]
        if miss:
            notes.append(f"No data for {_passes(miss)}.")
        notes.append(f"Statistical errors ≤ {max_err:.1g} % (smaller than markers).")
        if any(st.startswith("band") for st in steps):
            notes.append("LED centers/FWHM measured at 200 K (RCS LEDP table).")
        # Notes go directly under the legend (measured after a draw)
        fig.canvas.draw()
        leg_bottom = key.transAxes.inverted().transform(
            (0, leg.get_window_extent().y0))[1]
        text = "\n".join(textwrap.fill(n, 62) for n in notes)
        key.text(0.0, leg_bottom - 0.06, text, transform=key.transAxes,
                 ha="left", va="top", fontsize=6.8, color="0.25", linespacing=1.45)

        if title:
            n_pass = step_stats["pass_id"].nunique()
            t0 = step_stats["time"].min().strftime("%Y-%m-%d")
            t1 = step_stats["time"].max().strftime("%Y-%m-%d")
            progs = (f"programs {' + '.join(map(str, present))}" if multi
                     else f"program {primary}")
            fig.suptitle(
                f"RCS photodiode stability during the ice monitor "
                f"({progs}, {n_pass} passes, {t0} to {t1} UTC)",
                fontsize=9.5,
            )

        if output:
            parent = os.path.dirname(os.path.abspath(output))
            os.makedirs(parent, exist_ok=True)
            fig.savefig(output, bbox_inches="tight")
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
    program=DEFAULT_PROGRAMS,
    mnemonics: Sequence[str] = DEFAULT_PD_MNEMONICS,
    server: str = "mast",
    api_token: Optional[str] = None,
    mast_token: Optional[str] = None,
    pad_seconds: float = 60.0,
    cache_dir: Optional[str] = None,
    reference_pass: Optional[str] = None,
    resets_after: Optional[Sequence[str]] = None,
    warmup_passes: Optional[Sequence[str]] = None,
    dark_subtract: bool = True,
    include_repeats: bool = False,
    title: bool = True,
    ytick_step: Optional[float] = 0.1,
    max_retries: int = 3,
    retry_delay: float = 1.0,
    output: Optional[str] = None,
    plot_output: Optional[str] = None,
    show: bool = False,
    verbose: bool = True,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Find the programs' passes, pull PD telemetry per pass, reduce, and
    optionally save CSVs / plot.  Returns (exposure_stats, step_stats).

    `program` is one APT program or a list (default DEFAULT_PROGRAMS: 1039
    and 1063); their passes are merged into one series in time order.
    `resets_after` lists the last pass before each RCS reset (full pass id, or
    pass number of the first program); None uses the KNOWN_RCS_RESETS of the
    selected programs, [] means no resets.  `warmup_passes` works the same way
    with KNOWN_WARMUP_PASSES.  If `output` is given, step stats go to that
    path and exposure stats to `<stem>_exposures<ext>`.
    """
    programs = [int(program)] if np.ndim(program) == 0 else [int(p) for p in program]
    passes = []
    for prog in programs:
        passes += query_ice_passes(
            prog, start, end,
            token=mast_token or os.environ.get("MAST_API_TOKEN"),
            verbose=verbose,
        )
    passes.sort(key=lambda p: p.start)
    prog_txt = " + ".join(map(str, programs))
    if not passes:
        print(f"No program {prog_txt} passes found in the requested window.")
        return pd.DataFrame(), pd.DataFrame()

    samples = fetch_pass_samples(
        passes, mnemonics,
        api_token=api_token, server=server,
        pad_seconds=pad_seconds, cache_dir=cache_dir,
        max_retries=max_retries, retry_delay=retry_delay,
        verbose=verbose,
    )
    exp_stats = summarize_exposures(samples, passes)
    if exp_stats.empty:
        print("No PD samples fell inside any exposure window.")
        return exp_stats, pd.DataFrame()

    known = sorted(exp_stats["pass_id"].unique())
    all_ids = sorted({p.pass_id for p in passes})
    if resets_after is None:
        resets_after = [r for r in KNOWN_RCS_RESETS if program_of(r) in programs]
    else:
        resets_after = _normalize_pass_ids(resets_after, all_ids, programs[0])
    # Only resets inside the queried range split anything: a reset pass
    # outside the window is before or after every pass in it
    pass_end = {p.pass_id: p.end for p in passes}
    t_last = max(p.start for p in passes)
    resets_after = [r for r in resets_after
                    if r in pass_end and pass_end[r] < t_last]
    if warmup_passes is None:
        warmup_passes = [w for w in KNOWN_WARMUP_PASSES if program_of(w) in programs]
    else:
        warmup_passes = _normalize_pass_ids(warmup_passes, known, programs[0])

    step_stats = summarize_steps(exp_stats, reference_pass=reference_pass,
                                 resets_after=resets_after,
                                 warmup_passes=warmup_passes,
                                 dark_subtract=dark_subtract,
                                 include_repeats=include_repeats,
                                 reset_times=pass_end)

    if verbose:
        multi = len(programs) > 1
        if resets_after:
            print(f"\nRCS resets after "
                  f"{format_passes(resets_after, programs[0], multi)}")
        wu = [w for w in warmup_passes if w in set(known)]
        if wu:
            print(f"Warm-up {format_passes(wu, programs[0], multi)}, "
                  f"not used as reference")
        n_rep = int(exp_stats["repeat"].sum() / max(1, exp_stats["mnemonic"].nunique()))
        if n_rep:
            print(f"Repeated-state exposures "
                  f"{'included' if include_repeats else 'left out'}: {n_rep}")
        miss = missing_passes(known)
        if miss:
            print(f"Missing {format_passes(miss, programs[0], multi)}")
        latest = step_stats.sort_values("time").groupby(["mnemonic", "step"]).tail(1)
        cols = ["mnemonic", "step", "ref_pass", "ref_signal",
                "pass_id", "signal", "change_pct"]
        print("\nLatest pass vs. reference, per step:")
        print(latest[cols].sort_values(["mnemonic", "step"])
              .to_string(index=False, float_format="%.5g"))

    if output:
        stem, ext = os.path.splitext(output)
        ext = ext or ".csv"
        os.makedirs(os.path.dirname(os.path.abspath(output)), exist_ok=True)
        step_stats.to_csv(stem + ext, index=False)
        exp_stats.to_csv(f"{stem}_exposures{ext}", index=False)
        print(f"Saved {len(step_stats)} step rows to {stem + ext} and "
              f"{len(exp_stats)} exposure rows to {stem}_exposures{ext}")

    if plot_output or show:
        plot_ice_trend(step_stats, program=programs, resets_after=resets_after,
                       title=title, ytick_step=ytick_step,
                       output=plot_output, show=show)

    return exp_stats, step_stats
