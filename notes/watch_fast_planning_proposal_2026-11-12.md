# Proposal: make the watch's planning step take minutes, not an hour (2026-11-12)

Follow-up to [watch_empty_query_crash_2026-11-12_followup.md](watch_empty_query_crash_2026-11-12_followup.md).
That fix (timeouts + 200-row chunks) stops hangs, but a cycle still needs ~60 min to check 6300 rows.
Here: where the time goes, live measurements, and a redesign.

## Where the time goes
A watch cycle (`roman-phot-batch plan`) makes two kinds of MAST calls:

```mermaid
flowchart LR
  S["1. query_criteria<br/>metadata search, 1 row per SCA file<br/>6300 rows: 186 s"] --> G["gate: which exposures<br/>have all 18 SCAs (local)"]
  G --> V["2. get_unique_product_list<br/>'can MAST serve these files?'<br/>6300 rows: ~60 min"]
  V --> M[manifest + sbatch array]
```

The product list is the problem. MAST answers it per row, at 0.1–0.8 s per row, and returns **every**
product of the row (~8 files: cal, asdf variants, …), which we then throw away except `_cal.asdf`.
The website feels fast because it shows the first page of a metadata search with a few columns; it never
enumerates products for thousands of rows.

## Measurements (login node, 2026-11-12, window `exposure_start_time >= 2026-11-10T12:15`)
Command: `python -I _scratch/plist_probe/probe.py` (astroquery `MastMissions(mission='roman')`, token from `mast_api_token.txt`).

| request | time | rows |
|---|---|---|
| current search: all SCAs, default columns, capped → split on program | 186 s | 6300 |
| **A**: same window, `detector='WFI01'`, 3 columns | **22.7 s** | 447 (→ programs 1023, 1042, 1043, 1060) |
| **B**: one program (1060), all SCAs, 3 columns | **13.9 s** | 1620 |
| **C**: product list, 20 exposures × 1 SCA | **7.6 s** | 20 rows in, 165 products out |
| current product-list check, 350 exposures × 18 SCAs | ~3600 s | 6300 rows in |

## Proposed design

```mermaid
flowchart TD
  A["A. probe: window + detector=WFI01, cols program/fileSetName/time<br/>~20 s → list of programs with new data"] --> P{for each program}
  P --> B["B. search that program only, all SCAs, few columns<br/>~15 s each, always under the 5000 cap (no splits)"]
  B --> D["drop exposures already done / claimed (local, S3 listing)"]
  D --> G["gate on metadata rows: all 18 SCAs present?"]
  G --> C["C. product list on ONE row per candidate exposure<br/>~0.4 s/exposure, chunks of 50, 300 s timeout"]
  C --> M["manifest; worker skips any SCA whose download 404s"]
```

1. **Program-first search (your second idea).** Probe one SCA to find which programs have data in the
   window, then search each program on its own. No 5000-row cap, no split recursion, no
   InvalidQueryError → client time-cut fallback (the path that crashed on 11-10). A program that is
   itself > 5000 rows in 2 days (1006: 13.4k) still falls back to the existing split, but only for that
   program, and `--exclude-visit-id`/`--exclude-program` can drop it *before* it is searched.
2. **Select only the columns the planner needs** (`fileSetName`, `program`, `exposure_start_time`,
   `exposure_end_time`, `optical_element`, `detector`). Default columns are many times more data per row.
3. **Product list on one SCA per exposure (your first idea), or not at all.** The 18 per-SCA rows only
   tell us that each SCA's metadata exists, which the search already says. What the check really
   protects against is "metadata ingested, files not yet servable", and that happens per exposure
   (one ingest), so one sentinel row is enough: 350 exposures ≈ 2–3 min instead of 60.
   The remaining risk (one SCA's file missing while its metadata is there) is handled where it is
   cheap: the worker gets a 404 on that one download, skips the SCA, and logs it. Need to confirm the
   worker does skip rather than fail the exposure (to check in `roman_phot.py` before implementing).
4. **Don't re-verify the same exposure every cycle.** Cache verified exposure keys in
   `<runs_root>/verified.json`; an exposure verified once never goes back to MAST.
5. **Add `query_criteria` to the timeout adapter** (still open from the follow-up).

Expected cycle cost with today's window: probe 20 s + 4 programs × 15 s + 350 × 0.4 s ≈ **4 min**
(vs 186 s + 60 min now). In steady state (a handful of new exposures every 3 h) under 2 min.

## Alternatives considered
- **Skip the product list entirely** (`--no-enumerate-products` already exists): fastest, but on
  11-09/10 SCAs were showing up hours apart, so we need at least the metadata gate (kept) and a
  per-exposure check (step 3).
- **Bigger timeouts / more chunks**: what we have now; correct but still ~1 h.

## Decision needed
Implement steps 1–5 in `roman_mast.py` (`list_data`: program-first path, slim columns) and
`roman_phot_batch.py` (`_gate_complete`: sentinel verify + cache), then test on the current window
against the 45125 manifest (same exposure set expected).

---

# Implemented (2026-11-12 04:00–05:00 UTC)

![plan time per cycle](figures/watch_plan_time_2026-11-12.png)

## What changed vs the proposal
Two measurements changed the plan:

1. **Number of searches matters, not their size.** Each MAST search costs 15–35 s whatever its rows
   (1023 on one SCA: 16 s for 280 rows; 1060 all columns: 10–34 s for 1620). Program 1023 alone is
   now > 5000 rows, so it needs 18 per-SCA searches; serially the search took 1101 s (test 45176).
   Searches overlap well (4 programs: 54 s in parallel vs ~100 s serial) → run 6 at a time: 338 s.
   One search with a list of 9 detectors was no faster (96 s). Slim columns gave nothing measurable,
   so the columns were left as they are.
2. **The product list is unreliable as well as slow.** One-SCA check of 1023 (280 rows): 387 s
   (1.4 s/row) and **20 exposures reported as unserved that are on MAST** (checked by hand:
   `r0102301039001001001_0004_wfi01_f146_cal.asdf` exists); a second run flagged a *different* 20.
   MAST drops ~7 % of rows from `get_unique_product_list` at random. So it is now **off by default**;
   the metadata rows decide, and the worker already skips (with a warning) an SCA it can't stream.

## Code
```mermaid
flowchart TD
  W[watch cycle] --> Q{"time window, no program/visit/detector pinned?"}
  Q -- no --> OLD[old path: search + split on cap]
  Q -- yes --> P["probe WFI01 and WFI10, column 'program'<br/>→ programs + rows per SCA"]
  P --> X["drop programs fully excluded by --exclude-visit-id ('01006*')"]
  X --> T{"rows/SCA × 18 > 4000?"}
  T -- no --> S1[one search for the program]
  T -- yes --> S18[18 per-SCA searches]
  S1 & S18 --> POOL["thread pool, 6 at a time; 300 s read timeout on every MAST call"]
  POOL --> G["gate on metadata SCAs → manifest"]
  G -. "--enumerate-products" .-> V["product list on 1 SCA/exposure,<br/>cache &lt;runs-root&gt;/verified_exposures.json<br/>(--verify-all-scas: all 18)"]
```
- `roman_mast.py`: `_query_program_first`, `_program_excluded`, `_PROBE_DETECTORS`; `_query_criteria_retry`
  now mounts the timeout adapter; `verify_exposures(..., sentinel=True)`.
- `roman_phot_batch.py`: default `enumerate_products=False`; `--verify-all-scas`; verified-exposure cache.
- Docs: `slurm/README.md`, `docs/reference/program-tools.md`.
- Limit: a program whose new files are on neither WFI01 nor WFI10 is not searched until one of them
  arrives (next cycle).

## Tests (SLURM, mem-med, 1 CPU, 4 GB, 1 h; window `--start-date 2026-11-10T12:15:00 --no-dark`,
   `--runs-root /mnt/.../_scratch/fastplan_20261112` so nothing real is claimed or submitted)
```bash
sbatch --job-name=fastplan-test --partition=mem-med --cpus-per-task=1 --mem=4G --time=01:00:00 \
  --output=$T/plan-%j.out --wrap "cd $PWD && roman-phot-batch plan --manifest $T/run2/manifest.jsonl \
  --runs-root $T --chunk 8 --start-date 2026-11-10T12:15:00 --no-dark -- --crowdphot auto \
  --epsf-lib-add $EPSF --gaia"
```
| job | code | search | product list | result |
|---|---|---|---|---|
| 45125 (reference, real watch) | old | 186 s | 3456 s (6300 rows) | 350 exposures, all 18 SCAs |
| 45175 | program-first, no size check | – | – | cancelled: 1023 hit the cap, split recursion |
| 45176 | serial, 1-SCA product list | 1101 s | 681 s (448 rows) | 467 found, 20 false "waiting" |
| 45185 | parallel, no product list | 338 s | – | 467 found, 0 waiting |

Against 45125: all 331 shared exposures have identical SCA lists; the other 19 reference exposures
are not in the test manifests, I think because array 45167 finished them in the meantime (45176
reported 19 "already done"; not checked one by one). New programs since 45125: 1049, more of 1023.

## Watch restarted 04:45 UTC
```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
scancel --name=roman-phot-watch          # pending 45010's successor
sbatch --export=ALL,ROMAN_PHOT_ENV=$HOME/env.sh,INTERVAL=3hours --output=$R/watch-%j.out slurm/watch.sbatch \
  --days 2 --exclude-visit-id '01006*' --no-dark -- --crowdphot auto --epsf-lib-add $EPSF --gaia   # 45189
```
45189: search 319 s, 468 exposures, 1 to run (array 45192), 416 claimed by arrays 45167/45181; next cycle 45191 at 07:51.
45010 (04:23, had started before the scancel, ran the half-edited code) planned 117 → array 45181.
This is the `--days 2` switch the 12:17 reminder was for. Still open: the 2026-11-08 → 11-10 catch-up.

## Catch-up 2026-11-08 → now (05:01 UTC)
```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
sbatch --job-name=roman-phot-catchup --partition=mem-med --cpus-per-task=1 --mem=4G --time=04:00:00 \
  --output=$R/catchup-%j.out --export=ALL,ROMAN_PHOT_ENV=$HOME/env.sh,PARTITION=mem-bigger-st \
  --wrap "slurm/submit.sh --start-date 2026-11-08T00:10:00 --exclude-visit-id '01006*' --no-dark -- \
          --crowdphot auto --epsf-lib-add $EPSF --gaia"                                   # 45194
scontrol update jobid=45198 partition=cpun-2xlg,mem-bigger-st   # env.sh's PARTITION overrode mine
```
- 45194: 11 programs in the window (1006 skipped), search 294 s, 659 exposures: 3 to run, 255 done,
  401 claimed by arrays 45167/45181 → array 45198 (runs on mem-bigger-st), report 45199.
- Trap: `~/env.sh` sets `PARTITION=cpun-2xlg` and `submit.sh` sources it inside the job, so
  `--export=...,PARTITION=` is ignored. Change the partition after submission or edit env.sh.
- The backlog is not the catch-up: it is the 46 pending tasks of 45167/45181 on cpun-2xlg (15/15 nodes busy).
