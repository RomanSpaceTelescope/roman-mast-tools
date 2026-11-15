# roman-phot watch: every cycle crashed on an empty fallback search (2026-11-10/11)

## Symptom
- `_runs/2026111*T*Z/` folders contain only `logs/` (no manifest, no exposures).
- Nothing reduced after ~2026-11-10 06:30 UTC, although MAST has new L2 data.

## Diagnosis
Logs: `/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/_runs/watch-<jobid>.out`.
Cycles watch-43895 through watch-44103 (9 cycles, ~27 h) all end in

```
numpy UFuncNoLoopError: ufunc 'greater_equal' ... (Float64DType, StrDType)
  in roman_mast._client_time_cut
```

```mermaid
flowchart TD
  A[watch cycle: search l2, start >= now-48h] --> B{5000-row cap?}
  B -- yes --> C[split: program > pass > segment > observation]
  C --> D[narrow search rejected by MAST<br/>InvalidQueryError]
  D --> E[rerun without time cut,<br/>cut on time locally: _client_time_cut]
  E --> F{rows returned?}
  F -- ">0" --> G[string compare OK]
  F -- "0 rows" --> H["np.array([]) is float64<br/>float >= 'ISO string' → crash"]
  H --> I[4 retries, ~13 min, then cycle dies<br/>empty run folder]
```

Reproduced on the login node:

```python
_client_time_cut(Table({'exposure_start_time': ['2026-11-09T11:00:00.0']}), '>= 2026-11-09T10:04:29')  # 1 row
_client_time_cut(<same table>[:0], '>= 2026-11-09T10:04:29')   # UFuncTypeError (before fix)
```

## Fix
`roman_mast.py::_client_time_cut` returns an empty table immediately (after fix: 1 row / 0 rows, no error).

## Catch-up
The watch window slides (`--days 2`), so exposures that reached MAST during the outage
with start times older than the next cutoff are not searched again. Run one plan with a
wider window (already-reduced exposures are skipped).

## Follow-up (2026-11-11 19:30 UTC): why the watch "suddenly" broke, and the 1-hour limit

Correction: the last good cycle was watch-43410 (2026-11-10 00:12); crashes start at watch-43453 (03:47), not 43895.

| cycle | MAST search | exposures checked against product list | outcome |
|---|---|---|---|
| 43410 (last good) | 104 s | 12 | 2 tasks submitted |
| 43453 … 44103 | 730–1200 s | – | UFuncTypeError (empty fallback) |
| 44104, 44239 (after fix) | 1376, 1222 s | 250, 258 | killed at 1 h limit in the product-list check |
| plan 44112 (1006 only, 4 h limit) | 1130 s | 744 in 1297 s | finished |

```mermaid
flowchart TD
  A[1006 lands on MAST, 11-09/10:<br/>744 exp x 18 SCAs] --> B[2-day window far over 5000-row cap]
  B --> C[deeper splits → narrow searches MAST rejects]
  C --> D[client-side time-cut fallback]
  D --> E[empty sub-result crash → no cycle completes]
  E --> F[backlog grows → ~250 exposures to check per cycle]
  B --> G[search 2 min → 20+ min]
  F --> H[product-list check > remaining 35 min]
  G --> H --> I[1 h limit kills cycle]
```

Plan: `--exclude-visit-id '01006*'` (verified: matches 0100601…, not 01055…; applied in `list_data` before the
product-list check; `roman-phot-batch plan` forwards it) and `#SBATCH --time=04:00:00` in `slurm/watch.sbatch`.
It does not shorten the search (1006 rows are fetched, then dropped). 1006 must be re-enabled later on big-memory nodes.

## Watch restarted (2026-11-11 ~19:40 UTC)
1006 spans exposure start 2026-11-09T11:58 → 2026-11-10T12:14:39, so a fixed start after it keeps
its ~13.4k rows out of the MAST search server-side (expected: under the 5000-row cap, no splits).

```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
sed -i 's/^#SBATCH --time=01:00:00$/#SBATCH --time=04:00:00/' slurm/watch.sbatch
scancel --name=roman-phot-watch      # 44488 (running) + 44720 (its queued successor)
sbatch --export=ALL,ROMAN_PHOT_ENV=$HOME/env.sh,INTERVAL=3hours --output=$R/watch-%j.out slurm/watch.sbatch \
  --start-date 2026-11-10T12:15:00 --no-dark -- --crowdphot auto --epsf-lib-add $EPSF --gaia      # 44724
sbatch --job-name=roman-phot-catchup --partition=mem-med --cpus-per-task=1 --mem=4G --time=04:00:00 \
  --output=$R/catchup-%j.out --export=ALL,ROMAN_PHOT_ENV=$HOME/env.sh \
  --wrap "slurm/submit.sh --start-date 2026-11-08T00:10:00 --exclude-visit-id '01006*' --no-dark -- ..."  # 44725
```

**To do ~2026-11-12 12:15 UTC:** switch the watch back to `--days 2` (a fixed `--start-date` window
keeps growing); re-enable 1006 on big-memory nodes when it gets new data.

First new cycle (44724): search 211 s (was 1222–1376 s), 6138 rows (still over the cap, one split level), product list on 341 exposures.
Catch-up 44725 exited at once ("another cycle is planning": submit.sh flock held by 44724); resubmitted with `--dependency=afterany:44724`.
Follow-up: the product-list check ran on every exposure in the window, not only the not-done candidates as the plan code intends.

## Second cause: the product-list request has no timeout (found 2026-11-11 20:20 UTC)
Watch 44724 sat 58 min in `get_unique_product_list` (341 exposures; plan 44112 did 744 in 22 min).
On its node (`srun --jobid=44724 --overlap ...`): 1 s CPU in 61 min, state S, an ESTABLISHED
connection to MAST 130.167.220.32:443 with nothing arriving. astroquery's MAST `_request` passes no
timeout to requests (it only compares elapsed time after a reply), so a stalled connection waits
forever. Same step where 44104 and 44239 were killed.

```mermaid
flowchart LR
  A[get_unique_product_list POST] --> B{MAST replies?}
  B -- yes --> C[plan continues]
  B -- "stalls (no timeout)" --> D[sleep until SLURM limit]
  A2[fixed: adapter timeout 300 s] --> E{reply within 300 s?}
  E -- no --> F[ReadTimeout → retry, batch 1000→500→250→125, wait 20/40/80 s]
  E -- yes --> C
```

Fix (`roman_mast.py`): `_product_list_retry` + `_session_default_timeout` mount an HTTPAdapter on the
MAST session that fills in a 300 s timeout. `socket.setdefaulttimeout` does **not** work: requests
passes timeout=None through and blocks (tested against a silent local server). Offline test: silent
server → ReadTimeout after 3 s; retry path 1000 → 500 → 250 then success.
Cancelled hung 44724; catch-up 44744 then started; next watch 44726 at 22:16 UTC (both run the fix).
Not done: the same missing timeout applies to `query_criteria` (its retries never trigger on a hang).
