# Watch follow-up, 2026-11-12 02:20 UTC: the timeout fix was on the wrong call

## What happened overnight
| job | what | outcome |
|---|---|---|
| catch-up 44744 | start 2026-11-08, no 1006 | search 3997 s (67 min), then 352 exposures sent to the product-list check; **killed by its 4 h limit at 00:26** (stuck ~3 h) |
| watch 44726 (22:16) | exited at once: catch-up held the planning lock; queued 44884 | – |
| watch 44884 (01:23) | search 123 s, 6300 rows, 350 exposures to product list; **stuck 51 min**, connection silent for 48 min | cancelled 02:17 |

## Why my 20:20 timeout fix never fired
`roman_mast.py` calls MAST's `get_unique_product_list` in **two** places:
1. `list_data(enumerate_products=True)`: patched with the 300 s timeout.
2. `verify_exposures()`: **not patched**. This is the one `roman-phot-batch plan` uses (it sets
   `enumerate_products=False`, then verifies only the candidate exposures; log line
   `get_unique_product_list on N rows (M exposure(s))`).

Both stalled runs logged the second form. Fixed now: `verify_exposures` calls `_product_list_retry`.
Evidence the timeout works on the real client (tiny live request, spy on `HTTPAdapter.send`): the
product-list POST reached the network layer with `timeout=300`.

```mermaid
flowchart TD
  P[roman-phot-batch plan] --> L["list_data(enumerate_products=False)<br/>search + local filenames"]
  L --> V["verify_exposures(candidates)"]
  V --> G["get_unique_product_list (MAST POST)"]
  G -- "before: no timeout" --> H[hangs until SLURM kills the job]
  G -- "after: 300 s read timeout + 4 retries, batch 1000→500→250→125" --> OK[plan continues]
```

## Diagnosis tools (what I could and couldn't do)
- `srun --jobid=J --overlap` runs a command inside a running job's allocation: used `ps`, `/proc/PID/*`, `ss -tni`.
- `py-spy dump` is blocked (ptrace_scope=1). A copy is at `_tools/pyspy/py-spy` if that changes.
- A hung request shows as: 1 thread, state S, `wchan=wait_woken`, CPU time ~1 s per hour, ESTAB socket with a large `lastrcv`.

## Still open
- Cycle 45090 is the first with the call-site fix. Its result decides whether the watch is healthy.
- The catch-up for 2026-11-08 → 11-10 12:15 (other programs) has not run; the watch starts at 11-10 12:15.
- `query_criteria` still has no timeout. A hang there would look the same (log silent, CPU idle).
- Switch the watch to `--days 2` ~Nov 12 12:17 UTC (reminder d12199a5).

## Update 02:40–03:20 UTC: the timeout fires, MAST is slow, helper now chunks

### 1. The timeout works once it is on the right call
Watch 45090 (first cycle with `verify_exposures` patched) logged
`get_unique_product_list failed (ReadTimeout), attempt 1/4 … batch 500`, then attempt 2 (batch 250):
a stalled request now ends after 300 s instead of waiting for SLURM.

### 2. MAST was slow, not (only) stalled
Live tests from the login node, 02:25 UTC (3-row searches 12–38 s; a 3-row product list 0.9 s):

| request | time |
|---|---|
| astroquery `get_unique_product_list`, 40 rows | 30.6 s (~0.8 s/row) |
| same, in chunks of 10 | 17.0 s, identical 576 filenames |
| 1006 plan 44112, 13,392 rows (Nov 11 11:00) | 1297 s (~0.1 s/row) |

At 0.3 s/row a 1000-row batch exceeds the 300 s read timeout, so retries of the whole list kept
failing on requests that were slow, not dead. (The earlier 48 min of silence on 44884 was a real stall.)

### 3. Helper redesigned (`roman_mast._product_list_retry`)
astroquery treats the list as one job, so one failed batch discarded everything fetched. Now:

```mermaid
flowchart TD
  R[N candidate rows] --> C[chunks of 200 rows]
  C --> F{request OK within 300 s?}
  F -- yes --> K[keep chunk, log every 1000 rows]
  F -- no --> W[retry same chunk: wait 20/40/80 s]
  W --> F
  W -- 4 failures --> H[split the chunk in two and fetch each]
  K --> V[vstack, drop duplicate filenames]
```

Tested live: identical filenames to astroquery; a forced timeout on the first chunk is retried and succeeds.
LocalMissions (`--l2-dir`) skips all of it. Both call sites use it (`list_data` and `verify_exposures`).

### 4. Cycle 45125 (chunked helper), first run to get through the check
Search 186 s, 6300 rows, 350 exposures. Progress: 1000 rows ~02:55, 2000 at 03:04, 3000 at ~03:15 (~10 min per 1000, no timeouts);
expected done ~03:50. Result (planned count, array ID) to be added below.

### Timeline of cycles
| cycle | start (UTC) | MAST search | outcome |
|---|---|---|---|
| 43410 | 11-10 00:12 | 104 s | last good (2 tasks) |
| 43453 – 44103 (9) | 11-10 03:47 – 11-11 10:04 | 12–20 min | empty-result crash |
| 44104, 44239 | 11-11 13:07, 16:11 | 20–23 min | killed at 1 h limit (product list) |
| 44724 | 11-11 19:40 | 211 s | hung 58 min, cancelled (wrong call patched) |
| catch-up 44744 | 11-11 20:26 | 3997 s | killed at 4 h limit (same hang) |
| 44884 | 11-12 01:23 | 123 s | hung 51 min, cancelled |
| 45090 | 11-12 02:17 | 252 s | ReadTimeout x2 (batch 500, 250); cancelled for chunking |
| 45125 | 11-12 02:39 | 186 s | running, 3000/6300 rows |

### Lessons
- A fix must cover every call site: `grep -n get_unique_product_list roman_*.py` found two; I patched one.
- Diagnose a hung job without ptrace: `srun --jobid=J --overlap` + `/proc/PID/{stat,wchan}` + `ss -tni` (`lastrcv`).
- Test a timeout against the real client with a spy on `HTTPAdapter.send`, not just a mock server.
- A fixed `--start-date` window grows; the reminder to switch back to `--days 2` fires 2026-11-12 12:17 UTC.
