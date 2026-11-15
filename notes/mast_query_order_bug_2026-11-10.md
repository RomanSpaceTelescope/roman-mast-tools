# MAST "invalid input" on 1006 cap-split queries (2026-11-10)

`roman-mosaic --program 1006 --group-by filter` crashed in `_query_criteria_paginated`:
the 5000-row cap split on pass, then segment, and the `pass=1, segment=1` sub-query
(and the WFI01 probe) came back `InvalidQueryError: ... invalid input`.

## Cause: MAST search is order-sensitive

Same filters, different condition order (astroquery sends `conditions` as an ordered list):

| order | result |
|---|---|
| program, product_type, detector, pass, segment | 392 rows |
| program, product_type, pass, segment, detector | ERR (deterministic, repeated) |
| program, product_type, segment, observation, pass | ERR |
| product_type, detector, program, pass, segment, observation, visit | OK (all prefixes OK) |

Not types (strings/lists fail the same way), not select_cols.

## Fix (roman_mast.py)

- `_ordered_search`: every query sends non-visit fields first, then program,
  execution_plan, pass, segment, observation, visit.
- `_query_criteria_paginated`: a failed query is retried 3x, then split per detector
  (WFI01..18) instead of crashing.
