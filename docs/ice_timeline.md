# ice_timeline.py

`python ice_timeline.py [--offline] [thickness-261023.txt] [car_summary.csv] [out.html]` writes a self-contained
`ice_timeline.html` (plotly.js from CDN, open in a browser).

- Top: ice thickness per detector (same data/time zero as `ice_plot.py`); click legend to toggle.
- Bottom: all 441 events of `car_summary.csv` on the same, linked time axis. One lane per frequent CAR
  activity group (14), "other CAR", and "TEMP/OAR"; marker = start, bar = duration. Hover = id, name, detail.
- Radio buttons above the plot switch the top panel between thickness and its rate (central differences per day, one-sided at the ends).
- Side panel: hovering the thickness plot lists events within ±N h (box) of the cursor; off the plot it lists
  events in the visible range (zoom/pan). The text box filters by name/id/detail.
- Not browser-tested (no node/browser in the session) — check it opens and the linked zoom behaves.
- `--offline` inlines plotly.js (~4.5 MB; cached in ~/.cache/ice_timeline/) so the file works with no internet.
