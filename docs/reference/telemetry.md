# Telemetry: `roman-telem`, `roman_telem_plot`, CAR overlays, the ice monitor, guiding NEA, pitch and roll

`roman-telem` pulls Roman telemetry mnemonics from the MAST Engineering
Database (EDB), saves them, and plots trends. Groups of mnemonics are named
in a YAML file (`tlm_groups.yaml`). Two extras sit on top:

- shaded **CAR activity bands** on the plots;
- `--ice-monitor`, the RCS photodiode trend over the ice-monitor programs
  (1039 and 1063).

The guiding noise-equivalent angle (FAC telemetry, in `roman-phot` and
`roman-nea`) is [near the end](#guiding-noise-equivalent-angle-nea-roman-phot-and-roman-nea),
followed by which pointing roman-phot's pitch and roll describe
([`roman-pitch-roll`](#pitch-and-roll-boresight-not-aperture-roman-pitch-roll)).

Walk-through on real data: [workflows/telemetry.md](../workflows/telemetry.md).
The EDB needs the same `MAST_API_TOKEN` as the science data
(`MAST_API_TOKEN_INT` for `--server int`).

---

## `roman-telem`

```bash
# Two mnemonics for one day, saved and plotted (86 403 rows, 7 s)
roman-telem -m WFI_MCE_SRCS_PD1_V WFI_MCE_SRCS_PD2_V \
    -s 2026-09-29 -e 2026-09-30 -o pd.csv --plot-output pd.png

# Group names as positional arguments (looked up in $ROMAN_TELEM_GROUPS, else
# ./tlm_groups.yaml); default time range is the last day; shows the plot
export ROMAN_TELEM_GROUPS=/path/to/roman-mast-tools/tlm_groups.yaml
roman-telem rcs_pd
roman-telem bank1_leds bank2_leds --days 7 --plot-output leds.png

# The groups in a YAML file (default file if --plot-groups is left out)
roman-telem --plot-groups tlm_groups.yaml --list-groups

# Some groups from a YAML file
roman-telem --plot-groups tlm_groups.yaml --select-groups temp_fps,temp_mpa_area \
    -s 2026-09-28 -e 2026-09-30 --plot-output fps.png

# One panel per mnemonic, shown on screen
roman-telem -m WFI_MCE_SRCS_PD1_V WFI_MCE_SRCS_PD2_V -s 2026-09-11 -e 2026-09-14 \
    --plot-per-mnemonic --show

# Mnemonics from a text file (one per line, commas/whitespace, # comments)
roman-telem --mnemonics-file mnemonics.txt --days 2 -o data.parquet
```

`-m` takes the mnemonic names. There is no `--mnemonics` flag: argparse
expands `--mnemonics` to `--mnemonics-file`, and the run stops with
`No such file or directory: 'WFI_...'`. Always use `-m`.

Mnemonics from `-m`, `--mnemonics-file` and `--plot-groups` can be combined;
the list is de-duplicated.

### Options

| Option | What it means |
| --- | --- |
| `GROUP ...`, `--plot GROUP ...` | Group names from the default groups file (`$ROMAN_TELEM_GROUPS`, else `./tlm_groups.yaml`). Also turns on `--show` |
| `-m NAME ...` | Mnemonics |
| `--mnemonics-file PATH` | Mnemonics from a text file |
| `--plot-groups FILE.yaml` | Groups file. `--select-groups g1,g2` picks some, `--list-groups` lists them; both use the default groups file when `--plot-groups` is not given |
| `-s/--start`, `-e/--end` | Time range (UTC, inclusive). Default: the last `--days` (1) up to now |
| `-o/--output FILE` | Save as CSV, Parquet, HDF5 or pickle (from the extension `.csv`, `.parquet`, `.h5`/`.hdf5`, `.pkl`/`.pickle`; anything else is CSV), or `--output-format` |
| `--no-combine` | One long-format file per mnemonic (`{stem}_{MNEMONIC}.csv`: `ObsTime`, `EUValue`, `mnemonic`) instead of one wide table |
| `--plot-output FILE`, `--show` | Save / show the plot (`.pdf`, `.svg` for vector) |
| `--plot-layout vertical\|horizontal\|grid` | How the group panels are arranged (default vertical) |
| `--plot-per-mnemonic` | One panel per mnemonic, ignoring the groups |
| `--gap-break-minutes N` | Don't join points across gaps longer than this (default 30, or `gap_break_minutes:` in the YAML; 0 = never break) |
| `--car-csv PATH` | CAR bands (see below) |
| `--program-spans`, `--program-filter N`, `--program-gap-minutes` (30), `--program-spans-kinds` (`all`), `--mast-token` | Shade the time spans of Roman exposures (from the science MAST) instead of CARs. Without `--program-filter` this asks MAST for every exposure, which is slow |
| `--server mast\|int`, `--api-token` | EDB host (`int` is the internal test server) and token |
| `--max-retries` (3), `--retry-delay` (1 s, growing linearly), `-q/--quiet` | Robustness / quiet |
| `--ice-*` | The ice monitor, [below](#roman-telem---ice-monitor-rcs-photodiode-stability) |

Without `-o`, the table is printed to the terminal.

**Output tables.** The combined table is wide: an `ObsTime` column, then one
column per mnemonic. When the groups file gives a mnemonic a legend label,
the column is named `MNEMONIC - label`. `roman_telem_plot` reads long-format
files, so if you want to re-plot later, save with `--no-combine`, or plot
directly with `--plot-output`. Parquet needs `pyarrow`; HDF5 needs `tables`.

**Plots.** One panel per group (or per mnemonic). The time axis reads
`259 | 09-16 12` (day of year | month-day hour), tilted 45°.

### The groups file

```yaml
groups:
  rcs_pd:
    label: RCS photodiodes           # panel title
    y_label: Voltage (V)             # optional
    smoothing: 51                    # optional centred rolling mean, samples
    mnemonics:                       # a list, or {MNEMONIC: legend label}
      - WFI_MCE_SRCS_PD1_V
      - WFI_MCE_SRCS_PD2_V

  temp_fps:                          # a group made of other groups
    label: FPS Thermal Overview
    includes: [temp_mpa_ctrl, temp_scea_ctrl, temp_mcu_board]

splines:                             # lookup tables, e.g. thermistor ohm -> K
  MPA_CSENS_FPSSEN_SN132459:
    knots: [[192.260, 330.048], [196.178, 326.036], ...]

derived:                             # mnemonics computed from raw ones
  WFI_MCU_B_BOARD_T:
    units: deg C
    inputs: {A25: WFI_MCU_B_ANALOG_25}
    formula: "... A25 ..."
```

Derived mnemonics are computed after the query from their raw inputs. The
raw inputs are queried too and appear in the saved table (the `temp_fps`
CSV has the `WFI_MCU_B_ANALOG_*` columns). `includes:` is expanded for the
query and, on the command line, for the plot too. In Python, pass the
included groups themselves to `plot_telemetry`.

`tlm_groups.yaml` ships 35 groups:

- RCS photodiodes and LED banks (`rcs_pd`, `bank1_leds`, `bank2_leds`);
- temperatures by area (`temp_acm`, `temp_ob`, `temp_aperture`, ...) and
  of the matching WTSC heater zones (`temp_*_wtsc`);
- MCE/MCU-B temperature sensors (control, monitor, board, MPA area) and the
  alias `temp_fps` that combines them.

`wfi_mce_srcs.yaml` is a second groups file with every RCS source-electronics
(SRCS) mnemonic: photodiode voltage, current, bias, gain and integration
settings, and the LED banks (9 groups). `telemfiles/ACS_Attitude.txt` is a
list of attitude-control mnemonics for `--mnemonics-file`.

### Python

```python
import os
import pandas as pd
from roman_telem import MASTEngDBQuery, query_telemetry
from roman_telem_plot import plot_telemetry

# One mnemonic, long format: ObsTime, EUValue, mnemonic
q = MASTEngDBQuery(api_token=os.environ['MAST_API_TOKEN'])
pd1 = q.query_mnemonic('WFI_MCE_SRCS_PD1_V',
                       start_time='2026-09-29T16:00', end_time='2026-09-29T17:00')

# Groups from the YAML, as a wide table indexed by ObsTime...
wide = query_telemetry(groups_config='tlm_groups.yaml', selected_groups=['rcs_pd'],
                       start_time='2026-09-29T16:00', end_time='2026-09-29T17:00')

# ...or as {mnemonic: long DataFrame}, which is what the plotter wants
per = query_telemetry(groups_config='tlm_groups.yaml',
                      selected_groups=['rcs_pd', 'bank2_leds'],
                      start_time='2026-09-29T16:00', end_time='2026-09-29T17:00',
                      combine=False)
df = pd.concat(per.values(), ignore_index=True)
plot_telemetry(df, groups_config='tlm_groups.yaml',
               selected_groups=['rcs_pd', 'bank2_leds'],
               output='rcs.png', show=False)
```

`q.query_multiple_mnemonics([...], start, end, combine=True)` returns the
wide table for a list of mnemonics.

---

## `roman_telem_plot`: re-plot a saved file

There is no `roman-telem-plot` command (it is not in `pyproject.toml`); run
it as a module. It reads **CSV** in long format (`ObsTime`, `EUValue`,
`mnemonic`, as written by `--no-combine`). Any other extension is read as a
pickle, so Parquet and HDF5 files don't load, although `--help` lists them.

```bash
roman-telem -m WFI_MCE_SRCS_PD1_V -s 2026-09-29 -e 2026-09-30 -o pd.csv --no-combine
python -m roman_telem_plot pd_WFI_MCE_SRCS_PD1_V.csv --output pd1.png
python -m roman_telem_plot pd_WFI_MCE_SRCS_PD1_V.csv --plot-groups tlm_groups.yaml \
    --select-groups rcs_pd --suptitle "RCS photodiodes" --output rcs.png --dpi 200
```

| Option | What it means |
| --- | --- |
| `INPUT` | Long-format CSV (or pickle) |
| `--plot-groups FILE.yaml`, `--select-groups g1,g2` | One panel per group |
| `-m/--mnemonics NAME ...` | Only these mnemonics, on one panel (space-separated; ignored with `--plot-groups`) |
| `--layout vertical\|horizontal\|grid` | Panel arrangement (default vertical) |
| `--suptitle TEXT` | Figure title |
| `-o/--output FILE` | Save the plot; without it the plot is shown |
| `--dpi N` | Resolution (default 120) |
| `--smoothing N` | Rolling-mean window in samples for every group (1 = none), overriding the YAML |

---

## CAR activity bands

Telemetry plots can show **CAR** (Commissioning Activity Report) activities
as shaded bands with numbered call-outs, to connect a temperature step or
photodiode jump with what the observatory was doing.

1. Get the as-run commissioning spreadsheet (CAST) `.xlsx` from the ops team.
2. Extract the CARs (needs `openpyxl`):

   ```bash
   python extract_car_info.py RST_Commissioning_CAST_AS_RUN.xlsx car_summary.csv --year 2026
   ```

   This writes `CAR_Number, CAR_Name, APT_Program, Start_Time_UTC,
   Duration`. Start times come from the day of year and the as-run time.
   CARs that are crossed out (strikethrough) or whose name contains
   "analysis" are skipped. Without the output argument it writes
   `<input stem>_CAR_Summary.csv` in the current folder.
3. Plot with the bands:

   ```bash
   roman-telem temp_fps -s 2026-09-16 -e 2026-09-20 \
       --car-csv car_summary.csv --plot-output fps_cars.png
   ```

   Without `--car-csv`, `roman-telem` looks for `car_summary.csv` next to
   `roman_telem.py` (works for an editable install; the file is not in the
   repository). CARs are drawn only when plotting, and take precedence over
   `--program-spans`.

Reading the plot:

- Band colours follow the order in which programs appear (one colour per
  APT program; CARs without a program are gray).
- Labels read `CAR-173.5/1025: <activity name>`: the CAR number from the
  CAST, the APT program that ran it, and the activity name, truncated to 50
  characters.
- Call-outs stack in tiers below the axis (at most 20). On a crowded plot,
  shorten the time range.

In Python:

```python
import pandas as pd
from roman_telem_cars import load_car_spans
from roman_telem_plot import plot_telemetry

spans = load_car_spans('car_summary.csv',
                       start_window=pd.Timestamp('2026-09-16'),
                       end_window=pd.Timestamp('2026-09-20'))
plot_telemetry(df, groups_config='tlm_groups.yaml', selected_groups=['temp_mpa_ctrl'],
               program_spans=spans, output='fps_cars.png', show=False)
```

Times in the CSV are UTC; rows without a start time (planned, not yet run)
are skipped.

### Troubleshooting

| Problem | What to do |
| --- | --- |
| No CAR bands | Check that the CSV exists (`--car-csv`, or `car_summary.csv` next to `roman_telem.py`) and that its times overlap `-s/-e`. CARs only appear with `--plot-output` or `--show` |
| Labels crowded or missing | Shorten the time range or plot fewer panels; at most 20 tiers of call-outs are drawn |
| Bands at the wrong time | The CSV times are UTC from the CAST day of year and as-run time; check `--year` in `extract_car_info.py` |
| `--program-spans` very slow | Add `--program-filter N`; it is ignored anyway when a CAR file is found |

---

## `roman-telem --ice-monitor`: RCS photodiode stability

Trends the RCS photodiodes (PD1, PD2) over the ice-monitor programs. A
growing ice layer on the detector would show up as a slow change in the LED
signal the photodiodes see.

- **1039** is the ice monitor itself: a pass every few hours to days since
  2026-09-12.
- **1063** ran the same LED sequence every 24 min from 2026-09-24 to 09-27,
  between 1039 passes 37 and 38.

Both are used by default and merged into one time series.

How it works:

1. **Passes.** It finds the programs' exposures on MAST and groups them
   into passes, one per epoch (visit-ID digits 1–10: program, plan, pass).
   Each pass is a dark plus Bank-2 LED bands 1–6 (MAST's `led` column).
   1063 adds 4 more darks and 4 more band-3 exposures at the end of each
   pass; only the first exposure of each state is trended, so a 1063 point
   means the same as a 1039 point.
2. **Query.** It queries the EDB only inside each pass (±`--ice-pad-seconds`,
   4 threads).
3. **Reduce.** For each illumination state it takes the median PD voltage
   during the exposure and subtracts the same pass's dark.
4. **Compare.** It reports the % change against the same state in a
   reference pass.

Known RCS power cycles split the trend into segments, and each segment has
its own reference. Warm-up passes are drawn hollow and never used as a
reference.

```bash
# 1039 + 1063 (default), cached per pass, table and plot
roman-telem --ice-monitor --ice-cache-dir ~/.cache/roman_ice \
    --output ice_pd.csv --plot-output ice_pd.png

# Same, with the 2026-10-06 jump split off as a segment, so smaller changes show
roman-telem --ice-monitor --ice-cache-dir ~/.cache/roman_ice \
    --ice-reset-after 11 57 --plot-output ice_pd_zoom.png

# 1039 alone; vector figure without a title
roman-telem --ice-monitor --ice-program 1039 --ice-cache-dir ~/.cache/roman_ice \
    --plot-output ice_pd_1039.pdf --ice-no-title
```

| Option | Default | What it means |
| --- | --- | --- |
| `--ice-program N ...` | 1039 1063 | Programs to trend, merged in time order. Programs after the first are drawn with small markers |
| `--ice-cache-dir DIR` | none | Cache each pass's EDB data (`{pass_id}_{mnemonic}.csv`); passes that ended less than 1 h ago are not cached |
| `--ice-reference-pass ID` | first non-warm-up pass per segment | Reference pass |
| `--ice-reset-after PASS ...` | 11 (1039) | Start a new segment after these passes (`none` = no splits) |
| `--ice-warmup-pass PASS ...` | 1 (1039) | Passes never used as a reference (`none`) |
| `--ice-include-repeats` | off | Also average 1063's extra darks and band-3 exposures into their state |
| `--ice-no-dark-sub` | | Trend the raw LED voltages |
| `--ice-pad-seconds` | 60 | Padding around each pass |
| `--ice-ytick-step` | 0.1 % | Gridline spacing (0 = auto) |
| `--ice-no-title` | | No figure title (for a captioned figure) |

Pass names: a bare number (`11`) is a pass of the **first** program in
`--ice-program`. Other programs need the full 10-digit pass ID (the
`pass_id` column of the output), because 1063 reuses pass numbers across its
two plans.

`-m` overrides the PD mnemonics. `-s/-e/--days` limit the passes (default:
all of them).

### Outputs

- `--output ice_pd.csv`: one row per pass × state × PD (`program`,
  `pass_id`, `step`, `segment`, `warmup`, `signal`, `ref_pass`,
  `ref_signal`, `change_pct`, `change_pct_sem`, ...). Always CSV, whatever
  the extension; a missing folder is created.
- `ice_pd_exposures.csv` next to it: one row per exposure × PD, with
  `repeat = True` for the exposures left out of the trend.
- `--plot-output`: one panel per LED state (dark, bands 1–6 labelled with
  wavelength and matching filter), PD1 and PD2 overlaid, resets marked.
  Journal width; `.pdf`/`.svg` for vector.
- On the terminal: resets, warm-up and missing passes, and the latest pass
  against its reference for every state and PD.

### On real data

- 2026-10-01, 1039 only: 47 passes (2026-09-12 to 10-01), 94 EDB queries in
  37 s. Band 4 (1270 nm) +1.64 % (PD1) / +1.67 % (PD2) against the
  reference, dark −0.02 %.
- 2026-10-07, 1039 + 1063: 58 + 126 passes, 368 EDB queries without a
  cache. Adding 1063 changes no 1039 number. The red LEDs (bands 4–6) rose
  during 1063's 24-min cycling (band 4 +1.45 %, band 5 +0.67 %, band 6
  +0.32 %) and then relaxed slowly; PD1 and PD2 track each other, so the
  LED output changed, not a photodiode. Bands 1–3 and the dark moved by
  < 0.05 %. Pass-to-pass scatter within 1063 is 0.002–0.01 %.

### Things to know

- 1039 passes 71–72 (2026-10-06, after missing passes 58–70) jump by up to
  −10 % (PD1 band 1) and the dark moves by about 1 %. That looks like
  another RCS reset, but it is not in the known resets. It sets the y range
  of the default plot; `--ice-reset-after 11 57` splits it off.
- A reset or warm-up pass given as a bare number that is outside the
  `-s/-e` window stops the run with "not found" instead of being ignored.
- The first run without a cache makes one short EDB query per pass and PD
  (368 on 2026-10-07). Use `--ice-cache-dir` so later runs only fetch new
  passes. A cached pass is keyed by pass ID and mnemonic only; delete the
  cache after changing `--ice-pad-seconds`.

---

## Guiding noise-equivalent angle (NEA): `roman-phot` and `roman-nea`

The NEA of an exposure is the standard deviation of the WFI fine attitude
control errors over the exposure, from start to end time:

| Mnemonic | Axis | What it means |
| --- | --- | --- |
| `WFIF_FAC_EPSILON` | ε (epsilon) | tilt: image motion across the focal plane |
| `WFIF_FAC_DELTA` | δ (delta) | tilt: image motion along the other axis |
| `WFIF_FAC_ZETA` | ζ (zeta) | roll about the boresight (about 10× larger than ε and δ) |

The EDB stores them in radians; the tools give milliarcseconds. The query
goes through `roman_telem.MASTEngDBQuery` with the same `MAST_API_TOKEN`.

### In `roman-phot`

On by default for MAST and `--l2-dir` exposures (not for stacks, mosaic
tiles or URI files); `--no-nea` turns it off. Without a token or pandas it
prints a warning and carries on. It costs three EDB queries per exposure
(about 1 s).

- `{exp}_summary.csv`: `nea_epsilon_mas`, `nea_delta_mas`, `nea_zeta_mas`,
  `nea_n_samples`, the same value on every SCA row.
- `{exp}_metadata.csv`: the same four columns, plus `exp_end`.
- The pitch/roll line of the focal-plane mosaic titles (image, stamp,
  source, background and sky-model mosaics) ends with
  `NEA ε/δ/ζ: 20.7 / 40.7 / 412 mas`.
- `{exp}_nea.csv`: the samples (`time` UTC, `t_s` since the exposure
  start, `epsilon_mas`, `delta_mas`, `zeta_mas`).
- `{exp}_nea.png`: ε and δ against time in one panel, ζ in another, each
  labelled with its NEA and mean.

### Older outputs: `roman-nea fill`

```bash
# Every exposure under an output root that has no NEA yet
roman-nea fill $ROMAN_PHOT_OUTPUT_ROOT
# One program, more threads; --overwrite recomputes the ones that have it
roman-nea fill $ROMAN_PHOT_OUTPUT_ROOT/01043 --workers 8
```

It adds the columns to `summary.csv` and `metadata.csv` (the other cells
stay byte-identical) and writes `{exp}_nea.csv` and `{exp}_nea.png`. Older
metadata has no end time, so the start and end times come from one MAST
query per program (WFI01 rows, one per exposure). That query also fills a
missing `pa_v3_deg`. `--no-mast` uses only the metadata (`exp_start` +
`exp_end`). The mosaic titles are not redrawn.

### NEA vs pitch and roll: `roman-nea map`

```bash
roman-nea map $ROMAN_PHOT_OUTPUT_ROOT                # -> ROOT/analysis/nea/
roman-nea map $ROMAN_PHOT_OUTPUT_ROOT --bin-deg 4 --stat max
```

It draws three heat maps (ε, δ, ζ) of the median NEA in each pitch × roll
cell (2° by default), with the number of exposures in each cell. The
colour scale is logarithmic over the 2nd–98th percentile of the exposures.
The field of regard (|pitch| ≤ 36°, |roll| ≤ 15°) is dashed. Pitch and roll
come from `pitch_deg` / `roll_deg` in the metadata. Where those are empty
they are computed with `roman_opup_tools` (as in `roman-sky`), from the
metadata's V1 + `pa_v3_deg`. Without opup those exposures are left out.
Outputs: `nea_pitch_roll_{stat}.png`, `nea_pitch_roll_{stat}.csv` (one row
per axis and cell) and `nea_exposures.csv` (with each exposure's `element`
and `period`, see below).

#### Maps per category: `--split`

Next to the total map, `map` also draws one map per category of exposure
(issue #190):

```bash
# Default: by element, by date, and both crossed
roman-nea map $ROMAN_PHOT_OUTPUT_ROOT
# Also one map per filter and per program
roman-nea map $ROMAN_PHOT_OUTPUT_ROOT --split element,date,element+date,filter,program
# Three date periods instead of two
roman-nea map $ROMAN_PHOT_OUTPUT_ROOT --split date --split-date 2026-09-20,2026-10-01
# Total map only
roman-nea map $ROMAN_PHOT_OUTPUT_ROOT --split none
```

| split | what it means |
|---|---|
| `element` | imaging (F062 … F213), grism, prism (from the filter in the exposure label) |
| `date` | before / from each `--split-date` (UTC; default 2026-10-01, when filter guiding became available). An exposure starting exactly on a date goes to the later period. No start time → `no_date` |
| `filter` | one map per filter, grism and prism included |
| `program` | one map per program |
| `A+B` | the two crossed, e.g. `element+date` = imaging before 2026-10-01, imaging from 2026-10-01, grism before, … |

Default: `element,date,element+date`. Each category map uses the total
map's pitch × roll grid and colour scale, so the maps compare cell by cell
(the subtitle says "colour scale of all exposures"). A category with no
exposure that has both the NEA and pitch/roll gets no map (logged).

Extra outputs:

- `by_<split>/nea_pitch_roll_{stat}_<category>.png`, e.g.
  `by_element_date/nea_pitch_roll_median_prism_from_2026-10-01.png`.
- `by_<split>/nea_pitch_roll_{stat}.csv`: the cells of all that split's
  maps, with a leading `category` column.
- `nea_categories.csv`: one row per split and category (+ `all`):
  exposures, how many have the NEA, how many also have pitch/roll, and the
  median, 10th and 90th percentile and maximum NEA per axis. The gap
  between `n_exposures` and `n_nea` is the exposures without fine-guidance
  telemetry.
- `nea_categories.png`: cumulative distributions of the NEA per category
  (one row per split, one column per axis, log scale; dashed grey = all
  exposures). It uses every exposure with an NEA, with or without
  pitch/roll.

On 928 exposures over 17 programs (2026-10-26; the 656 of the previous
section plus every grism/prism WFI01 exposure on MAST since 2026-09-20),
565 with the NEA:

| category | exposures (with NEA) | median NEA ε / δ / ζ (mas) | 90th percentile ε / δ / ζ (mas) |
|---|---|---|---|
| imaging, before 2026-10-01 | 285 (170) | 11.5 / 13.6 / 246 | 27 / 39 / 1490 |
| imaging, from 2026-10-01 | 347 (304) | 10.8 / 10.4 / 134 | 16 / 17 / 354 |
| grism, from 2026-10-01 | 100 (9) | 34.9 / 49.8 / 3870 | 43 / 117 / 8530 |
| prism, from 2026-10-01 | 137 (82) | 22.4 / 36.6 / 775 | 31 / 58 / 1450 |

- Imaging from 2026-10-01 is ~25 % better in δ and ~45 % in ζ at the
  median, and the bad tail is gone (no exposure above 51 mas in ε).
- Grism and prism guide 2–5× worse than imaging (from 2026-10-01) in ε and δ, and
  6–30× in ζ.
- No grism or prism exposure before 2026-10-01 has FAC telemetry, and only
  9 of 100 grism exposures after it do (1022 on 10-04/05 and 1088 on 10-17
  have none; imaging on 10-04 has none either). So the grism numbers come
  from 1022 and 1033 on 10-22/23 alone.

### On real data (2026-10-26)

- 1043 EP3 pass 2, visit 1, exposure 1 (F062, 70 s): 352 samples at 5 Hz.
  NEA ε/δ/ζ = 20.7 / 40.7 / 412 mas, the same as the issue's pandas recipe.
  The exposure starts 12 s after guide-star acquisition ends, and δ is
  still settling (−125 mas swing) for the first 20 s. The next three
  exposures of that visit read 9–15 mas in ε and δ.
- 656 exposures over 11 programs (up to 60 random exposures each, darks
  excluded): `fill` took about 2.5 min with 8 threads (2 min of EDB
  queries). 477 have an NEA, with median ε 11.1, δ 11.7 and ζ 162 mas
  (90th percentile 20 / 26 / 530 mas). The worst are 1031 on 2026-09-23
  and 2026-09-27, with ε up to 3600 mas and ζ up to 6×10⁵ mas.
- 179 have no FAC samples in the exposure window, so their NEA is NaN:
  everything before about 2026-09-20 (1020, 1022, 1028, 1047, 1054 early,
  1043 EP1–EP2) and part of 1031. In one 1031 case the guiding samples stop
  13 s before the exposure starts.

### Things to know

- The EDB returns the last sample before the window and the first sample
  after it. Both are trimmed off.
- An NEA of exactly 0 means every FAC sample in the window was 0 (one 1028
  exposure on 2026-09-20, 230 samples). NaN means there were no samples:
  no fine guiding.
- MAST exposure times and EDB `ObsTime` are both UTC: the acquisition
  transients end just before each visit's first exposure.
- The NEA is a plain standard deviation, as in the recipe. Settling at the
  start of an exposure, steps between exposures and ζ's single-sample
  spikes (up to +1300 mas at 2000 mas mean) all count. The samples are in
  `{exp}_nea.csv` if a robust or detrended figure is wanted.

---

## Pitch and roll: boresight, not aperture (`roman-pitch-roll`)

`roman-phot` writes `pitch_deg` and `roll_deg` to each exposure's
`{exp}_metadata.csv` (issue #209 asked whether they belong to the boresight
or to the WFI aperture). They are the **boresight (V1)** values:

- `roman-phot` takes MAST's `ra_v1`, `dec_v1` and `pa_v3` for the exposure
  and passes them to `roman_opup_tools` (`roman_mast.compute_pitch_roll`):
  pitch = angle between V1 and the Sun (seen from Roman, JPL Horizons)
  − 90°; roll = the PA_V3 that puts +V3 towards the Sun, minus the actual
  PA_V3.
- MAST's V1 is the L2 file's `meta.pointing.ra_v1/dec_v1`, and that is the V1
  axis of the file's own WCS (V2 = V3 = 0 through the gwcs) to within 6″.
- The WFI_CEN aperture is 0.55° from V1 (SIAF V2 = 1686.5″, V3 = −1014.7″).
  Pitch and roll there differ from the boresight values by +0.16 to +0.39° in
  pitch and −0.34 to +0.28° in roll (59 exposures, 13 programs). Pitch and
  roll at an SCA's own reference point (MAST's per-SCA `ra`/`dec`) are up to
  0.56° off.

Checked on 63 exposures from 13 programs, 2026-09-15 to 10-25 (WFI01 L2
headers):

| Compared | Largest difference |
|---|---|
| MAST `ra_v1/dec_v1` vs the L2 `meta.pointing` | 0.003″ |
| `meta.pointing` V1 vs the WCS's V1 | 6.3″ (early 1020/1028/1047/1054); median 0.13″ |
| Pitch from `meta.pointing` vs from the WCS's V1 | 0.0009° |
| Roll from `meta.pointing` vs from the WCS | 0.074° (1043's first exposure on 2026-09-20, whose WCS roll is off; PA_V3 agrees with the attitude quaternion to 0.002°); otherwise ≤ 0.015° |
| `roman-pitch-roll` vs `roman_opup_tools` (same V1, PA_V3, start) | 0.0008° |

The attitude quaternion's V1 is 16–21″ from `ra_v1/dec_v1`: velocity
aberration (30 km/s ≈ 20″), the quaternion being the apparent pointing.

### Check or fill older outputs: `roman-pitch-roll`

```bash
# Check every exposure under an output root -> ROOT/analysis/pitch_roll/
roman-pitch-roll $ROMAN_PHOT_OUTPUT_ROOT
# Write boresight pitch/roll into metadata that has none (opup was not installed)
roman-pitch-roll $ROMAN_PHOT_OUTPUT_ROOT --fill
# Also replace values that are not the boresight ones
roman-pitch-roll $ROMAN_PHOT_OUTPUT_ROOT --fix
```

It recomputes pitch and roll from the metadata's own columns (`ra_deg`,
`dec_deg` = V1, `pa_v3_deg`, `exp_start`), without `roman_opup_tools`: the
Sun seen from Roman comes from JPL Horizons (`@roman`, one hourly table per
stretch of dates, interpolated; opup asks once per exposure), and the WFI_CEN
position from V1, PA_V3 and the SIAF offset. No MAST. Each exposure gets a
verdict:

| Verdict | What it means |
|---|---|
| `boresight` | Stored pitch and roll match the boresight values (within `--tol`, 0.01°) |
| `aperture` | They match the WFI_CEN values instead |
| `differs` | Neither |
| `missing` | No pitch/roll stored (roman-phot ran without `roman_opup_tools`) |
| `no_pa_v3` | No PA_V3 in the metadata: pitch checked, roll not |
| `no_pointing` / `placeholder` | No V1 or start time / MAST's placeholder pointing (V1 RA = Dec = 1) |

| Option | What it does |
|---|---|
| `--fill` | Write the boresight values where none are stored |
| `--fix` | `--fill`, and replace `aperture` / `differs` values |
| `--tol DEG` | Agreement tolerance (default 0.01°) |
| `--programs LIST` | Only these programs under a root |
| `--out-dir DIR` | Where `pitch_roll_check.csv` goes (default `<first PATH>/analysis/pitch_roll`) |

Only `pitch_deg` and `roll_deg` change; the other cells stay byte-identical.
`roman-background`'s cache sees the new mtime and re-reads those exposures.
`pitch_roll_check.csv` has one row per exposure: stored, boresight and
WFI_CEN values, the differences, the Sun angle, the verdict and what was
written. The exit status is 3 when some exposures hold `aperture` or `differs`
values and `--fix` was not given.

On a 61-exposure test root with planted values (40 opup boresight, 10
WFI_CEN, 9 empty, one without PA_V3, one placeholder) every verdict came out
right; on 52 real 1043 EP3 roman-phot outputs made without opup, `--fill`
matched opup to 0.0008° (pitch 13.1–14.8°, roll 1.6–6.5°). Both runs took a
few seconds.

### Things to know

- There is no pitch/roll in `{exp}_summary.csv`: it lives in
  `{exp}_metadata.csv`. `aggregate_summaries.py`, `roman-background`,
  `roman-sky` and `roman-nea map` read it from there.
- Horizons is needed (network). The L2 file's `meta.ephemeris` (Roman's
  barycentric position, EME2000) gives the same Sun direction to within 14″
  (pitch to 0.002°, roll to 0.004°) and could replace it offline; not used
  yet. Astropy's geocentric Sun is 0.13–0.30° off (Roman's orbit around L2).
- opup sends the UTC start to Horizons, which reads vector-table times as
  TDB: 69 s, about 3″ of Sun motion. That is the 0.0008° above.
- `ra_deg`/`dec_deg` (and the ecliptic/galactic coordinates) in the metadata
  are also V1, about 0.55° from the WFI centre.
