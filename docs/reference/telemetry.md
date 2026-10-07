# Telemetry: `roman-telem`, `roman_telem_plot`, CAR overlays, the ice monitor

`roman-telem` pulls Roman telemetry mnemonics from the MAST Engineering
Database (EDB), saves them, and plots trends. Groups of mnemonics are named
in a YAML file (`tlm_groups.yaml`). Two extras sit on top:

- shaded **CAR activity bands** on the plots;
- `--ice-monitor`, the RCS photodiode trend over the ice-monitor programs
  (1039 and 1063).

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
