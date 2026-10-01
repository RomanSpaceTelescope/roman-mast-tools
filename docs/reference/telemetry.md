# Telemetry: `roman-telem`, `roman_telem_plot`, CAR overlays, the ice monitor

`roman-telem` pulls Roman telemetry mnemonics from the MAST Engineering
Database (EDB), saves them, and plots trends. Groups of mnemonics are named
in a YAML file (`tlm_groups.yaml`). Two extras sit on top:

- shaded **CAR activity bands** on the plots;
- `--ice-monitor`, the RCS photodiode trend over the ice-monitor program.

Walk-through on real data: [workflows/telemetry.md](../workflows/telemetry.md).
The EDB needs the same `MAST_API_TOKEN` as the science data.

---

## `roman-telem`

```bash
# Two mnemonics for one day, saved and plotted (86 403 rows, 7 s)
roman-telem -m WFI_MCE_SRCS_PD1_V WFI_MCE_SRCS_PD2_V \
    -s 2026-09-29 -e 2026-09-30 -o pd.csv --plot-output pd.png

# Group names as positional arguments (looked up in ./tlm_groups.yaml or
# $ROMAN_TELEM_GROUPS); default time range is the last day
export ROMAN_TELEM_GROUPS=/path/to/roman-mast-tools/tlm_groups.yaml
roman-telem rcs_pd
roman-telem bank1_leds bank2_leds --days 7 --plot-output leds.png

# The groups in a YAML file
roman-telem --plot-groups tlm_groups.yaml --list-groups

# Some groups from a YAML file
roman-telem --plot-groups tlm_groups.yaml --select-groups temp_fps,temp_mpa_area \
    -s 2026-09-28 -e 2026-09-30 --plot-output fps.png

# Mnemonics from a text file (one per line, commas/whitespace, # comments)
roman-telem --mnemonics-file mnemonics.txt --days 2 -o data.parquet
```

`-m` takes the mnemonic names. There is no `--mnemonics` flag: argparse
expands `--mnemonics` to `--mnemonics-file` and the query goes wrong, so
always use `-m`.

### Options

| Option | What it means |
| --- | --- |
| `GROUP ...`, `--plot GROUP ...` | Group names from the default groups file; `--plot` also shows the plot |
| `-m NAME ...` | Mnemonics |
| `--mnemonics-file PATH` | Mnemonics from a text file |
| `--plot-groups FILE.yaml` | Groups file; `--select-groups g1,g2` picks some, `--list-groups` lists them |
| `-s/--start`, `-e/--end` | Time range (UTC, inclusive). Default: the last `--days` (1) |
| `-o/--output FILE` | Save as CSV, Parquet, HDF5 or pickle (from the extension, or `--output-format`) |
| `--no-combine` | One long-format file per mnemonic (`{stem}_{MNEMONIC}.csv`: `ObsTime`, `EUValue`, `mnemonic`) instead of one wide table |
| `--plot-output FILE`, `--show` | Save / show the plot (`.pdf`, `.svg` for vector) |
| `--plot-layout vertical\|horizontal\|grid`, `--plot-per-mnemonic` | Plot layout |
| `--gap-break-minutes N` | Don't join points across gaps longer than this (default 30, or `gap_break_minutes:` in the YAML) |
| `--car-csv PATH` | CAR bands (see below) |
| `--program-spans`, `--program-filter N`, `--program-gap-minutes`, `--program-spans-kinds`, `--mast-token` | Shade the time spans of Roman exposures (from the science MAST) instead of CARs. Without `--program-filter` this asks MAST for every exposure, which is slow. |
| `--server mast\|int`, `--api-token` | EDB host (`int` is the internal test server) and token |
| `--max-retries` (3), `--retry-delay` (1 s), `-q` | Robustness / quiet |

**Output tables.** The combined table is wide: an `ObsTime` column, then one
column per mnemonic. `roman_telem_plot` reads long-format files, so if you
want to re-plot later, save with `--no-combine`, or plot directly with
`--plot-output`. Parquet needs `pyarrow`; HDF5 needs `tables`.

### The groups file

```yaml
groups:
  rcs_pd:
    label: RCS photodiodes           # panel title
    y_label: Voltage (V)             # optional
    smoothing: 51                    # optional rolling median, samples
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
CSV has the `WFI_MCU_B_ANALOG_*` columns). `includes:` is expanded by the
CLI only; in Python, select the included groups themselves.

`tlm_groups.yaml` ships 35 groups:

- RCS photodiodes and LED banks;
- MCE/MCU-B temperature sensors (control, monitor, board, MPA area);
- WTSC heater temperatures.

`wfi_mce_srcs.yaml` is a second groups file with every RCS source-electronics
(SRCS) mnemonic: photodiode voltage, current, bias, gain and integration
settings, and the LED banks.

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

---

## `roman_telem_plot`: re-plot a saved file

Not installed as a command; run it as a module. It reads **CSV** in long
format (`ObsTime`, `EUValue`, `mnemonic`, as written by `--no-combine`); any
other extension is read as a pickle.

```bash
roman-telem -m WFI_MCE_SRCS_PD1_V -s 2026-09-29 -e 2026-09-30 -o pd.csv --no-combine
python -m roman_telem_plot pd_WFI_MCE_SRCS_PD1_V.csv --output pd1.png
python -m roman_telem_plot pd_WFI_MCE_SRCS_PD1_V.csv --plot-groups tlm_groups.yaml \
    --select-groups rcs_pd --suptitle "RCS photodiodes" --output rcs.png --dpi 200
```

Options: `--plot-groups`, `--select-groups`, `-m NAME ...` (space-separated),
`--layout`, `--suptitle`, `-o/--output` (without it the plot is shown),
`--dpi` (120), `--smoothing N`.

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
   `roman_telem.py` (works for an editable install). CARs are drawn only when
   plotting, and take precedence over `--program-spans`.

Band colours follow the order in which programs appear (one colour per APT
program). Labels read `CAR-173.5/1025: <activity name>`, truncated to 50
characters. Call-outs stack in tiers below the axis (at most 20). On a crowded
plot, shorten the time range.

In Python: `roman_telem_cars.load_car_spans('car_summary.csv',
start_window=pd.Timestamp(...), end_window=pd.Timestamp(...))`, then
`plot_telemetry(..., program_spans=spans)`.

---

## `roman-telem --ice-monitor`: RCS photodiode stability

Trends the RCS photodiodes (PD1, PD2) over the ice-monitor program (APT 1039).
A growing ice layer on the detector would show up as a slow change in the
LED signal the photodiodes see.

How it works:

1. **Passes.** It finds the program's exposures on MAST and groups them
   into passes, one per epoch (visit-ID digits 1–10). Each pass is a dark
   plus Bank-2 LED bands 1–6 (MAST's `led` column).
2. **Query.** It queries the EDB only inside each pass (8 threads,
   ±`--ice-pad-seconds`).
3. **Reduce.** For each illumination state it takes the median PD voltage
   during the exposures and subtracts the same pass's dark.
4. **Compare.** It reports the % change against the same state in a
   reference pass.

Known RCS power cycles split the trend into segments, and each segment has
its own reference. Warm-up passes are drawn hollow and never used as a
reference.

```bash
roman-telem --ice-monitor --ice-cache-dir ~/ice_cache -o ice.csv --plot-output ice.png
roman-telem --ice-monitor --ice-cache-dir ~/ice_cache --plot-output ice.pdf --ice-no-title
```

On 2026-10-01 this covered 47 passes (2026-09-12 to 10-01) with 94 EDB
queries in 37 s. It printed the latest pass against the reference for every
state, e.g. band 4 (1270 nm) +1.64 % (PD1) / +1.67 % (PD2), dark −0.02 %.
It wrote `ice.csv` (one row per pass × state × PD), `ice_exposures.csv`, and
`ice.png`: one panel per LED state with PD1 and PD2 overlaid, and the RCS
power cycle after pass 11 marked.

| Option | Default | What it means |
| --- | --- | --- |
| `--ice-program` | 1039 | Program to trend |
| `--ice-cache-dir DIR` | none | Cache each pass's EDB data (`{pass}_{mnemonic}.csv`); passes that ended less than 1 h ago are not cached |
| `--ice-reference-pass ID` | first non-warm-up pass per segment | Reference |
| `--ice-reset-after PASS ...` | 11 | Start a new segment after these passes (`none` = no splits) |
| `--ice-warmup-pass PASS ...` | 1 | Passes never used as a reference (`none`) |
| `--ice-no-dark-sub` | | Trend the raw LED voltages |
| `--ice-pad-seconds` | 60 | Padding around each pass |
| `--ice-ytick-step` | 0.1 % | Gridline spacing (0 = auto) |
| `--ice-no-title` | | No figure title (for a captioned figure) |

`-m` overrides the PD mnemonics; `-s/-e/--days` limit the passes (default:
all). `--output` always writes CSV, whatever the extension.
