# Workflow: telemetry trends and the RCS ice monitor

Pull engineering telemetry, plot it, mark commissioning activities on it, and
run the RCS photodiode trend. Real queries from 2026-10-01; the ice monitor
was re-run on 2026-10-07. Reference:
[telemetry.md](../reference/telemetry.md).

```bash
roman-mast --check-token      # the same token as for science data (roman-mast --save-token once)
export ROMAN_TELEM_GROUPS=/path/to/roman-mast-tools/config/tlm_groups.yaml
```

## 1. What groups exist?

```bash
roman-telem --plot-groups $ROMAN_TELEM_GROUPS --list-groups
```

```
rcs_pd               -  RCS photodiodes                                       (2 mnemonics)
bank1_leds           -  RCS LED Bank 1                                        (6 mnemonics)
...
temp_mpa_area        -  MPA Area Temperatures                                 (7 mnemonics)
temp_fps             -  FPS Thermal Overview (MCU-B Control Sensors + Board)  (5 mnemonics)  [alias → temp_mpa_ctrl, temp_scea_ctrl, temp_mcu_board]

Total: 35 groups
```

## 2. One day of the photodiodes

```bash
roman-telem -m WFI_MCE_SRCS_PD1_V WFI_MCE_SRCS_PD2_V \
    -s 2026-09-29 -e 2026-09-30 -o pd.csv --plot-output pd.png
```

This took 7 s and returned 86 403 rows (1 Hz):

```
ObsTime,WFI_MCE_SRCS_PD2_V,WFI_MCE_SRCS_PD1_V
2026-09-28 23:59:59.905,0.1164120435714721,0.1120510697364806
2026-09-29 00:00:00.905,0.116380751132965,0.1120519638061523
```

The plot is flat at the dark level (≈0.112 / 0.116 V) except for the RCS
LED sequence around 16:30 UTC, when both photodiodes jump up to 2.5 V.

## 3. A thermal overview by group name

```bash
roman-telem temp_fps -s 2026-09-28 -e 2026-09-30 -o temp_fps.csv --plot-output temp_fps.png
```

This took 7 s. `temp_fps` is made of three groups, so the plot has three
panels:

- MPA control sensor, ≈89.550 K, with mK steps;
- SCEA control sensor, ≈153.70 K;
- MCU-B board temperatures, 10–22 °C, with rolling-median smoothing.

The temperatures are **derived** mnemonics computed from raw ADC channels.
The raw `WFI_MCU_B_ANALOG_*` inputs are in the CSV too.

To re-plot later from a file, save in long format with `--no-combine`, then:

```bash
roman-telem -m WFI_MCE_SRCS_PD1_V -s 2026-09-29 -e 2026-09-30 -o pd.csv --no-combine
python -m roman_telem_plot pd_WFI_MCE_SRCS_PD1_V.csv --output pd1.png
```

## 4. Commissioning activities on the plot

With a CAR summary extracted from the as-run CAST spreadsheet (the
repository has one in `config/car_summary.csv`):

```bash
python src/extract_car_info.py RST_Commissioning_CAST_AS_RUN.xlsx car_summary.csv --year 2026
roman-telem temp_fps -s 2026-09-16 -e 2026-09-20 --car-csv car_summary.csv --plot-output fps_cars.png
```

Each CAR becomes a shaded band, coloured by APT program, with a numbered
call-out below the axis. (Not re-run for this page: no CAST file was at
hand.)

## 5. RCS photodiode stability over the ice monitor

The trend covers programs 1039 and 1063 by default (1063 cycled the LEDs
every 24 min from 2026-09-24 to 09-27, between 1039 passes 37 and 38).

```bash
roman-telem --ice-monitor --ice-cache-dir ~/ice_cache -o ice.csv --plot-output ice.png
```

Re-run on 2026-10-07 (cache from an earlier run, so only the newest pass was
queried; 50 s):

```
[roman_telem_ice] 59 pass(es), 412 exposure(s) in window          (program 1039)
[roman_telem_ice] 126 pass(es), 1890 exposure(s) in window        (program 1063)
[roman_telem_ice] 2 EDB queries, 368 from cache
RCS resets after program 1039 pass 11
Warm-up program 1039 pass 1, not used as reference
Repeated-state exposures left out: 1008
Missing program 1039 passes 12 and 58–70
Latest pass vs. reference, per step:
          mnemonic  step   ref_pass  ref_signal    pass_id   signal  change_pct
WFI_MCE_SRCS_PD1_V band1 0103902013     0.27593 0103903073  0.24747     -10.313
WFI_MCE_SRCS_PD1_V band4 0103902013     0.28776 0103903073  0.29066       1.006
WFI_MCE_SRCS_PD2_V band1 0103902013     0.24325 0103903073  0.23156     -4.8067
WFI_MCE_SRCS_PD2_V band4 0103902013     0.24109 0103903073  0.24583      1.9683
...
Saved 2588 step rows to ice.csv and 4604 exposure rows to ice_exposures.csv
```

`ice.png` has one panel per state (the dark and LED bands 1–6), PD1 and
PD2 overlaid:

- **Up to 2026-10-01:** dark and bands 1–3 (624–1039 nm) flat within
  ±0.2 %. Band 4 (1270 nm) rose slowly to ≈ +0.5 % by 09-23, stepped up
  during 1063's cycling and relaxed to ≈ +1.6 %; bands 5 and 6 did the same
  at about half and a quarter of that size. PD1 and PD2 agree, so the LEDs
  changed, not the photodiodes.
- **From 2026-10-06 (1039 passes 71–73, after a gap of passes 58–70):**
  every state jumps by several per cent, and **PD1 and PD2 now disagree**
  (dark +0.9 % vs −1.7 %, band 1 −10.3 % vs −4.8 %, band 6 −6.0 % vs
  +2.5 %). This looks like another RCS reset or a configuration change, but
  it is not in the list of known resets. Until that is confirmed, split it
  off as its own segment so the earlier changes stay readable:

```bash
roman-telem --ice-monitor --ice-cache-dir ~/ice_cache --ice-reset-after 11 57 \
    --plot-output ice_split.png
```

- The RCS power cycle after pass 11 starts a new segment with its own
  reference. The warm-up pass 1 is drawn hollow; 1063 passes are small
  markers.

On 2026-10-01, before 1063 was added, the same command covered 47 passes of
1039 in 37 s (94 EDB queries).

For a paper figure use `--plot-output ice.pdf --ice-no-title`.
