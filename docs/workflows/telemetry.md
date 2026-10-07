# Workflow: telemetry trends and the RCS ice monitor

Pull engineering telemetry, plot it, mark commissioning activities on it, and
run the RCS photodiode trend. Real queries from 2026-10-01. Reference:
[telemetry.md](../reference/telemetry.md).

```bash
export MAST_API_TOKEN=$(cat ~/.mast_token)                   # the same token as for science data
export ROMAN_TELEM_GROUPS=/path/to/roman-mast-tools/tlm_groups.yaml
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

With a CAR summary extracted from the as-run CAST spreadsheet:

```bash
python extract_car_info.py RST_Commissioning_CAST_AS_RUN.xlsx car_summary.csv --year 2026
roman-telem temp_fps -s 2026-09-16 -e 2026-09-20 --car-csv car_summary.csv --plot-output fps_cars.png
```

Each CAR becomes a shaded band, coloured by APT program, with a numbered
call-out below the axis. (Not re-run for this page: no CAST file was at
hand.)

## 5. RCS photodiode stability over the ice monitor

```bash
roman-telem --ice-monitor --ice-cache-dir ~/ice_cache -o ice.csv --plot-output ice.png
```

```
[roman_telem_ice] 94 EDB queries, 0 from cache
RCS resets after pass(es): 11
Warm-up pass(es), not used as reference: 1
Missing passes: 12

Latest pass vs. reference, per step:
          mnemonic  step   ref_pass  ref_signal    pass_id   signal  change_pct
WFI_MCE_SRCS_PD1_V band1 0103902013     0.27593 0103903048  0.27546    -0.16763
WFI_MCE_SRCS_PD1_V band4 0103902013     0.28776 0103903047  0.29249      1.6422
WFI_MCE_SRCS_PD1_V band5 0103902013     0.28043 0103903047  0.28288     0.87581
WFI_MCE_SRCS_PD1_V  dark 0103902013     0.11208 0103903048  0.11205   -0.021804
...
Saved 646 step rows to ice.csv and 646 exposure rows to ice_exposures.csv
```

This took 37 s and covered 47 passes (2026-09-12 to 10-01). A second run
reads the cached passes.

`ice.png` has one panel per state:

- **Dark, bands 1–3 (624–1039 nm):** flat within ±0.2 %.
- **Band 4 (1270 nm):** a slow rise to ≈ +0.5 % by 09-23, then a step to
  ≈ +1.9 % and a slow relaxation to +1.65 %.
- **Band 5 (1481 nm):** the same shape at about half the size; band 6
  (1670 nm) smaller still.
- PD1 and PD2 agree.
- The RCS power cycle after pass 11 starts a new segment with its own
  reference. The warm-up pass 1 is drawn hollow.

For a paper figure use `--plot-output ice.pdf --ice-no-title`.
