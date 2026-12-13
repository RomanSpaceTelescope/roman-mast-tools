# Workflow: telemetry trends and the RCS ice monitor

Pull engineering telemetry, plot it, mark commissioning activities on it, and
run the RCS photodiode trend. Real queries from 2026-10-01; the ice monitor
was re-run on 2026-10-07. Reference:
[telemetry.md](../reference/telemetry.md).

```bash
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

## 6. More examples on one real exposure

All of these were run on 2026-12-13 **without a MAST token**: the
Engineering DB telemetry is public. They use the first exposure of program
1059 (Carina; visit 0105901001001001001, exposure 1, F062, 2026-10-23
06:07:41.1 → 06:11:54.1 UTC). Each query took 4–5 s unless noted.

### 6a. Where was the telescope pointing? The attitude quaternion

`config/ACS_Attitude.txt` lists the attitude control mnemonics: the
ECI → body quaternion `SCF_AC_SDR_QBJ_1..4` (x, y, z, w) and the control mode.

```bash
roman-telem --mnemonics-file config/ACS_Attitude.txt \
    -s 2026-10-23T06:07:41 -e 2026-10-23T06:11:55 -o acs.csv
```

1018 rows at 4 Hz, all in mode `IH` (inertial hold; an exposure that starts
right after a slew shows `SETTLE` for its first few seconds). Turn the quaternion into the V1 boresight and
V3 position angle with `roman_attitude`:

```python
import pandas as pd, numpy as np, roman_attitude as A
df = pd.read_csv('acs.csv')
ih = df[df.SCF_AC_SDR_MODE == 'IH']
ra, dec, pa = A.quat_to_radec_pa_array(ih.SCF_AC_SDR_QBJ_1, ih.SCF_AC_SDR_QBJ_2,
                                       ih.SCF_AC_SDR_QBJ_3, ih.SCF_AC_SDR_QBJ_4)
print(np.median(ra), np.median(dec), np.median(pa))
```

```
159.18792 -57.59591 50.25422       telemetry
159.19397 -57.60064 50.24909       MAST ra_v1, dec_v1, pa_v3 (roman-mast --visit-id ...)
```

The two agree to 21″ on the sky and 0.005° in PA, and the quaternion
moves by 0.01″ rms during the exposure. `tests/test_real_mast.py` checks
this.

### 6b. Pitch, roll and yaw of that pointing

```python
A.pitch_roll_yaw(159.19397, -57.60064, 50.24909, '2026-10-23T06:07:41.099')
# (-31.023, 7.969, 173.071)       pitch, off-normal roll, yaw in degrees
```

`roman-mast --visit-id 0105901001001001001 --pitch-roll --csv p.csv` gives
the same numbers per exposure (`pitch`, `roll`, `yaw` columns), and roman-phot
writes `pitch_deg`, `roll_deg`, `yaw_deg` to each exposure's metadata CSV.
The Sun comes from JPL Horizons as seen from Roman; offline, astropy's
geocentric Sun is used (within 0.5° of it; see
[attitude.md](../reference/attitude.md)).

### 6c. Guiding: the fine attitude control errors

```bash
roman-telem -m WFIF_FAC_EPSILON WFIF_FAC_DELTA WFIF_FAC_ZETA \
    -s 2026-10-23T06:07:41 -e 2026-10-23T06:11:55 \
    -o fac.csv --plot-output fac.png --plot-per-mnemonic
```

1287 rows at 5 Hz, in radians. Their standard deviations over the exposure
are the guiding noise-equivalent angle (NEA), which roman-phot puts in every
exposure's metadata. In Python:

```python
import roman_nea
stats, samples = roman_nea.exposure_nea('2026-10-23T06:07:41.099', '2026-10-23T06:11:54.096')
# nea_epsilon_mas 12.0, nea_delta_mas 6.4, nea_zeta_mas 366.5 (1280 samples)
```

Epsilon and delta move the image across the focal plane; zeta is the roll
about the boresight and is always much larger.

### 6d. Detector temperatures, with the program shaded

```bash
roman-telem --plot-groups config/tlm_groups.yaml --select-groups temp_mpa_ctrl,temp_scea_ctrl \
    -s 2026-10-23T06:00 -e 2026-10-23T08:00 -o fps.csv --plot-output fps.png
roman-telem --plot-groups config/tlm_groups.yaml --select-groups temp_mpa_ctrl \
    -s 2026-10-23T06:00 -e 2026-10-23T22:00 --program-spans --program-filter 1059 \
    --plot-output mpa_1059.png
```

The MPA control sensor read 89.5488–89.5518 K (mean 89.5501 K) and the SCEA
153.6954–153.6966 K over those two hours. Both are derived mnemonics, computed
from raw ADC channels by the formulas in `tlm_groups.yaml`; the raw
`WFI_MCU_B_ANALOG_*` columns are in the CSV too. The second command shades
program 1059 (144 exposures from 06:07 to 17:18, one span) behind the trace;
it took 20 s, most of it the MAST search. Give `--program-filter`: without it MAST
returns only part of the archive, and the window can come out empty.

### 6e. One day of the RCS photodiodes, as parquet

```bash
roman-telem --plot-groups config/tlm_groups.yaml --select-groups rcs_pd \
    -s 2026-12-10 -e 2026-12-11 -o pd.parquet
```

86 407 rows (1 Hz, 16 s), 0.084–2.50 V. Parquet keeps the time index and
types, and reads back with `pandas.read_parquet`.

### 6f. The same from Python

```python
from roman_telem import MASTEngDBQuery
q = MASTEngDBQuery()                       # no token needed
pd1 = q.query_mnemonic('WFI_MCE_SRCS_PD1_V', '2026-09-29T02:31:00', '2026-09-29T02:32:00')
both = q.query_multiple_mnemonics(['WFI_MCE_SRCS_PD1_V', 'WFI_MCE_SRCS_PD2_V'],
                                  '2026-09-29T02:31:00', '2026-09-29T02:32:00', combine=True)
```

`pd1` is long format (`ObsTime`, `EUValue`, `mnemonic`), 62 rows; `both`
is one column per mnemonic on a time index.
