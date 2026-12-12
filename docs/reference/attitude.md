# Attitude: pitch, roll, yaw and position angle

`roman_attitude` computes where Roman points relative to the Sun. It is a
port of the attitude functions of roman-opup-tools, so roman-mast-tools no
longer needs that package: roman-phot, `roman-mast --pitch-roll`,
roman-sky, roman-nea and roman-color all use it. Worked examples on a real
exposure: [workflows/telemetry.md](../workflows/telemetry.md#6-more-examples-on-one-real-exposure).

## Definitions

| Quantity | What it means |
| --- | --- |
| Pitch | Angle between the V1 boresight and the Sun, minus 90°. 0 = boresight perpendicular to the Sun, positive = away from the Sun. Roman's limits: ±36° |
| Off-normal roll | Rotation about the boresight away from the nominal attitude (+V3 toward the Sun, Sun in the V1–V3 plane): −(V3PA − nominal V3PA), in (−180°, 180°]. Roman's limits: ±15° |
| Yaw | Azimuth of the boresight around the Sun line, from ecliptic north projected on the plane perpendicular to the Sun, 0–360° |
| PA | V3 position angle at the V1 boresight, north through east |
| WFI_CEN PA | V3 position angle at the WFI_CEN reference point (pysiaf's Roman SIAF; pysiaf is optional) |

The Sun direction is the Sun **as seen from Roman**, from the JPL Horizons
API (the same query as roman-opup-tools). Without network, or with
`--sun-source astropy` / `ROMAN_SUN_SOURCE=astropy`, astropy's geocentric
Sun is used instead. Roman orbits near L2, close to the Sun–Earth line, so
the difference is small: on six 1062 exposures pitch and roll moved by less
than 0.5°.

## Commands

```bash
roman-radec-to-pitchyaw 83.82 -5.39 2026-11-21                    # RA/Dec of WFI_CEN (default)
roman-radec-to-pitchyaw "5 35 17.3" "-5 23 28" 2026-11-21T12:00:00 # sexagesimal
roman-radec-to-pitchyaw 83.82 -5.39 2026-11-21 --boresight --roll 5 # RA/Dec of V1, off-normal roll 5°
roman-pitchyaw-to-radec 10.0 217.22 133.61 2026-11-21              # pitch, yaw, PA → RA/Dec
```

```
Date           : 2026-11-21
Boresight RA   : 84.346709 deg  (05:37:23.210)
Boresight Dec  : -5.235489 deg  (-05:14:07.76)
Pitch          : 52.4425 deg
Yaw            : 141.7076 deg
PA             : 132.5772 deg
WFI_CEN RA     : 83.820000 deg  (05:35:16.800)
WFI_CEN Dec    : -5.390000 deg  (-05:23:24.00)
WFI_CEN PA     : 132.6272 deg
Note           : pitch outside Roman's limits (-36.0, 36.0) deg
```

The output is the same text as roman-opup-tools' commands of the same
names, plus the `Note` line when the pitch is out of range (Orion in late
November is too close to anti-Sun).

| Option | What it means |
| --- | --- |
| `--boresight` | RA/Dec is the V1 axis; default: RA/Dec is WFI_CEN, and V1 is found by iterating |
| `--roll DEG` | Off-normal roll (default 0) |
| `--sun-source jpl\|astropy\|auto` | Where the Sun comes from (default `auto`: JPL, else astropy) |

## Python

```python
import roman_attitude as A
A.pitch_roll(ra_v1, dec_v1, pa_v3, '2026-09-29T02:31:31.838')       # (pitch, roll)
A.pitch_roll_yaw(ra_v1, dec_v1, pa_v3, time)                        # (pitch, roll, yaw)
A.pitch_yaw(ra_v1, dec_v1, time)                                    # no PA needed
A.quat_to_radec_pa([x, y, z, w])                                    # ECI→body quaternion → (RA_V1, Dec_V1, V3PA)
A.radec_to_pitchyaw(83.82, -5.39, '2026-11-21')                     # dict, as the command
A.pitchyaw_to_radec(10.0, 217.22, 133.61, '2026-11-21')
```

`roman_mast.compute_pitch_roll(exp)` fills `exp.pitch`, `exp.roll` and
`exp.yaw` for a MAST `Exposure`.

## Is it the same as roman-opup-tools?

Yes, to numerical noise. `tests/test_roman_attitude.py` compares the two
when roman-opup-tools is installed: pitch and roll on five targets and on
real 1062 exposures agree to 1e-8°, and the text printed by both commands
is identical. The same file runs a child Python in which roman-opup-tools
cannot be imported, to show nothing needs it.
`ROMAN_ATTITUDE_BACKEND=opup` makes `compute_pitch_roll` call
roman-opup-tools instead, for a side-by-side check.

## Known problems

- `roman-pitchyaw-to-radec` builds its attitude from Euler angles, as
  roman-opup-tools does. Its WFI_CEN is 2–20″ from what
  `roman-radec-to-pitchyaw` gives for the same V1 and PA (more at high
  |Dec|). Kept as is, to match roman-opup-tools.
- Each new time costs one JPL Horizons query (about 0.2 s); results are
  cached in memory per time.
