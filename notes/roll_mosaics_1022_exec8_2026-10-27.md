# 1022 exec 8 roll mosaics (2026-10-27)

Request: replicate `s3-nexus/01022/background/pitch_mosaics` for execution plan 8 (roll dependence).

- Exec 8 = pitch fixed at -35.8 deg, roll -14.85 / -0.05 / +14.75 deg; filters F106, F158, GRISM, PRISM; 3 images each (obs 2 preferred, as in the pitch script).
- New script `scripts/make_roll_mosaic.py` (copy of `make_pitch_mosaic.py`): exec 8 only, sorted by `roll_deg` (metadata CSV), 3 columns, label = roll | median bkg | /zodi | /rbt.
- Run: `python scripts/make_roll_mosaic.py` -> `s3-nexus/01022/background/roll_mosaics/exec8_{f106,f158,grism,prism}_roll_mosaic.png`.
- Observation (F106): bkg 0.613 / 0.608 / 0.646 MJy/sr at roll -14.9 / -0.1 / +14.7 (/zodi 3.05 / 3.01 / 3.18): ~6% rise at +14.7, flat between -15 and 0. Background is ~3x zodi at this pitch (-35.8).
