# Which field beats the Kepler field (1024 pass 27) for LOLO? (2026-12-01)

Written for: the CRNL / LOLO team choosing the next lamp-on/lamp-off pointing.

## The question

Pass 27 (Kepler field, RA 294.75 +39.69, b = +8.6°, 145 s) already has 9× more usable stars than pass 34.
Is there a field with **more isolated stars over a wider flux range**? The LOLO notes say what it needs:

| need (from the notes) | why | source |
|---|---|---|
| many **isolated** stars per SCA in every flux bin 10–3000 DN/s | star-mode CRNL is the slope of Δ/ΣP over flux bins; pass 27 is thin above 1000 DN/s | lolo_pass34_summary, lolo_dumo_moneyplots |
| more **bright** (300–3000 DN/s) unsaturated stars | the LED 300 dip / LED 600 rise are bright-star PSF changes; separating them from CRNL (core/wing, width) needs bright stars | lolo_panel_c_diagnosis, lolo_width_corewing |
| **sky pixels** between stars, smooth sky | the pedestal map fails where it has no sky (galaxy/cluster pixels gave biased CRNL) | lolo_pass34_summary §4 |
| few **saturated** stars | spikes shred into fake sources; persistence | m13 notes, lolo_panel_c |
| not crowded | isolation = no neighbour within 12 px brighter than 5 % | diffs_stars.py |

What a better field will **not** fix: the lamp-off pair mismatch (0.5 % → 3 %/4.4 dex), the per-visit PSF change and
the classical-linearity residual. Those are the present limits, so more stars mainly buy a cleaner separation of
those effects, not a smaller CRNL error by itself.

## What was done

```mermaid
flowchart LR
  A["every program with F106 roman-phot outputs<br/>(25 programs, ≤4 visits each, all 1024 visits)"] --> B["per SCA: point sources, flux_corrected (DN/s)"]
  B --> C["isolated = bs_flag empty AND no source<br/>within 12 px brighter than 5 %<br/>(point + extended sources)"]
  C --> D["count per bin 10-30 ... 3k-10k DN/s,<br/>median over 18 SCAs"]
  D --> E["score = geometric mean of bins 30-10k<br/>(how evenly the flux range is filled)<br/>+ bright end 300-3000"]
  E --> F["rank vs 1024 pass 27 lamp-off (visit 012)"]
```

Commands (from the repo root):

```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo
sbatch scripts/lolo34/field_diversity.sbatch $R $R/01024/lolo_field_search/field_diversity_sca.csv notes/figures/lolo_fields
# SLURM: --partition=mem-med --cpus-per-task=2 --mem=24G --time=02:00:00 (job 70522, ~10 min)
# re-plot only (login node): python scripts/lolo34/field_diversity.py plot <csv> notes/figures/lolo_fields
```

Two false starts: job 70515 crashed (extended-source table uses `x_centroid`/`flux_kron`); job 70519 found ~0 isolated
stars because `bs_flag` is NaN for clean stars, not 0. The pass 27 reference must be the **lamp-off** exposure:
in lamp-on images roman-phot classifies bright stars differently (1k–3k bin 0 → 66–148).

## Money plot

![field diversity](figures/lolo_fields/field_diversity_money.png)

(a) isolated stars per SCA per flux bin, best pointing of each program (grey = the rest); thick black = Kepler field.
(b) the same relative to the Kepler field: blue = all bins, red = bright end only.

Tables: `notes/figures/lolo_fields/field_diversity_ranking.csv`, `..._per_exposure.csv`.

| program | field | l, b | RA, Dec | exp (s) | isolated stars/SCA, 30–100 / 100–300 / 300–1k / 1k–3k | ×Kepler (all / bright) | sky MJy/sr | saturated stars/SCA |
|---|---|---|---|---|---|---|---|---|
| 1024 p27 | Kepler field | 74, +8.6 | 295.25 +40.20 | 145 | 1075 / 663 / 280 / 0 | 1 / 1 | 0.19 | ~400 |
| **1019** | Crux/Centaurus plane | 296, −0.2 | 177.33 −62.16 | 50 | 3480 / 2074 / 1584 / 702 | **17 / 8** | 0.80 | ~1500 |
| 1059 | Carina plane | 286, +0.2 | 159.39 −58.22 | 253 | 2303 / 1424 / 709 / 3 | 2.2 / 2.5 | 0.88–0.94 | ~1300 |
| **1093 / 1052** (same pointing) | anticentre, b = −5° | 192, −5.2 | 88.28 +15.79 | 16 | 314 / 346 / 246 / 138 | **4 / 1.4** | 0.33 | ~75 |
| 1008 / 1047 / 1006 | LMC | 280, −33 | 80.5 −69.3 | 64–70 | 24 / 114 / 900 / 356 (1008) | 2–4 / 2–4 | 0.26–0.37 | 0–1500 |
| 1054 | bulge | 1.5, −1.7 | 268.94 −28.49 | 63 | 327 / 1131 / 665 / 202 | 8 / 3 | **2.10** | ~4800 |

Exposure time matters: short exposures (16–70 s) see fewer faint stars and saturate fewer bright ones, so
their 1k–3k counts are not what a 145 s LOLO ramp would get. The 30–1000 DN/s bins are the fair comparison.

## Recommendations

1. **First choice: the 1019 field (RA 177.33, Dec −62.16; Galactic plane in Crux/Centaurus).** 3–6× the Kepler
   field in every bin from 30 to 1000 DN/s, and the only field with hundreds of isolated stars per SCA at 1k–3k.
   Sky is 0.8 MJy/sr, smooth enough for the pedestal. Cost: ~4× more saturated stars, so more spikes, masks and
   persistence. Use a short ramp (≤ 50–70 s, as 1019 did) to keep the bright end unsaturated, and put the LED
   sequence lowest → highest so persistence only follows a brighter exposure where you expect it.
2. **The cleanest upgrade: the 1093/1052 anticentre pointing (RA 88.28, Dec +15.79, b = −5°).** About 4× overall
   and 1.4× at the bright end, measured in only 16 s, so at 60–145 s it should gain faint stars. Low sky (0.33),
   few saturated stars (~75/SCA vs ~400 Kepler), little crowding. This field keeps the Kepler field's advantages
   (sky pixels, isolation) and adds stars. It's the safer choice if the 1019 field's bright-star contamination worries you.
3. **Carina (1059, RA 159.39 −58.22)** is the 1019 field's runner-up, but Carina nebulosity sits close by and the
   sky is higher. It is only worth it if 1019's pointing is not schedulable.
4. **Do not use the LMC (1006/1008/1047) or the bulge (1054) as the main field.** They are rich at the bright end
   (LMC 300–3000 DN/s ≈ 2–4× Kepler) but crowding kills the faint bins (LMC 30–100: 3–24 vs 1075), and there are
   few sky pixels for the pedestal. The bulge has 11× the Kepler sky and ~4800 saturated stars per SCA. At most, the
   LMC could be a second, bright-end-only pointing.
5. Whichever field: keep **two lamp-off exposures** and ≥ 2 exposures per LED level (as pass 27). The lamp-off
   pair, not the star count, sets today's error.

## Not checked

- Visibility (Sun pitch/roll) of these pointings in the planned window. Check before proposing.
- Whether the 1019 / 1093 counts hold on all 18 SCAs (the numbers above are SCA medians; per-SCA rows are in the CSV).
- Persistence load from the 1019 field's bright stars on the next program's data.
