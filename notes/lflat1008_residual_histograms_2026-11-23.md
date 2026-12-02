# How good is our L-flat? Per-SCA residual histograms on program 1008 (2026-11-23)

Request: show star-repeatability residuals per SCA, in the style of the CAR140 F158 figure
(one histogram per SCA, focal-plane layout; red = before, black = after), to see how good the L-flat is.

## Data and method
- Program 1008 (LMC, 2026-10-24), MAST L4 catalogs already fetched for the
  [master L-flat work](lflat_master_1059_1028_1008.md): `/mnt/roman-science-east-2/mrizzo/01008/l4`,
  160 exposures (20 per filter × 8 filters), 2.4–3.1 M star detections per filter.
- Same selection as `roman-lflat fit` (`roman_lflat.load`: S/N ≥ 50, isolated, 30 px from the edges);
  stars matched at 0.2", ≥ 3 detections; magnitude − 2.5 log PAM.
- **Offset** of a detection = its magnitude − the weighted mean of that star over all its detections
  (`roman_lflat.offsets_without_model`). A perfect flat gives offsets = noise, centred on 0 in every SCA.
- Flats compared:

| key | what it means |
|---|---|
| `before` | no correction (red in every histogram) |
| `k_only` | WFI zp table `wfi_zp_correction_2026-11-06.ecsv` (per filter × SCA constant) |
| `k_d1006` | zp table + the installed default L-flat `calib/lflat/` (1006, CrowdPhot dumo), = what roman-mosaic applies |
| `d1006` | 1006 flat **without** the zp table (wrong on purpose: it was fitted on zp-corrected mags) |
| `m1059` | 1059 master flat (L4, no zp table), F062/F106/F146/F158/F213 only |
| `own1008_heldout` | 1008's own degree-4 fit: fit on a random half of the stars, scored on the other half, then swapped |

```mermaid
flowchart LR
  A[1008 L4 catalogs<br/>160 exp] --> B[roman_lflat.load + match<br/>stars with >=3 detections]
  B --> C[offset = mag - star mean]
  F1[zp table k] --> D
  F2[calib/lflat 1006] --> D
  F3[1059 master] --> D
  F4[1008 own fit<br/>half A / half B] --> D
  D[subtract model, recompute star means] --> C
  C --> E[resid_F.npz] --> G[resid_plot.py: 18-SCA histograms]
  E --> H[resid_summary.py: money plot]
```

## Commands
```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
sbatch scripts/lflat1008/resid.sbatch      # job 60735, then 60741 (added k_only / k_d1006)
#   partition cpu-lg, 8 CPU, 48G, 2 h; runs
#   python scripts/lflat1008/resid_compute.py /mnt/roman-science-east-2/mrizzo/01008/l4 $O F062,...,F213
O=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/experiments/lflat_1008_resid
for k in own1008_heldout m1059 k_d1006 k_only d1006; do python scripts/lflat1008/resid_plot.py $O $k; done
python scripts/lflat1008/resid_summary.py $O
```
All outputs are in `$O` (`hist_<key>_<F>.png`, `summary_<key>.csv`, `summary_all.csv`). Copies in `notes/figures/lflat1008_resid/`.

## Results
Money plot: ![](figures/lflat1008_resid/money_summary.png)

CAR140-style, F158, default (zp table + 1006 flat): ![](figures/lflat1008_resid/hist_k_d1006_F158.png)

| filter | σ no flat | zp only | zp + 1006 (default) | 1059 | 1008 own (held-out) | max \|per-SCA median\|, default |
|---|---|---|---|---|---|---|
| F062 | 19.1 | 15.1 | 14.1 | 13.8 | 12.9 | 3.8 |
| F087 | 21.8 | 14.5 | 14.8 | – | 13.0 | 5.7 |
| F106 | 20.1 | 14.1 | 14.3 | 14.8 | 12.9 | 4.4 |
| F129 | 20.0 | 14.1 | 14.1 | – | 12.8 | 7.7 (SCA 18) |
| F146 | 17.1 | 11.9 | 11.8 | 11.6 | 10.7 | 3.4 |
| F158 | 18.1 | 11.7 | 12.2 | 12.2 | 10.5 | 5.5 |
| F184 | 20.8 | 13.2 | 12.6 | – | 11.0 | 6.6 (SCA 8) |
| F213 | 21.2 | 11.9 | 10.4 | 10.6 | 9.2 | 5.2 |
(robust σ in mmag, all SCAs together)

- Before: SCA-to-SCA steps of up to 50–75 mmag (side peaks in SCAs 1, 4, 7, 15, 17, 18; same as CAR140's red).
- Default (zp table + 1006 flat): every SCA collapses to one peak; per-SCA medians within ±4–8 mmag
  (rms 1.6–2.8 mmag over the 18 SCAs); repeatability 10–15 mmag.
- Almost all of the gain comes from the zp table. The 1006 flat adds 0.5–1.5 mmag in F062/F184/F213
  and nothing (or +0.5 mmag worse) in F087/F106/F158: at 1008's date, its in-SCA shape is at the level of the residual.
- 1059 master ≈ default (two independent flats, different programs, different photometry, agree to ~1 mmag rms).
- 1008 own held-out fit is the floor: 9–13 mmag, medians 0. **Caveat:** this test cannot see the
  level/shape degeneracy that got 1008's own fit rejected on Oct 30 (split halves disagreed by 0.1–0.2 mag in the
  *steps*). Those modes cancel in the star offsets of 1008 itself, so the black curve looks perfect while the flat
  does not carry to other pointings. The ~1.5–2 mmag gap between default and own = what a 1008-specific flat could still remove
  (ice drift since 1006, plus true flat error), at most.
- `d1006` alone (no zp table) does nothing (19.1 → 19.8 in F062): the steps live in the zp table. Never apply the
  calib flats without k (roman-mosaic does it right, see notes/lflat_default_in_mosaic_2026-11-17.md).

## Compared with CAR140
CAR140's black peaks look a bit narrower (our σ ≈ 10–12 mmag in F158 includes photon noise of S/N ≥ 50 stars and the 5 mmag floor).
For an apples-to-apples width comparison, the star S/N cut has to match theirs (unknown).
