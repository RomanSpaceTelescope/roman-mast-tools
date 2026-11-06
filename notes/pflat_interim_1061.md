# Interim RCS P-flats (CAR-94, from program 1027) for the 1061 mosaics

Started 2026-10-30. Companion to `notes/lflat_master_1059_1028_1008.md` (L-flat + sky bowl).

## Goal (user)
MAST L2 → fetch the CRDS flat named in each exposure's metadata → L2 × CRDS flat ÷ interim flat
(`/mnt/roman-s3-romcom/activities/CAR-94-Science-Monitor/interim_refflats/roman_flat_wfi{NN}_{F}_pass{P}.asdf`;
same as s3://roman-s3-romcom/..., Mountpoint read-only). Explore with `roman-lflat merge` in mind.

## Facts
- Interim flats: F062 F087 F106 F129 F158 F184 only (**no F146, F213** → 1061's F146/F213 can't be swapped).
  Passes 12, 13, 14, 16, 17 (+ F087 pass14_gwtest/gwtest2) + an unsuffixed file that equals none of the passes
  (F158 SCA1: / pass17 0.35 % rstd, / pass16 level 0.984). 4088² data + dq + err. Description: "Flat reference file from
  RCS LED band 5, normalized to the dark element" (F158), useafter 2023, author J. Sanchez. Per-SCA level not 1
  (SCA1 F158 median 0.93): the focal-plane level is in the file.
- 1027 passes (MAST, WFI01, all DARK element = RCS LED exposures): 11 Sep 15, 12 Sep 28, 13 Oct 4, 14 Oct 11, 16 Oct 18,
  17 **Oct 26 00:17–02:43**. 1061: Oct 26 21:01 (F213) – Oct 27 03:48 (F146) → **pass 17**, 19–25 h later.
  (`notes/pflat_interim/p1027_wfi01_all.csv`; `roman-mast` needs `--data-level none` for these, default = 0 rows.)
- 1061 used one CRDS flat per filter × SCA (`notes/pflat_interim/flatmap_01061.json`, from the L4 metadata).
- `roman-lflat merge --pflat DIR --base-flat crds|DIR` already does C = hf(base)/hf(pflat)/S: small scales from the
  P-flat, large scales from the star L-flat. The user's flow is the full swap C = base/P (all scales).

## Log
- `notes/pflat_interim/pflat_explore.py 17` (pass 17, F062/F106/F158 × 18 SCAs; CRDS flats from 1061's metadata;
  outputs `scratch3/pflat_interim/`: `pflat_vs_lflat_pass17.csv`, per-SCA 8x-binned R, LS(R), 1/S). R = CRDS/interim.
  * F106/F158: **R ≈ 1 on large scales**: per-SCA level 0.974–1.019, in-SCA range 0.6–2.3 % (degree-4 fit);
    small-scale rstd 0.33–0.53 %. The interim and CRDS flats share their large scales (same RCS lineage), so the swap
    changes pixels, not the SCA steps or the bowl.
  * F062: R differs a lot: level 0.945–1.066, in-SCA range 3–12 %. One of the two F062 flats has a different large
    scale (LED band vs filter?).
  * **Per-SCA flat level ≈ star correction**: the star L-flat's 1/S level tracks the flats' own per-SCA level
    (interim: corr 0.94–0.96 in F106/F158, slope 1.08–1.12, scatter 2.0–2.5 %; CRDS similar). I.e. the stars want the
    flat's focal-plane level taken back out: e.g. F158 SCA1 flat 0.931 / 1/S 0.887, SCA15 0.913/0.914, SCA17 1.201/1.180.
    → the SCA steps come from the flats' normalisation (RCS illumination across the focal plane, or a level counted
    twice with photom), not from the detectors.
  * Within-SCA shapes: LS(R) vs 1/S correlate weakly (median corr 0.3–0.5, −0.9..+0.9): the stars' in-SCA 3–7 %
    gradients aren't in either flat.
- Correction folders (`notes/pflat_interim/make_flatcorr.py F 17 ROOT` + `roman-lflat merge`), ROOT = scratch3/pflat_interim:
  `swap_F_pass17/` (C = CRDS/interim, user's flow, no L-flat), `merge_F_pass17/` (hf(CRDS)/hf(interim)/S: interim small
  scales + star L-flat large scales), F062/F106/F158. `links/` = per-SCA symlinks (merge needs wfiNN in the names;
  `--base-flat crds` would take the 1059 L-flat JSON's flat names, not 1061's).
- Mosaics submitted 2026-10-30 05:27 UTC (overlapgain_sca recipe), out scratch3/mosaics/overlapgain_sca_pflat17_{swap,merge}:
  swap F158 12311, F106 12313; merge F158 12315, F106 12317 (reports +1).
  Expect: swap gains back to 0.87–1.17 (the SCA steps aren't in R); merge ≈ overlapgain_sca_lflat + 0.4 % pixel changes.
- Lesson: the per-SCA steps track the flats' own focal-plane level (slope ~1.1). Worth asking the flat team how the
  interim/CRDS flats are normalised across SCAs (RCS illumination? already in photom?).
