# Transients and variables in repeated pointings: `roman-dia`

`roman-dia` looks for stars that change, by finding changes in difference
images first and measuring only what changed. It is built for time series
that come back to the same pointings many times, like the M13 run of program
1055 (F146, 72 pointings × 10 observations over 17.5 h, 66 s exposures). The
plan it follows is `notebooks/m13_dia_detect_plan.md` (issue #163).

Why not measure every star and search the light curves? On M13 that gave fake
events: a wrong PSF or a wrong catalogue entry next to a star makes its flux
follow the dither position. In a difference image a static star subtracts to
noise wherever a catalogue would have put it, so a catalogue or PSF error
can't make it vary.

| step | what it does | output (in the run folder) |
| --- | --- | --- |
| `plan RUN` | lists the SCA files (MAST or `--l2-dir`) and groups them by pointing | `plan.json` |
| `diff RUN` | one task per (SCA, pointing group): difference images, detections | `scaNN/diff/<exposure>.npz/.json`, `scaNN/groups/` |
| `events RUN` | per SCA: detections on the sky, vetoes, candidates | `scaNN/events/` |
| `forced RUN` | the change at every candidate in every exposure | `scaNN/forced/` |
| `report RUN` | light curves, class, attribution, one PNG per candidate | `report/` |
| `inject-plan RUN NEW` | fake dips and flares for a validation run | `NEW/inject.csv` |

## How it works

**Pointing groups.** Exposures whose V1 axis and roll repeat within
`--pointing-tol` (0.015", friends-of-friends on the MAST metadata) land on
the same pixels. On 1055 SCA02 that gives 57 groups: 41 of 10 exposures and
14 of 20 (exposures 2 and 6 of each visit sit on the same position).
`--group-by visit-exposure` groups by visit and exposure number instead.

**Difference image.** For each exposure the reference is the median of the
other members of its group (leave-one-out: the exposure's own signal and
noise are not in it). Per 512-px tile the exposure is fitted as
z·R + c + shift terms (the reference's x and y gradients), and the fit is
corrected for the reference's own noise (a plain fit pulled z 0.5 % low on a
sparse field). The image is `data + dumo` (`--dumo clip`, as roman-phot);
bad pixels are `DO_NOT_USE | NON_SCIENCE | DEAD | HOT | WARM |
GW_AFFECTED_DATA`; reference pixels above 5000 DN/s (`--sat-level`) and
pixels with no reference are masked, grown by 2 px.

**Noise.** S = D / √(err² + z²·var_R), var_R = π/2 × mean(err²)/m for a median
of m. Where err is too small (bright-star cores: false jump splits, ramps
that saturate) S scatters more than 1 between the members at that pixel, so
each pixel's noise is multiplied by the robust scatter (1.4826 × MAD) of S
over the group's members, smoothed over 3×3 px and never below 1
(`--no-empirical-noise` turns it off). An event in 2–3 of 10 exposures moves
the MAD little.

**Detection.** S is filtered with the PSF (a matched filter; a Gaussian of
the filter's FWHM unless `--psf` gives a stamp) and scaled to unit noise by
its own MAD. Every local peak with |significance| ≥ `--nsigma` (4) is kept,
dips and brightenings alike, with: position, RA/Dec (the exposure's gwcs), a
fixed-position PSF fit of the change with and without shift terms (`df`,
`df_psf`; `sig_fit` = df / error), the reference flux there (`f_ref`), the
brightest reference pixel within 5 px, the opposite-sign lobe (dipoles), DQ
bits within 2 px, and 21×21 stamps of D, R and S.

**Events.** Each group's reference stars are matched to the first group's
to tie the astrometry (the offsets are in `group_offsets.csv`). Then:

| test | rule | default |
| --- | --- | --- |
| strong enough | \|sig_fit\| ≥ `--min-sig-fit` (a change of one star of a close pair looks partly like a shift, so this is low) | 2 |
| bad exposure | peak count `--bad-exposure-z` robust σ high, or S MAD off by > 0.5 | 5 |
| pixel-fixed (detector) | a detector pixel with detections at ≥ 2 sky positions (≥ 2 each) or ≥ 3 | — |
| sky cluster | friends-of-friends on the sky | `--radius` 1.5 px |
| candidate | ≥ `--min-det` same-sign detections within `--window` hours from ≥ `--min-positions` detector positions > 0.5 px apart | 3, 2 h, 2 |

Exposures consecutive in time are at different pointings, so a real event
lasting more than a few minutes is seen at one sky position on different
pixels; a hot pixel or persistence stays on one pixel and moves on the sky.
Flags (not vetoes) on each candidate: `near_bright` (a reference pixel above
`--sat-level` or a saturated hole within 5 px), `dipole_frac` (fraction of
its detections with an opposite lobe ≥ 0.6 × the peak: misregistration),
`one_observation`, `zone` (`--zones ra,dec,radius_arcsec,name` CSV: known
streaks, glints), `both_signs`.

**Forced light curves.** `forced` measures the change at every candidate in
every exposure: a second streaming pass, or the saved differences when
`diff` ran with `--save-diff` (~170 MB per full SCA file). A local
zeropoint, the median change/reference flux of the 30 nearest comparison
stars (the group's isolated reference stars), is subtracted.

**Report.** Per candidate: class (`dip`, `brightening`, `variable` = both
signs significant, `periodic` = Lomb–Scargle power > 0.3 and FAP < 1e-4,
not at the dither aliases 0.38–0.45 h or 0.70–0.95 h), duration and depth of
the event, χ², and the scatter of the per-group medians (a detector effect
follows the dither position). `--catalog CSV` (ra, dec, id, mag) and `--gaia`
name the nearest source to the centroid of the change; `*_offset_flag` = more
than 0.5 px away (blend or a faint variable). One PNG per candidate: the light
curve coloured by pointing group, the change at each dither position, change
vs pixel phase, and the S stamps in time order.

## Limits

- An event covering about half of a pointing's exposures or more gets into
  its median reference and is partly subtracted (on 1055: longer than ~8 h).
  Long-period variables need a different reference.
- Stars brighter than ~5000 DN/s jump by ×1.9 in some exposures on M13
  (see `m13_timeseries_next_steps.md`); their candidates carry `near_bright`
  or a large `f_ref` and should not be trusted.
- Memory per task ≈ 0.3 GB per full-SCA member (data, err, dq, reference),
  so ~3 GB for a 10-member group and ~6 GB for 20, plus ~1 GB of working
  images. `--box` restricts to a pixel box.
- Streaming dominates: ~13–30 s per SCA file. 1055 all SCAs = 12 240 files.

## How to run

```bash
# 1. plan: one SCA, M13 small-dither observations (4-13)
roman-dia plan m13_sca02 --program 1055 --detector WFI02 --filter F146 \
    --exclude-visit-id '0105501001001003*'
# 2. differences + detections, one SLURM task per pointing group
sbatch --array=0-56 slurm/run_tool.sbatch roman-dia diff m13_sca02 --slurm-array --save-diff
# 3. candidates (minutes)
roman-dia events m13_sca02
# 4. light curves at the candidates (reads the saved differences)
roman-dia forced m13_sca02
# 5. classes, plots, one table
roman-dia report m13_sca02 --gaia
# redo the detection with other settings, no streaming (needs --save-diff)
roman-dia diff m13_sca02 --from-saved --nsigma 5
# validation: injections on the reference stars, then the same steps in NEW
roman-dia inject-plan m13_sca02 m13_sca02_inj --n 300
```
