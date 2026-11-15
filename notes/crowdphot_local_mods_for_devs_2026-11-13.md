# Local CrowdPhot additions not in the new release (for the CrowdPhot developers)

Date: 2026-11-13. Context: crowdphot/CrowdPhot.jl#59 merged (head `ef2bbbc`); our pin is `8aabb6a`
(`julia/crowdphot/Project.toml`), 49 commits behind. Written to help the developers see what we
had to build around the package, and what problems we hit.

**We carry no patches to CrowdPhot itself.** The installed copy
(`~/.julia/packages/CrowdPhot/HgtPr/src`) is byte-identical to `8aabb6a`, and `~/CrowdPhot.jl`
has no local commits or edits. Everything below lives in our wrapper layer:
`roman_crowdphot.py`, `roman_crowd_epsf.py`, `roman_crowd_check.py`, `julia/crowdphot/*.jl`.

Comparison with the new release is from reading the source listing and commit titles, not from
running it. Items marked *unchecked* need confirming before going upstream.

```mermaid
flowchart LR
    A[roman-phot --crowdphot] --> B[roman_crowdphot.py<br/>job folder: data, err, bad, job.toml]
    B --> C[run_crowdphot.jl<br/>CrowdPhot multipass fitter]
    C --> D[catalog.csv]
    D --> E[quality_flags<br/>our Python]
    C --> F[epsf_seed.jl<br/>seed ePSF]
    F --> G[roman_crowd_epsf.py<br/>neighbour-subtracted rebuild]
```

## A. Things we built that the release may not cover

| What we do locally | Where | Status vs the new release |
|---|---|---|
| **Per-detection quality flags**: `cp_chisq_rel`, `cp_bright_q`, `cp_flag` (no_flux, low_snr, bad_fit, near_bright, too_sharp). Chi² trend against magnitude plus a bright-neighbour proxy, max of `(F_b/F)·r⁻³`. | `roman_crowdphot.quality_flags`; `notes/crowdphot_flags_2026-11-04.md` | Not covered. The joint fitter lacks the goodness-of-fit and shape statistics, so the flags have nothing to run on there. |
| **Wider bad-pixel mask**: weights zeroed on DO_NOT_USE, NO_LIN_CORR, DEAD, HOT, WARM. | `run_crowdphot.jl`; `docs/reference/crowdphot.md` | Partly covered. `load_l2` now defaults to DO_NOT_USE, NO_LIN_CORR, HOT. DEAD and WARM are not in the default. |
| **Seed ePSF with no CRDS start**: matched filter, `pick_psf_stars`, isolation cut (`iso_ratio`), `fit_psf`. | `epsf_seed.jl`, `build_epsf.jl` | Mostly superseded by `psf_refine` (starts from CRDS). Still needed only when no CRDS ePSF exists. |
| **Neighbour-subtracted ePSF rebuild** in Python (render catalog, subtract sky and neighbours, restack, 2 cycles). | `roman_crowd_epsf.py`, `roman_crowd_check.py` | Superseded in intent by `psf_refine`. Ours never fed back into the fit. |
| **Forced photometry** from a starting catalog (`sources_file`) with our own `ImagePSF` stamp (`psf_file`). | `run_crowdphot.jl`, `run_psf_job` | *Unchecked*: does `fit_joint_multipass` accept an initial catalog? |
| **Own uniform-ramp ("dumo") photometry.** | `roman_dumo.py` | Overlaps new `uniform_delta` (`319ad07`). *Unchecked.* |

## B. Problems we hit that may still be present

1. **`SingularException` in the fit** at `psf_photometry_simultaneous_multipass.jl:1237`, dumo,
   visit ...006 (job 45881_6). `5470b04` fixes a zero pivot in `_centroid_poly3`
   (`src/centroids.jl`), used by `measure_star_shapes` in the seed. Whether it also fixes the
   fit-level crash is *unconfirmed*; re-run 45881_6 on the new pin.
2. **Same exception in the seed on 3 SCAs**; about 9 more SCAs ended with 0 stars after the
   isolation cut (1008 reprocess, `notes/crowdphot_upgrade_2026-11-08.md`).
3. **`sources::Nothing` at `multipass.jl:1727`**: 9 SCAs on the old pin; not seen again on
   `8aabb6a`. Likely fixed.
4. **Cutouts fail for Roman.** The area map and gridded ePSF need detector coordinates, so a
   real crop fails with `area map (4088, 4088) vs image (1024, 1024)`. Our workaround pads the
   full 4088² array with NaN and DO_NOT_USE.
5. **`psf_flux_scale` is NaN** in CrowdPhot rows; this crashed `plot_refit` in
   `roman-crowd-check` (empty `mag_ab` selection).
6. **Memory.** A crowded SCA costs the Julia child 4.2-5.2 GB (Python side included, up to about
   18 GB per SCA, against the 3 GB per worker we budgeted). We added node-wide slots and RSS
   measurement (`heavy_slot`, `_run_measured`) to avoid OOM kills. A memory estimate from
   CrowdPhot would help.

## C. Evidence that motivates the missing statistics

From `notes/crowdphot_flags_2026-11-04.md` (1055 SCA02, 18-23 mag):

- Median `cp_chisq` falls from 880 at mag 14 to 3.8 at mag 22, so a fixed `cp_chisq < 5` keeps
  0 % of sources at 16-18 mag.
- The bright end (15-18 mag) is bimodal: 15-40 % of detections have chi² more than 3x the trend,
  and they repeat at 90-240 mmag against 32-39 mmag for the rest.
- `cp_spread_model` for stars is about +0.018 to +0.021 in F213, suggesting the CRDS ePSF is
  sharper than the in-flight PSF.
- On a crowded 1008 F062 SCA, rebuilding the ePSF moved EE90 from 4.5 px (CrowdPhot seed) to
  3.9 px; the seed's wings carried neighbour light.

## D. Ours to fix at the pin bump (do not send upstream)

- `min_iter` and `few_sources` are in our `FIT_KEYS` and are gone upstream; `min_growth` replaces them.
- The juliaup launcher race (1816 of 1825 failures on 1008) and our retry in `_run_julia` are
  specific to our environment.

## Suggested upstream issues

1. Goodness-of-fit and shape statistics in `fit_joint_multipass` (section C is the evidence).
2. Roman cutouts: area map and gridded ePSF with detector offsets.
3. `SingularException` in the multipass fit (after re-checking on the new pin).
