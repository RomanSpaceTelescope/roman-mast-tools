# Lessons learned

What running these tools on Roman WFI data taught us, in short. These are
practical lessons about getting the data, sizing jobs, measuring
reliably and running batches. The working notes they come from are not
part of this repository. Each section starts with the traps that cost
the most time.

## Getting data from MAST

- **Pull every array of an SCA file into memory as soon as it opens.**
  MAST's signed URLs expire after about 60 s. The gWCS keeps working after
  that, but lazy reads of the arrays fail. Reads from public anonymous S3
  don't expire, but lazy reads there are slow, so read eagerly there too.
- **One L2 SCA file is about 200 MB and takes 13–20 s to stream.** About
  half of that is waiting for the signed URL. If you will read the same
  files more than once, download them once and point the tools at them
  with `--l2-dir`. Do every measurement in one streaming pass: a second
  pass per method doubles the traffic.
- **Searches are slow and capped.** A search takes 15–35 s whatever it
  returns, and results stop at 5000 rows.
  - Search program by program, and run a few searches in parallel.
  - When a search is truncated and has to be split, don't take the split
    values from the truncated rows: whole observations go missing that way.
  - Pin the detector when you can.
- **MAST rejects some valid searches.**
  - More than four filters, some orders of the same conditions, and some
    combinations (`l2` + `!= DARK` + a time window) return
    `InvalidQueryError` some of the time.
  - Retry, then drop the time condition and cut on the client side.
  - `exposure_start_time` can come back as MJD floats or masked columns,
    so compare it numerically.
- **Not everything is `product_type = l2`.**
  - Grism and prism ramps, lamp (DARK element) exposures and some L1 rows
    need other product-type or data-level filters.
  - Run a control query on a program you know before deciding that data
    are missing.
  - Some programs have only L1 ramps on MAST: calibrate them first
    (`roman-l1-batch`).
- **Give every network call a timeout.** Without one, a stalled HTTPS
  read or MAST request waits forever, and jobs have sat at 0 % CPU for
  hours. `socket.setdefaulttimeout` does not reach astroquery's session;
  mount an adapter with a timeout on it, and cover every call site.
- **Handle empty results everywhere.** An empty table on a fallback path
  crashed a continuous watcher on every cycle until someone noticed.
- **`get_unique_product_list` is slow and drops rows at random.** It
  costs 0.1–1.4 s per row and loses a different few percent of rows on
  each call. The tools trust the metadata rows by default, and workers
  skip an SCA they cannot stream.
- **Single SCA files can be missing on MAST.** Count files per SCA, and
  don't treat a missing file as a job failure.
- **A sliding `--days N` window misses late arrivals.** Exposures that
  reach MAST after an outage but have older start times are never
  searched for again. Run one catch-up cycle with a wider window.
- **Reprocessing can be partial.** Check `calibration_software_version`
  and `crds_context` per SCA: an exposure can have some SCAs reprocessed
  and others not, and older rows have an empty `crds_context`.
- **Pin astroquery to a commit.** A reinstall from a moving branch once
  broke every download.
- **External catalog services fail often.** If one Gaia or SIMBAD
  endpoint returns errors, try another mirror (the MAST Gaia DR3 service
  has been the most reliable).
- **Command-line traps:**
  - `--filter` is an alias of `--optical-element`, so a later
    `--optical-element` silently replaces it.
  - `--exposures` without `--execution-plan` also picks up the same
    exposure numbers of other plans.
  - `--near ... --radius` is the half-width of a box.
  - A visit ID needs all 19 digits; use a `*` wildcard for a prefix.

## Units and metadata

- **Check the units of L2 `_cal` data.** Recent romancal versions write
  them in DN/s without a unit tag, with `conversion_megajanskys` stored in
  `meta.photometry`. A zeropoint applied in the wrong units makes
  magnitudes wrong by `-2.5 log10(PHOTMJSR)`, while flux ratios and
  trends look fine. Check every filter's magnitudes against Gaia, 2MASS
  or synthetic photometry.
- **L2 is surface brightness.** For point-source fluxes, multiply by the
  pixel-area map of the right SCA. Ask CRDS for the SCA you are working
  on: scripts with one detector hard-coded used another detector's ePSF
  and area map.
- **Trust the data shape over the header** when they disagree (an L1
  header once gave the wrong number of resultants).
- **Never write RA/Dec with a fixed `%.4f` format**: that costs up to
  0.4″. Check header WCS against Gaia now and then; a visit can be off by
  minutes of arc.
- **The L2 WCS is not good to 0.1 px between exposures.** Measure shifts
  on stars. Without tweakreg, the guide-star WCS can lose many star
  matches at 0.2″ on wide dithers.
- **Roman source IDs come from mean positions** and change between
  catalog builds. Rebuild star lists for each catalog.

## Memory, time and cost

- **Size jobs from a one-file test run.** Run one or two array tasks
  first, and record peak memory yourself, because accounting (`sacct`) is
  sometimes down.
- Typical needs:
  - romancal on one ramp: 2–4 min and 3–5 GB. `source_catalog` and
    `tweakreg` can add 20 min on dense fields.
  - The full CRDS reference set: about 2 GB per detector, so put
    `CRDS_PATH` on shared storage.
  - roman-phot on one SCA: about 2 GB for a sparse field. Crowded fields
    with CrowdPhot need about 18 GB per SCA (Julia child plus Python
    worker); the densest fields needed over 300 GB per task.
  - Mosaic accumulators: 18 bytes per grid pixel. Large mosaics need about
    200 GB.
  - Catalog builds can need 100–500 GB at the Gaia/merge stage.
- **Put scratch on large storage.** Several mosaic tasks on one node,
  each writing ~9 GB of memmaps to a small local `/tmp`, crashed with
  SIGBUS. Set `ROMAN_SCRATCH` or `--scratch-dir`, and check where the
  memmaps are in the first minutes. `TMPDIR` is not always honored.
  Scratch in `/dev/shm` counts against the job's memory limit.
- **Cap the expensive steps.**
  - ePSF star selection on crowded SCAs: SNR ≥ 50 and at most 3000 stars.
  - Grouped PSF fits: cap new groups at about 20 members (one SCA dropped
    from over 6 h to 18 min).
  - Julia compiling costs about 15 s per call, so batch several job
    folders into one CrowdPhot call.
- **Block-reduce before writing huge PNGs.** A 512 Mpx PNG will not
  render, and Pillow refuses some full-resolution ones.
- **One-SCA tasks pack nodes far better than whole-exposure tasks** and
  give identical results.
- **Check where S3 traffic goes, and what it costs, before multi-TB
  runs** (`roman-s3-check`).

## Photometry and PSFs

- **Use an ePSF library, not the default per-exposure ePSF.** A library
  built from many stars per zone (600 stars, 4× oversampling,
  `--zone-smooth 1`) fit several times better than the default 100-star
  build, with less than half the flux scatter.
  - Oversampling 2 can't follow the undersampled core, and 5 gains
    nothing over 4.
  - One ePSF per SCA fits worse than 3×3 zones.
  - Don't drop library stars for their residuals: real wings get flagged
    as "neighbors" and the wings come out too faint.
  - Judge builds on held-out exposures. In-sample scores flatter them.
  - A library is tied to its guiding regime. Rebuild it when guiding
    changes.
- **The CRDS (STPSF) ePSF is too sharp as delivered.** It needs extra
  blur, and its spikes are too thin. Build the outer PSF from the
  brightest saturated stars. Its stamps are optical PSFs sampled every
  ¼ px, not pixel-integrated.
- **The ePSF header FWHM moves in steps** (a few distinct values per
  filter in the blue). Use the contour FWHM or EE50 to compare PSF widths,
  and don't sigma-clip on the header value.
- **`roman_ice.throughput` needs `STPSF_PATH`.** Without it, it silently
  falls back to one embedded WFI01 table for every SCA.
- **The PSF is undersampled.** A 0.03 px shift changes the peak pixel by
  about 1 %.
  - Aperture sums are immune to this; per-pixel fits are not.
  - Remove one global shift per exposure rather than re-centering every
    star.
  - Moment and gradient width estimators are mis-scaled on undersampled
    PSFs, so calibrate them on simulations.
  - Upsampling with `scipy.ndimage.zoom(..., grid_mode=True)` moves the
    center by ⅛ px. Use `map_coordinates`.
- **`--no-stpsf` also turns off the aperture correction**, so `flux_aper`
  comes out about 17 % low. A shipped example carried that flag for weeks.
  After an STPSF upgrade, clear the aperture-correction cache, because its
  key does not include the STPSF version.
- **Aperture photometry on `data + dumo` beat PSF photometry** for
  repeatability and flat fielding. PSF scatter grows for bright stars, and
  PSF fluxes read bright on a high background.
  - Don't run PSF photometry on resampled stacks.
  - A static aperture correction turns any real PSF change into a gray
    per-SCA step. Correct with the exposure's own curve of growth, and
    don't apply EE and curve-of-growth corrections together.
- **Repair bright-star ramps with `dumo`.** L2 jump detection falsely
  flags bright star cores, which makes their slopes much noisier than ERR
  says. `data + dumo` fixes them.
  - On SATURATED pixels `dumo` is large and negative, which gives
    negative rings that shred into fake sources. Set it to 0 there.
  - After dropping resultants, recompute `dumo` over the kept ones.
- **Mask on DQ, not on NaN.**
  - Saturated cores are mostly finite but wrong.
  - Guide-window pixels are zero (or near zero) and carry only
    `GW_AFFECTED_DATA`, which is not in the usual bad-DQ set. Every
    photometry mask needs that bit.
  - JUMP_DET on bright cores is a false flag, so don't cut on it.
- **Quoted errors are too small** for bright stars and in crowded fields.
  Add an error floor from repeat scatter. Clean multi-exposure catalogs
  with the number of detections, χ²ν and the scatter of the mean, not with
  single-image fit cuts.
- **Diffraction spikes and saturated cores shred into chains of fake
  sources** that an S/N cut doesn't remove. Flag them with the spike
  angles, a length that grows with √flux, and the on-spike vs off-spike
  density.
- **Forced photometry needs a clean source list.** A merged
  multi-exposure catalog contains split blends that steal flux. Use each
  exposure's own detections, or a clean union of free-fit detections.
- **CrowdPhot**:
  - It can fall back to roman-phot silently, so grep the logs for
    "falling back" and check detection counts.
  - Probe `julia --version`, and stagger array starts: a juliaup update
    race once broke almost every task.
  - Its χ² grows with flux, so cut on χ² relative to the median at that
    magnitude.
  - Its sky follows bright cores, and its errors are 3–5× too small. Use
    it for master lists, not light curves.
  - A multipass `SingularException` is deterministic: rerun with
    `--crowdphot-fit sequential`.

## Sky, background and zeropoints

- **The per-SCA zeropoint pattern came from the flats.** CRDS flats are
  not normalized per SCA, and photom already carries each SCA's level, so
  L2 read too faint by the flat median. A WFI zp-correction table
  (`--zp-correction ECSV`) fixes this per filter and SCA.
  - Apply it to catalogs (`zp_ab += dmag`) and to fluxes, and to each
    input SCA before mosaicking.
  - Catalogs made before and after the table jump by about 0.1 mag. Bring
    them together with `roman-zp-correct`.
  - With an L-flat, apply only the filter level, or the per-SCA step is
    counted twice.
  - Files reprocessed with newer romancal and CRDS need no correction.
    The tools decide per SCA.
- **Don't trend across a reprocessing.** A new romancal or CRDS context
  can move star magnitudes by tenths of a magnitude, mostly per SCA (the
  flats). The repo's zp table and L-flat are skipped per SCA for L2 from
  romancal ≥ 1.2.0 with a new enough CRDS context, so keep one convention
  per catalog.
- **Overlap sky matching needs care.**
  - Per-input offsets chain small biases into ramps or a bowl across the
    mosaic.
  - A free overlap gain absorbs flat errors. Apply the L-flat first,
    anchor the sky, and prefer `--sky overlap` (offsets only).
  - `--sky overlap-gain` needs `--group-by filter`.
- **A point-source flat is not a sky flat**, and an L-flat needs large
  dithers (~100″). Sub-pixel dithers or a single pointing leave the flat
  degenerate, and a held-out-half test can't see that.
- **Self-calibration absorbs extended light** (halos, intracluster light)
  when dithers are smaller than the source, which gives blotchy
  backgrounds. For mosaics that will be differenced, reuse one pattern
  across epochs.
- **Ice on the detectors changes throughput by several percent**, with
  alternating sign between bands. Compare photometry per exposure or day
  and per SCA, not across months. A correction based on the RCS lamps is
  an extrapolation where the LEDs give no constraint (the 645–794 nm gap
  and redward of ~1.7 µm). Drop the first exposure after a slew from
  trends: it has a broader PSF.

## Stacks, mosaics and difference imaging

- **Use one shared grid for every epoch** (`--write-grid`, then
  `--grid-from`), so epoch differences are pixel by pixel. `--write-grid`
  writes only the grid.
- **`--sky overlap` keeps every resampled input on scratch** until the
  solve, which reached hundreds of GB on a large field. For big areas use
  the two-pass form (`--sky-solve-only`, then `--sky-offsets`).
- **The two guide-window corner blocks** (16 × 16 px at detector
  (4060, 12) and (12, 4060)) are flagged only GW_AFFECTED_DATA, and one of
  them holds junk on every SCA. Stacks and mosaics always drop them.
- **Warm pixels make fake slow transients** when a dither pattern repeats
  at one roll. Require the signal on several different detector pixels.
- **Real mosaic differences have far more 5σ peaks than Gaussian noise.**
  Add a noise term proportional to the reference flux, and rescale the
  SNR map by its robust width. Test on real data, not just fakes.
- **A leave-one-out reference made from a short block is a high-pass
  filter.** It erases events longer than the block. References must span
  the whole series. Inject at the pixel level to test completeness.
- **Keep holes as holes.** Interpolating across masked pixels makes fake
  dips. Resampling a feature that is only ~1.4 px wide blurs it by an
  amount that depends on pixel phase.
- **`--stack-dumo` reads partly saturated ramps low.**
- **Aladin Lite ignores image layers with SIP.** Resample to plain TAN
  (roman-zoom does); HiPS layers are fine.
- **roman-trend assumes back-to-back exposures share a pointing.** With
  box dithers its "floor" includes flat errors. With only two visits, use
  `--no-dither-visit-term`.

## Detector effects worth knowing

- **Count-rate non-linearity from lamp-on/lamp-off data is small**, so
  the lamp-off reference dominates the error.
  - Trust the star (aperture) estimator. The pixel estimator also picks
    up pointing and PSF-width changes.
  - Select stars on one lamp-off exposure and subtract the other.
  - Build the lamp pedestal from all dithers in cells, not a low-order
    polynomial.
  - Formal errors understate the real scatter. Quote the
    exposure-to-exposure scatter as statistical and the difference
    between passes as systematic.
  - A flux-scale change and a non-linearity look almost the same in a
    stamp. A good observing design has several lamp levels in one visit,
    bracketing lamp-off exposures, non-monotonic level order and repeat
    visits.
- **Star peaks lose rate at high counts from brighter-fatter, not
  linearity.** The total flux is conserved; apertures of r ≥ 3 px lose
  nothing.
- **Bright stars leave pupil ghosts, persistence and row dips** that
  repeat in undithered exposures. Averaging can't remove them, so mask
  them.
- **Some CRDS references are placeholders.** For example, some flats are
  copies of another filter's, and the pixel-area maps are flat. Check
  `USEAFTER` dates: new in-flight references can be skipped by an older
  date.
- **Check the RCS photodiodes before blaming the lamp.** They are steady
  within an exposure. Steps in the trend can be a switch of electronics
  side or a commanded change of LED current, not ice.

## Batch runs (SLURM, cloud, S3)

- **Use bash.** `sbatch --wrap` runs `sh`, where `source` fails silently,
  and `conda activate` fails in non-interactive shells. Call the
  environment's binaries by full path, or use a bash sbatch file. A broken
  `#SBATCH` line makes SLURM ignore the directives after it.
- **Give jobs the token and the environment explicitly.** Source the env
  file and pass `--export=ALL`. Jobs without a token run anyway and
  silently lose downloads and NEA. The token lives in `~/.mast_token` on a
  shared home, or in `$MAST_API_TOKEN`. `sbatch --export=ALL,VAR=a,b`
  splits at the commas, so set such variables in the shell. An env file
  that exports `PARTITION` overrides one given on the command line.
- **The login node is small.** Run even small checks through the batch
  system. Node `/tmp` is not shared, so keep scripts and logs on shared
  storage.
- **Array limits.** MaxArraySize is often 1001, so chunk at 1000 or
  fewer. Make tasks skip finished work so reruns are cheap. With an
  inventory of several sets, pass `--sets` with `--slurm-array`.
- **Write atomically.**
  - Tasks that share a cache file raced: write to a temporary name and
    rename.
  - Write downloads to `.part` and rename when done.
  - On S3 mounts: `shutil.copy2` fails (use `copyfile`), Mountpoint can't
    rename files, and many writers give "Stale file handle". Write
    locally, then move the finished folder.
- **Don't reinstall or edit a module while queued jobs import it.** After
  adding modules or entry points, refresh the editable install before
  submitting.
- **`roman-phot-batch plan` counts an exposure whose SCAs all failed as
  done.** Use `--reprocess` and check the `_errors.json` files.
- **Dependencies.** `afterok` on a purged job is rejected, and a failed
  dependency leaves jobs pending forever. Check the upstream logs. When
  `sacct` times out, use `scontrol show job`. For a hung job, use
  `srun --jobid=J --overlap` with `/proc/PID/wchan` and `ss -tni`.

## Method

- **Decide with held-out data, not the training fit.** Leave out an
  epoch, SCA or filter. Fix error floors from the full fit.
- **Run null tests**: a window outside the signal, the wrong SCA,
  reversed time. Check vetoes and SNRs on data with no signal: SNRs with
  σ = 2–4 instead of 1, and weights that correlate with the signal, have
  both produced fake detections.
- **Don't normalize a point by a median that includes it.** It makes the
  quoted precision optimistic.
- **Use symmetric outlier rules.** A one-sided negative-flux guard biases
  faint stars against dips.
