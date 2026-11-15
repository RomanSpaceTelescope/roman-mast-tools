# SSC prism spectra for ice trending: how to visualise them

Written for: a grad student who will look at many SSC `*_spec.asdf` files over
time (the ice trending) and needs to know how we plan to show them, and what we
built so far. Follows [ssc_spec_findings_2026-11-14.md](ssc_spec_findings_2026-11-14.md).

## 1. The idea in one paragraph

Raw spectra differ mostly because the *stars* differ. The ice changes a star's
spectrum only by a smooth, wavelength-dependent throughput factor (thin-film
interference). So we never trend the raw spectrum. We trend the **ratio to a
reference epoch**, star by star:

    R(s, t, λ) = F(s, t, λ) / F_ref(s, λ)

The star's own SED cancels, and what is left is the instrument change.

    spec.asdf (epoch t) ─► mask-aware extraction ─► common λ grid ─► F[s,t,λ]
                                                                        │
                    reference epoch (before ice, or d = 0 model) ───────┤
                                                                        ▼
                                            R = F / F_ref, divided by its median
                                            over 1.2–1.7 µm (removes flux scale)
                                                                        │
                       median over stars per SCA and epoch, 16–84 % band
                                                                        ▼
                                                              views 1–5 below

## 2. Planned views (not built yet)

| # | View | Why |
|---|---|---|
| 1 | Heatmap per SCA (3×6 grid): x = λ, y = epoch (or fitted ice thickness), colour = median R − 1, shared diverging scale | fringes growing in time show up as bands |
| 2 | Line stack: median R(λ) for one SCA (or the focal plane), coloured by epoch, with the v3 (car-190) film model R_model(λ; d) dashed, residual panel below | the "money plot": data vs model |
| 3 | R vs time at 4–6 wavelengths (0.9, 1.1, 1.4, 1.7 µm), photometric `roman-trend` bands overlaid | spectra and broadband photometry must agree |
| 4 | Small grid: one star over all epochs | tells star-intrinsic from instrument |
| 5 | Focal-plane map of mean \|R − 1\| at the latest epoch | is the ice uniform across SCAs? |

Decisions to settle before building:

- **x-axis**: calendar date is simplest; fitted ice thickness collapses all SCAs onto one curve.
- **Reference epoch**: the last one before the ice grows; if none, the model d = 0. Check the shapes do not depend on this choice.
- **Common grid**: `wav` differs per star (starts anywhere in 7000–9200 Å) and `wav_shift` is missing on some records, so resample every spectrum onto one grid.
- **Matching stars between epochs**: by Gaia `source_id`, and check the star lands on the same SCA.
- **Build order**: table build on SLURM (all epochs → one NPZ `F[s,t,λ]`), ratios on the login node, then plots.

## 3. What was built now: mask-aware extraction + one diversity plot

### 3.1 Why re-extract

The SSC `flux` array has problems that would poison any ratio:

- single-row spikes (up to ±20, or ~20 000 for the F158 9.5 star);
- rows set to exactly 0 with `err == 0`;
- a flat floor (~5) off the trace;
- `dq` is 1.0 on every row, so it cannot be used to cut anything.

The file also carries the 2-D cutout (`spec2d`, rows = wavelength, columns =
cross-dispersion pixels) and a boolean `mask` (True = good). The masked pixels
are the information the 1-D `flux` ignores.

### 3.2 The extraction (`extract_masked` in `roman_ssc_spec.py`)

Per row *w* of the cutout, with the cross-dispersion profile *P(x)* normalised
to sum to 1 and mask *M*:

    f(w) = Σ_x M·P·d  /  Σ_x M·P²

A plain sum over the row would lose the light that fell on a masked pixel and
make the flux dip in those rows. The profile-weighted form uses the good pixels
only and rescales for the missing ones.

    spec2d, mask ─► P(x) = median of row-normalised good rows (brightest 50 %)
                       │
                       ▼
                   fit f(w) with good pixels only ◄────────────┐
                       │                                        │
                       ▼                                        │ 3 iterations
                   residual r = d − f·P ; σ = 1.4826·MAD(r)     │
                       │                                        │
                       ▼                                        │
                   mask pixels with |r| > 5σ (cosmic rays) ─────┘
                       │
                       ▼
                   err(w) = σ / sqrt(Σ M·P²) ;  NaN if < 3 good pixels or SSC err == 0

Caveat: `spec2d` is in detector counts, while the SSC `flux` is calibrated. For
a few stars, SSC flux / our flux is a smooth curve (rising roughly ×3 from
0.9 to 1.5 µm) with ≈ ±30 % scatter between stars (check plot
`_scratch/ssc_spec/ratio.png`). So the calibrated product is

    flux_cal = f × running_median_31rows(SSC flux / f)

i.e. we borrow the SSC response *smoothly* (31-row running median), so none of
the SSC's pixel-level spikes or zero rows enter. Rows not above the faint-end
floor (10th percentile + 3σ) are set to NaN. Open: the profile ignores that the
profile width changes with wavelength; a per-row-block profile would be better.

![check](../_scratch/ssc_spec/extract_check.png)

Left in that figure: SSC flux (blue) vs our *counts* (orange) for six stars on
wfi01; the shape differs by the response, as expected. Our curves have no
spikes, and the SSC spikes at F158 18.3 and 18.8 are gone.

### 3.3 The diversity plot

One figure, all stars in the file. Each spectrum: `flux_cal` binned to 300 bins
over the prism band 0.75–1.8 µm, divided by its own median in 1.2–1.7 µm, drawn as a thin line
coloured by catalogue magnitude (faint on top of bright is reversed so bright
ones sit on top). Black line = median over all spectra, grey band = 16–84 %.
A strip below counts valid spectra per bin.

Command (SLURM job 47146, login-node-free, 2 CPUs, 16 GB, 1 h, partition
`cpun-2xlg`; 1258 spectra, mostly I/O from the 1.2 GB asdf):

    sbatch -J ssc-div --partition=cpun-2xlg --cpus-per-task=2 --mem=16G --time=01:00:00 \
      -o _scratch/ssc_spec/div_%j.out --wrap \
      "source ~/env.sh; conda activate roman-mast-tools; cd ~/roman-mast-tools; \
       roman-ssc-spec com-dev/CAR-192.1/r0104201001001001001_0001_spec.asdf \
         --diversity notes/figures/ssc_spec_diversity_CAR-192.1.png \
         --diversity-npz _scratch/ssc_spec/diversity_stack.npz"

The NPZ (`wav`, `flux`, `mag`, `obj_id`, `det`, `n_clipped`) is the seed of the
table that the trending needs (section 1).

Job history: 47146 sat pending on the full `cpun-2xlg` partition and was
cancelled; the same command ran as **job 47165 on `cpu-lg`** (`--partition=cpu-lg`,
otherwise identical) and finished in a few minutes.

### 3.4 Result

Restricted to the prism band **0.75–1.8 µm** (the part beyond ~1.8 µm is
off-band noise and is no longer drawn). Rerun as SLURM job 47166 (`cpu-lg`,
same command as above with the new default range; 300 bins).

![diversity](figures/ssc_spec_diversity_CAR-192.1.png)

- **961 of 1258 spectra** survive (≥ 20 valid rows, positive normalisation);
  297 are dropped. Not yet broken down by cause.
- **Shape**: the median rises from ~0.3 at 0.75 µm to a plateau at 1.2–1.65 µm
  and rolls off from 1.65 to 1.8 µm. On the plateau the 16–84 % band is
  only about ±10 % wide, so stars are spectrally similar there and a ratio to a
  reference epoch should show a few-percent ice change.
- **Blue end (< 1.15 µm)**: spikes and a ×2–3 spread among faint stars. The
  calibration borrowed from the SSC is weakest here (SSC/counts differs ±30 %
  star to star). Below ~0.78 µm the median drops steeply: the band edge.
- **N valid falls from ~900 at 0.8 µm to ~200 at 1.6 µm.** Spot check on 40
  wfi01 stars: 92 % of in-band rows survive, but some grids start at 15 000 Å
  (cutout truncated at the detector edge). Whether the faint-end floor cut
  (10th percentile + 3σ) removes good red rows is **not checked**; unexplained.
- Colour (magnitude) shows no obvious spectral trend; bright stars are cleaner.

## 4. Open items

- Confirm the profile model against the SSC extraction (same star, same rows) with the SSC team.
- Wavelength-dependent profile; per-pixel variance instead of one σ per star.
- The ratio plot assumes SSC calibration is epoch-independent; if it is re-derived each epoch the ratio R mixes ice and calibration changes. Ask.
- Build views 1–5 once there are ≥ 2 epochs.
