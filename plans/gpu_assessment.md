# Which tools would benefit from GPU nodes? (issue #114)

Short answer: **not much today.** Most of the repo's run time goes to
three things a GPU can't speed up: waiting on MAST downloads, writing files,
and Python loops over individual sources. The parts a GPU would speed up
(large-image filters, interpolation, FFTs) make up 15–35 % of the compute
on a typical field and about 5 % on a crowded one. Cheaper CPU fixes are
available for a similar share. GPU work becomes worth doing only after the
per-source loops are rewritten as batched array code, and that rewrite
speeds up the CPU nodes too.

All numbers below come from real MAST data on the 10-core / 7.8 GB dev
container (one process, cProfile), plus the `*_timing.json` files of 345
SCAs that earlier roman-phot runs left behind (1043 and 1062, plus single
SCAs of 1022, 1031 and 1055).

## 1. Where the time goes now

### roman-phot (the tool that runs on every exposure)

Per-SCA wall time, median of 345 SCAs (one core each): **44 s**, p90 53 s.

| stage | median s | share of all SCA time | what it is |
|---|---:|---:|---|
| stream | 12.8 | 30 % | MAST signed URL + download + ASDF decompress |
| ext_screen | 8.6 | 16 % | per-source pair fits (scipy `least_squares`) |
| background | 7.2 | 16 % | iterative `Background2D`, mask dilation |
| epsf | 5.1 | 12 % | photutils `extract_stars` + `EPSFBuilder` |
| detect + psf_redetect | 3.1 | 8 % | segmentation, deblending, per-island detection |
| everything else | ~7 | ~18 % | morphology, FWHM fits, photometry, … |

Function-level profiles of one SCA each:

| | 1043 EP3 F062 SCA 10 (typical, 2k point sources) | 1055 SCA 2 F146 (M13 core, 103k point sources) |
|---|---:|---:|
| total | 60.6 s | 346 s |
| network wait / decompress | 16.4 s (27 %) | 14.3 s (4 %) |
| whole-image scipy.ndimage kernels (zoom, dilation, convolution, filters) | 12.7 s (21 %) | 13.7 s (4 %) |
| numpy sorts / partitions / reductions | 5.6 s (9 %) | 43.4 s (13 %, mostly per-source argsorts) |
| Python + small-array work (per-source loops) | 25.9 s (43 %) | 274.8 s (79 %) |

The biggest single items:

| item | 1043 | M13 | GPU? |
|---|---:|---:|---|
| `Background2D` box statistics + map interpolation (`zoom`), 13 maps | 10.4 s | 12.1 s | yes, drop-in (cupyx) |
| `binary_dilation` (143 calls) | 5.2 s | 3.0 s | yes, drop-in |
| scipy `least_squares` (ext_screen pair test, PSF FWHM) | 5.1 s / 1570 fits | 76 s / 16.7k fits | only after batching |
| `deblend_sources` (watershed per segment) | 1.7 s | 76 s / 38k segments | no (per-segment Python) |
| photutils per-island `_detect_sources` | 4.6 s | 35 s / 1.2M calls | no |
| aperture stats (per-source cutouts) | 1.0 s | 33 s | only after batching |
| `halo_radius` per bright star | 0.3 s | 29 s | only after batching |
| `extract_stars` weight conversion (photutils) | 4.2 s | 4.1 s | no: a CPU bug, see §4 |

What follows:

- **Typical fields:** a perfect GPU port of every whole-image kernel saves at
  most about 15 s of ~44 s compute, about 25 % of the wall time. Of that,
  `bkg_map` (13 s) is a second background fit that `--share-bkg` already
  avoids on the CPU.
- **Crowded fields (M13, LMC, bulge):** the time is in hundreds of
  thousands of tiny Python calls (one per source, island or segment). A GPU
  does nothing for these as written. Copying data to the GPU per call
  would make them slower.

### roman-mosaic / roman-fits --stack

1084 pass 2 F158, 12 exposures, 215 SCAs: 31.8 min wall time, with **5.2 s
of processing per SCA** (18.6 min of the total, done serially in the main
process while 3 threads download). Profile of a 2-exposure × 6-SCA run
(151 s):

| item | s | GPU? |
|---|---:|---|
| waiting for downloads | 55 | no |
| MAST query | 14 | no |
| writing FITS tiles | 26 | no (disk) |
| resampling (`map_coordinates`, 4 per pair) | 16 of 21 | yes, drop-in |
| registration (phase correlation + clipping) | 7.5 of 15.5 | yes (FFT, clip) |
| memmap accumulate | 6.7 | no (disk) |

A GPU could take roughly 2 of the 5.2 s per SCA. The same 40 % could come
from processing two or three SCAs in parallel on the CPU (the downloads
are already threaded).

### The other tools

| tool | what limits it | GPU? |
|---|---|---|
| roman-l1-batch (romancal `ExposurePipeline`) | memory (32 GB/task), C ramp fitting in stcal | no: romancal/stcal have no GPU path |
| roman-epsf-lib build | photutils `EPSFBuilder`, 20–35 s per filter+SCA, already parallel | only by rewriting EPSFBuilder |
| roman-zoo-force, roman-color, roman-fits `--to fits` | MAST download (~5 s signed URL + download per file) | no |
| roman-catalog, -catalog-plots, -trend, -ext-vet, -sky | pandas + KD-trees on CSVs, seconds to minutes | no |
| roman-zoom | JPEG encoding (512 Mpx in 18 s) | no |
| roman-zodi, roman-rbt | small grids, < 1 s per exposure | no |
| roman-telem, roman-telem-ice | MAST EDB queries | no |

Two tools in open PRs would suit a GPU better than anything on master:
sub-pixel drizzle (PR #87: a scatter-add over every input pixel) and the
per-pixel CRNL fits in roman-lolo (PR #111: millions of independent small
fits). Revisit both once merged.

## 2. Does a GPU node pay for itself?

AWS us-east-1 on-demand prices (mid-2026):

| node | vCPU | RAM | GPU | $/h |
|---|---:|---:|---|---:|
| c7i.4xlarge | 16 | 32 GB | — | 0.71 |
| r7i.4xlarge | 16 | 128 GB | — | 1.06 |
| g4dn.4xlarge | 16 | 64 GB | T4 16 GB | 1.20 |
| g6.4xlarge | 16 | 64 GB | L4 24 GB | 1.32 |

roman-phot packs about one worker per 3 GB (`slurm/README.md`). A
16-vCPU node is limited by its cores once it has 48 GB or more, so a
g4dn.4xlarge and an r7i.4xlarge run the same number of workers. Downloads
don't use the CPU, so what sets throughput is CPU-seconds per SCA: about
31 s in the 345-SCA set (44 s minus 13 s of streaming), or about 44 s with
the background map now on by default. With every whole-image kernel moved
to the GPU at zero cost and 16 workers sharing one T4, the best case for
typical fields is about a third fewer CPU-seconds: **~1.5× the throughput
for 1.1× the price of r7i**. Crowded fields gain about 5 %. The CPU fixes
in §4 reach a similar 1.3–1.5× on typical fields and much more on crowded
ones, with no new hardware.

Unknowns that could make it worse: 16 processes sharing one GPU (each
CUDA context takes a few hundred MB of GPU memory, and kernels queue),
host↔GPU copies (tens of ms per SCA, measured by `scripts/gpu_bench.py`),
and installing CUDA and cupy on the cluster image.

## 3. What a GPU port would take

If the GPU nodes are free to use, here is the order that gives the most
for the least work:

1. **roman-mosaic / roman-stack resampling and registration.** One
   function each (`roman_stack._resample`, `_phase_shift`). Swap
   `scipy.ndimage.map_coordinates` and the FFT for `cupyx` / `cupy.fft`
   behind a `--gpu` flag. Inputs are already one SCA at a time. ~1 day,
   saves ~2 s per SCA.
2. **roman-phot background stage** (`fit_background_iterative`,
   `build_masks_and_background`, `background_map_one_sca`). Replace
   photutils `Background2D` with our own box sigma-clip + median filter +
   spline zoom (cupy has all three), and run dilation and labelling on the
   GPU. 2–4 days. Results will differ from photutils slightly (its
   SExtractor estimator and mesh exclusion rules must be copied exactly),
   so it would be opt-in and checked against CPU catalogs.
3. **Batched per-source fits** (ext_screen pair test, PSF FWHM, bright-star
   halo radius, aperture stats). Rewrite each as one array operation over
   all stamps: N × 15 × 15 stacks, analytic Jacobians, a fixed number of
   Gauss-Newton steps. **Do this on the CPU first** with numpy: most of the
   gain comes from removing 10⁵–10⁶ Python calls, and it fixes crowded
   fields on today's nodes. The same code then runs on cupy with an
   `xp = cupy` switch. 1–2 weeks, plus a science check: fit results move at
   the tolerance level, so catalogs must be compared on 1043, 1062 and M13.
4. Not worth porting: deblending (photutils/skimage watershed per segment)
   and streaming.

General costs of any GPU path:

- `cupy` becomes an optional extra (`pip install roman-mast-tools[gpu]`,
  `cupy-cuda12x`); the CPU path stays the default and the one tests run.
- An `xp` (numpy/cupy) switch threaded through the touched functions;
  arrays copied to the GPU once per SCA, not per call.
- SLURM: `--gres=gpu:1` in the sbatch scripts, and a per-node limit on
  workers sharing one GPU.
- Validation on real exposures, as with every speed-up so far: catalogs
  equal to CPU within float tolerance (`rtol` ~1e-6 for float32 kernels).

## 4. Cheaper CPU wins found along the way

| fix | saves (typical SCA) | changes results? |
|---|---|---|
| `--share-bkg` on by default (bkg_map reuses the photometry background fit) | ~12 s of 60 s | slightly (mask bits differ); an open decision since PR #8 |
| `roman_epsf`: photutils `extract_stars` converts the whole-SCA uncertainty again for every star (100 × 42 ms). Cut the stamps ourselves or report it upstream | ~4 s | no |
| batched per-source fits (§3 item 3), CPU version | most of ~5 s typical; most of the ~140 s of fits, aperture stats and halo radii in M13 | at tolerance level |
| roman-mosaic: process 2–3 SCAs in parallel instead of serially in the main process | ~40 % of mosaic wall time | no |

## 5. Measuring on the GPU node

`scripts/gpu_bench.py` runs the kernels above on one synthetic 4088² SCA
with numpy/scipy and with cupy, and checks that the outputs agree:

```bash
pip install cupy-cuda12x                  # match the node's CUDA version
python scripts/gpu_bench.py --csv gpu_bench.csv
```

The CPU baseline on the dev container (one core) is below. The GPU column
is still to be measured.

| kernel | CPU s | used by |
|---|---:|---|
| box_stats (128-px boxes, 5 clip iterations) | 1.08 | roman-phot background |
| bkg_interp (cubic zoom 32² → 4088²) | 0.45 | roman-phot background map |
| dilate (10 iterations) | 0.10 | roman-phot masks |
| convolve (separable 17-tap) | 0.28 | roman-phot detection |
| label | 0.03 | roman-phot segmentation |
| uniform (21×21) | 0.17 | Moran's I, crowding maps |
| resample (bilinear `map_coordinates`) | 0.22 | roman-stack / roman-mosaic |
| phase_corr (16 × 1024² FFT pairs) | 0.81 | roman-stack / roman-mosaic |

If the GPU column comes back at 10–50× (typical for these kernels on a
T4), the estimates in §2 hold. They already assume the GPU time is close to
zero.
