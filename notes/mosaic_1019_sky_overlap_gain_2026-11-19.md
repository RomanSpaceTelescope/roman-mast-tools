# roman-mosaic, program 1019, F106 / F158 / F184, `--sky overlap-gain`

Date: 2026-11-19. Requested: one roman-mosaic run per filter for program 01019 with `--sky overlap-gain`.

## What the data look like (`--list`, nothing streamed)

| Filter | Exposures | Pointings | Default grouping (`--group-by dither`) |
|---|---|---|---|
| F106 | 3 (18 SCA files each) | 3, one exposure each | 3 separate mosaics of 1 exposure |
| F158 | 3 | 3, one exposure each | 3 separate mosaics of 1 exposure |
| F184 | 6 | 3, two exposures each | 3 mosaics of 2 exposures |

Consecutive pointings are ~0.39° apart in RA, so neighbouring pointings overlap on the sky.

## Why `--group-by filter`

`--sky overlap-gain` fits offsets from pairs of input SCAs that cover the same sky. With the default dither grouping, each mosaic holds one pointing, and SCAs of one exposure barely overlap, so the solver would find almost no pairs. Grouping by filter puts all pointings of one filter in one mosaic, so the pairs across pointings can be used. This is the same choice as the 1083 example in `docs/reference/stacks-and-mosaics.md`.

## Flow

```
MAST list (program 1019, filter X)
  -> one group per filter (3 pointings)
     -> stream every SCA once, resample onto one grid, sums to memmaps (scratch)
        -> save each SCA window to scratch, keep 8x8-block copy in RAM
           -> sky overlap-gain: pairwise offset + gain, one least-squares solve
              -> add correction from saved windows, write FITS / PNG / tiles
```

## Commands

Environment, as CLAUDE.md requires (run from the repo root):

```bash
cd /home/mrizzo/roman-mast-tools
source ~/env.sh
conda activate roman-mast-tools
export MAST_API_TOKEN="$(cat mast_api_token.txt)"
```

Listing (login node, no pixels):

```bash
roman-mosaic --program 1019 --filter F106 --list
roman-mosaic --program 1019 --filter F158 --list
roman-mosaic --program 1019 --filter F184 --list
```

Submission (one job per filter; `slurm/run_tool.sbatch` header: `--partition=cpun-2xlg`, `--cpus-per-task=8`, `--mem=28G`, `--time=04:00:00`, `--requeue`, log in `slurm/_runs/sbatch/slurm-%j.out`):

```bash
sbatch slurm/run_tool.sbatch roman-mosaic --program 1019 --filter F106 --group-by filter --sky overlap-gain
sbatch slurm/run_tool.sbatch roman-mosaic --program 1019 --filter F158 --group-by filter --sky overlap-gain
sbatch slurm/run_tool.sbatch roman-mosaic --program 1019 --filter F184 --group-by filter --sky overlap-gain
```

## Job log

(filled in below as jobs run)
- 2026-11-19: a first set of three submissions (51328-51330) was made from a shell without `source ~/env.sh` / the token. They were cancelled before running (`scancel`). Lesson: `source ~/env.sh` and export the token in the same command as `sbatch`.
- Resubmitted with `source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"; sbatch ...`:
  - F106: job 51331
  - F158: job 51332
  - F184: job 51333

## Results (all three jobs completed, exit 0)

| Job | Filter | Inputs | Overlap pairs used | Pair diff σ (MAD) before → after, MJy/sr | Offsets rms | Gains rms | Kept as is | Time |
|---|---|---|---|---|---|---|---|---|
| 51331 | F106 | 54 | 94/94 | 0.0276 → 0.00412 | 0.0157 | 0.0276 | 10 | 24.4 min |
| 51332 | F158 | 54 | 94/94 | 0.0239 → 0.0062 | 0.0215 | 0.0354 | 10 | 24.8 min |
| 51333 | F184 | 108 | 430/430 | 0.107 → 0.00599 | 0.057 | 0.0836 | 0 | 36.6 min |

Output grid 38437×22240 px (F106), 38435×22239 px (F158, F184), 568 Mpx covered. 0 inputs left out. Output folders: `/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01019/mosaics/filter_<F>_n<N>/`.

Notes:
- F106 and F158: 10 SCAs of 54 had no usable overlap and were kept without a correction.
- F184: every input had at least one usable overlap.
- Money plots and visual checks of the PNGs are not done yet.
