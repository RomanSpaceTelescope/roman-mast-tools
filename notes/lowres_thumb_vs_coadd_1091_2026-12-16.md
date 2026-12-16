# Low-res images of L3 skycells: MAST thumbnail vs minimally streamed coadd (PID 1091, plan 1, pass 4) — 2026-12-16

**Question.** `make_lowres_images.py` builds ~1″/px images from MAST L3 skycell coadds. What is the least data
we can move? We compare two "low-data" routes on every F106 skycell of PID 1091, execution plan 01, pass 004
(file sets `r01091_p_v01004*_f106`):

| route | what is fetched | values |
|---|---|---|
| **thumb** | `<fileset>_thumb.png` (256×256 RGBA, anonymous `retrieve_product`) | display grey levels only |
| **stream** | YAML tree + the `data` block of `<fileset>_coadd.asdf`, by HTTP range requests (fsspec, 64 kB blocks) | calibrated MJy/sr, block-mean 18×18 → 0.99″/px |

## Finding before the run: coadd blocks are lz4-compressed

The strided-row idea (read 1 row in f) needs an uncompressed block. Block headers of one coadd
(`r01091_p_v01004001001001_149p03x27y42_f213`):

| block | array | compression | on disk | raw |
|---|---|---|---|---|
| 0 | data | lz4 | 4.16 MB | 100 MB |
| 1 | weight | lz4 | 4.16 MB | 100 MB |
| 2 | context | lz4 | 0.41 MB | 100 MB |
| 3 | err | lz4 | 4.16 MB | 100 MB |
| 4,5 | var_rnoise, var_poisson | lz4 | 4.16 MB each | 100 MB each |

So no random row access: the minimum for real values is **the tree + all of block 0**, which is what asdf's lazy
load already reads through a range-request file object, provided the fsspec block size is small (64 kB instead of
the 4 MB in `make_lowres_images.py`, which over-reads into block 1). Measured: 4.34 MB read of a 21.4 MB file.

## Flow

```mermaid
flowchart LR
  Q[MAST query_criteria<br/>PID 1091 L3 rows] --> S[keep r01091_p_v01004*_f106]
  S --> T[GET _thumb.png<br/>~10-120 kB]
  S --> U[retrieve_product → pre-signed S3 URL]
  U --> R[fsspec range reads:<br/>YAML tree + block 0 lz4]
  R --> B[lowres: zeros→NaN, 18×18 nanmean, reduced TAN WCS]
  T --> G[grey = mean RGB, edge white→NaN,<br/>flip rows, WCS = skycell WCS × 5000/256]
  B --> M[reproject_and_coadd 1.1″/px]
  G --> M
  M --> F[figures + FITS]
```

## Commands

```bash
cd ~/roman-mast-tools; source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
O=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01091/analysis/lowres_thumb_vs_coadd
P=~/.conda/envs/roman-mast-tools/bin/python
# smoke test on the login node (3 skycells)
$P scripts/lowres1091/thumb_vs_coadd.py fetch --out /tmp/lr1091test --limit 3 --threads 3
# full pass (cpu-lg has 16 CPUs per node; 32 I/O threads)
sbatch -p cpu-lg -N1 --ntasks=1 --cpus-per-task=16 -t 3:00:00 -J lr1091 -o _runs/lr1091_%j.out \
  --wrap "cd $PWD && $P scripts/lowres1091/thumb_vs_coadd.py fetch --out $O --threads 32 && \
          $P scripts/lowres1091/thumb_vs_coadd.py plot --out $O --figdir notes/figures/lowres1091"
```
Job 94971. Script: `scripts/lowres1091/thumb_vs_coadd.py`.

## Smoke test (3 skycells)

| skycell | thumb | coadd read | coadd file | stream time |
|---|---|---|---|---|
| 27y42 | 9.2 kB | 4.3 MB | 21.4 MB | 6.9 s |
| 27y44 | 27 kB | 13.8 MB | 68.5 MB | 10.9 s |
| 27y43 | 121 kB | 61.5 MB | 307 MB | 31.5 s |

The read is always ≈ 20 % of the file (data is 1 of 6 similar blocks); thumbs are ≈ 1/500 of the streamed bytes.
Thumbnail orientation: PNG row 0 is the **top**; flipped to FITS order the grey level correlates with asinh(coadd)
at r ≈ 0.40, un-flipped r ≈ 0.

## Results

(filled in after job 94971)
