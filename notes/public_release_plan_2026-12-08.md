# Plan: make roman-mast-tools ready for public release (2026-12-08)

Status: **proposal, nothing changed yet.** This note says what was measured, what to do, in which order, and how we will know it worked.

## 0. What the repo looks like today (measured)

Commands run from the repo root (login node, read-only):

```bash
git ls-files | wc -l                                   # 1096 tracked files
git ls-files | awk -F/ '{print $1}' | sort | uniq -c   # files per top-level dir
du -sh .git                                            # 311 MB history
git check-ignore -v mast_api_token.txt                 # ignored (.gitignore:4) - good
grep -rlE '/mnt/smdc|/home/mrizzo|rrn-ops' --include=*.{py,md,sh,ini} . | wc -l   # 344 files
```

| Finding | Number | Why it matters for release |
|---|---|---|
| Tracked files | 1096 | `notes/` 381, `scripts/` 190, `m13/` 107, `notebooks/` 106: most are internal analysis, not the tool |
| `.git` size | 311 MB | Large blobs, e.g. `notebooks/crowdphot_toy/**/*.f32` (4 × 65 MB), GIFs, `.csv.gz`, a 5 MB `.ipynb` |
| Files with internal paths | 344 | `/mnt/smdc-rom-com-ops/...`, `/home/mrizzo` break for outside users and expose infrastructure |
| Repo root | ~150 entries | `slurm-*.out`, `*_summary.csv`, PNGs, `plot_bkg_vs_zodi 2.py` (copy with a space in the name), `temp_*`, `com-dev`, `.tex` |
| Tests | 6 files in `tests/` | Most of the ~80 modules have no tests; no CI |
| Token | `mast_api_token.txt` is ignored | Still check the **history** in case it was ever committed |

## 1. Overall flow

```mermaid
flowchart TD
    A[Phase 1: Audit<br/>secrets, data, paths, licences] --> B{Blockers?}
    B -- secrets in history --> C[Rotate token, then rewrite history<br/>or start fresh public repo]
    B -- none --> D
    C --> D[Phase 2: Split repo<br/>tool vs internal analysis]
    D --> E[Phase 3: Code clean-up<br/>paths, config, packaging, dead code]
    E --> F[Phase 4: Tests + CI<br/>unit + smoke + offline fixtures]
    F --> G[Phase 5: Audit and run example workflows<br/>docs/workflows/* on SLURM]
    G --> H{All workflows pass?}
    H -- no --> E
    H -- yes --> I[Phase 6: Docs, licence, release<br/>tag v1.0, PyPI/Zenodo DOI]
```

## 2. Phases

### Phase 1: Audit (read-only, ~1 day)
1. **Secrets in history**: `gitleaks detect` (or `trufflehog git file://.`) over the whole history; also `git log --all -p -S 'MAST_API' | head` and a grep for AWS keys / S3 bucket names. If anything turns up: rotate the MAST token first.
2. **Data rules**: list everything derived from flight data (`notes/figures/`, `calib/`, CSVs, `m13/`, `masks/`, ice bundles from CAR-190/201, `rges-pit/`). Agree with the project on what can be public **before** release (commissioning data/results may still be embargoed; this part is not a technical decision).
3. **Third-party code**: `rst1pass.2026.11.04A/` (Fortran), `julia/` (CrowdPhot.jl), `scripts_stpsf/`, the Roman logo in `roman_logo.py`: check each licence and whether we may redistribute it.
4. **Inventory script**: write `scripts/release/audit.py`, which prints per path: tracked?, size, has internal paths?, imported by a module? Its output drives Phase 2.

### Phase 2: Split the repo (~1–2 days)
Recommendation: **a new public repo built from a filtered copy**, not a history rewrite of this one. It is cleaner, drops the 311 MB history and any leaked secret in one step, and the internal repo keeps running (the watch cycles run the working tree, see CLAUDE.md).

| Keep in the public repo | Move to a private `roman-mast-tools-internal` repo (or leave out) |
|---|---|
| `roman_*.py`, `photometry.py`, `pyproject.toml`, `environment.yml` | `notes/`, `m13/`, `explore/`, `_runs*`, `_scratch/`, `plans/`, `Slurm-jobs/` |
| `docs/` (after scrubbing), `slurm/` (made generic) | per-program results (`01043_*`, `aggregated_*`, PNGs, `*.out`, logs) |
| `tests/` + small fixtures | `notebooks/crowdphot_toy` binaries, most `scripts/<topic>/` |
| `calib/` tables only if approved in Phase 1 | `.claude/` issue-queue skills, `CLAUDE.md` (internal workflow) |
| a few curated `notebooks/` (tutorial) | `MAST_INT_WORKAROUND.md`, `com-dev`, `.tex`, `temp_*` |

Root-level one-off scripts (`plot_*.py`, `ice_plot.py`, `aggregate_summaries.py`, ...): fold into a module, or move to `scripts/legacy/`, or drop.

### Phase 3: Code clean-up (~3–5 days)
1. **Paths**: replace every hardcoded path with `config.ini` / an env var / a CLI argument; ship `config.ini.example` with a local default (`./roman_out`). Make S3 optional.
2. **Site-specific settings**: partitions (`cpun-2xlg`, `mem-big-st`), `~/env.sh`, `/dev/shm` → sbatch templates with placeholders + `slurm/README.md`.
3. **Packaging**: check `py-modules` against the files we keep, declare optional extras (`[crowd]` Julia, `[ice]`, `[telem]`, `[zoom]`), pin minimum versions (romancal, roman_datamodels, asdf, crds). Think about a later move to a real `src/roman_mast_tools/` package (not required for v1).
4. **Dead code**: `vulture` + "which console scripts appear in docs/cmdlog" → remove or flag experimental. Mark internal-only CLIs (watch, issue queue) as removed or private.
5. **Lint/format**: `ruff check --fix`, `ruff format` in one commit only (keeps blame readable).
6. **Credentials**: the token only from `MAST_API_TOKEN` / keyring; clear error message; never written to logs (check that `roman_cmdlog` does not log `--api-token`).

### Phase 4: Tests + CI (~3 days)
- **Tier 0 (every push, GitHub Actions, no network)**: `pip install -e .`, every console script `--help` runs (catches import errors in ~80 modules), existing 6 unit tests, new unit tests for pure functions (visit-id parsing, zp table, WCS, aperture photometry on a synthetic image).
- **Tier 1 (nightly, network, token as CI secret)**: MAST search + stream one SCA of one public exposure; `roman-phot` on 1 SCA; compare the catalogue to a stored reference (number of stars, median mag ± 0.01).
- **Fixtures**: a ~5 MB cut-down `*_cal.asdf` made with `roman_datamodels` (synthetic stars), so Tier 0 can run `roman-phot --l2-dir` offline.

### Phase 5: Audit and test the example workflows (~3–4 days, SLURM)
Workflows: `docs/workflows/` 1062, 1043, 1084, 1024, ice monitor, plus every command block in `README.md` and `docs/reference/*.md`.

```mermaid
flowchart LR
    W[docs/*.md] --> X[extract fenced bash blocks<br/>scripts/release/extract_cmds.py]
    X --> Y[one sbatch job per workflow<br/>fresh conda env, fresh output root]
    Y --> Z[compare outputs vs doc<br/>files exist, numbers in text, figures]
    Z --> R[report table: pass / doc wrong / code broken]
```

1. **Extract**: a script pulls every fenced `bash` block from the docs into a numbered shell file per workflow, so the test runs exactly what the reader sees.
2. **Clean environment**: new conda env from `environment.yml` + `pip install .` (not `-e`), new output root, `HOME`-independent, so internal paths or files left on our disk cannot help.
3. **Run on SLURM**, e.g.
   ```bash
   cd ~/roman-mast-tools && source ~/env.sh && export MAST_API_TOKEN="$(cat mast_api_token.txt)"
   sbatch --job-name=wf-1062 --partition=$PARTITION --ntasks=1 --cpus-per-task=16 \
          --mem=64G --time=04:00:00 --output=_runs/release/wf-1062-%j.out \
          scripts/release/run_workflow.sh docs/workflows/1062.md
   ```
   (`--ntasks=1` on purpose, see the `--exclusive` trap in CLAUDE.md.)
4. **Check** each one: exit code, expected files, numbers quoted in the doc (within tolerance), figures look like the doc figures (put side by side in a report page). Record time, memory (`sacct -j <id> --format=Elapsed,MaxRSS`) and download size: these go into the docs' "Things to know".
5. **Public data**: each workflow must use data that outside users can get (public MAST products). Replace or drop the ones that cannot.
6. **Money plot** for the release note: a grid (workflow × step) coloured pass/doc-fix/code-fix, before and after.

### Phase 6: Docs, licence, release (~2 days)
- README for outside users: what it is, install (`pip`/conda), token setup, a 5-minute quick start on one public exposure, tools table, citation.
- Check `LICENSE.md`/`NOTICE.md` (is it an approved open-source licence? NASA/STScI release approval if needed), add `CITATION.cff`, `CONTRIBUTING.md`, `CHANGELOG.md`, issue templates.
- Remove agent-specific files (`CLAUDE.md`, `.claude/`) from the public tree, or keep a neutral `AGENTS.md`.
- Tag `v1.0.0`, GitHub release, Zenodo DOI; PyPI later, when the package layout is stable.

## 3. Decisions needed from you / the project
1. What science products (calib tables, ice models, figures, commissioning results) are allowed to be public, and when?
2. New public repo (recommended) vs. cleaning this one in place?
3. Licence and institutional release approval.
4. Which tools are in scope for v1 (suggestion: data access, fits/stack/mosaic, roman-phot, telemetry; ice/LOLO/CrowdPhot as "experimental").

## 4. Rough effort
~2–3 weeks of work in total; Phase 5 is the longest in wall-clock time (SLURM runs + fixing the docs).
