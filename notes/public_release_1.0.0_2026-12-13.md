# Public release 1.0.0 (branch `public`) — work log, 2026-12-13

Goal: publish a production branch `public` (tag `v1.0.0`) in the same repo,
built from `issue-241` (slim, token-optional tree, modules in `src/`), plus
issues 242 and 243, a working pixel-area map (PAM) for point sources, and
examples moved from program 1062 to 1059 (Carina). `master` stays the
development branch; the history of `public` includes master's (accepted).

```
master (development, private notes/scripts) ── unchanged, keep working here
   │
   └─ origin/issue-241 ─► release/public-prep  (.claude/worktrees/public-prep)
                             ├─ cherry-pick 242  (L4 catalogs in <exp>/l4/)
                             ├─ cherry-pick 243  (roman-l4 stats) ×4 commits
                             ├─ PAM for point sources (on by default)
                             ├─ 1062 → 1059 in docs/examples       (todo)
                             ├─ clean-up scan, version 1.0.0       (todo)
                             ▼
                          origin/public  + tag v1.0.0              (todo)
                          then GitHub default branch → public (by the user)
```

## 1. Worktree

```bash
git fetch origin
git worktree add .claude/worktrees/public-prep origin/issue-241 -b release/public-prep
```

## 2. Port 242 and 243

Both branches were made from `master` (modules at the top level), not from
241 (modules in `src/`). Git's rename detection carried most hunks into `src/`.

| commit | what | conflict | resolution |
| --- | --- | --- | --- |
| 4a486aa (242) | L4 catalogs in `<exp>/l4/` (reads old `<exp>/l2/` too) | docstring in `src/roman_phot.py`; `scripts/vega1085/platescale.py` not on 241 | took 242's text minus "no token" (241 made it optional); dropped the script |
| 541988a (243) | `roman-l4 stats` | `CLAUDE.md` file map, `pyproject.toml` py-modules | kept 241's `src/` layout, added `roman_l4_stats`; `git mv roman_l4_stats.py src/` |
| 6ee910b, 94afa1f, f0fcf01 (243) | PAM check in stats, 1043 docs | none | — |

## 3. Tests — and two traps

```bash
# full suite incl. real-data (network) tests, on SLURM
sbatch --partition=cpun-2xlg  release_1.0.0/tests/run_tests.sbatch
#   --ntasks=1 --cpus-per-task=8 --mem=32G --time=02:00:00
#   body: source ~/env.sh; export PYTHONPATH=<worktree>/src; python -m pytest -q -rs tests
```

Job 91862: **165 passed, 0 failed, 8.5 min.**

Traps found on the way:
- **Network tests on the login node** (`@pytest.mark.network`, added in 241)
  download real MAST/EDB data and sat idle for 12+ min. Run them via SLURM,
  or use `pytest --offline` locally.
- **The shared conda env has an editable install of `master`.** A test that
  starts `python -c "import roman_mast"` without the conftest's `PYTHONPATH`
  runs master's code: `test_roman_token` failed with "unrecognized
  `--check-token`". Always set `PYTHONPATH=<worktree>/src` (and call
  modules, not the `roman-*` entry points) when running the release branch.
- **Without `source ~/env.sh`** STPSF finds its 2.2.0 data (2.3.0 needed) and
  every SCA's photometry fails; roman-phot still exits 0, so the test fails
  later on a missing `point_sources.csv`.

## 4. PAM for point sources (on by default)

What was wrong: `apply_pam_and_get_zeropoint` could multiply the image by the
CRDS `area` map, but roman-phot only ever called it for the zeropoint
(`need_arrays=False`), so the PAM was never applied and `--no-pam` did
nothing. Issue 243 showed what that costs: the pixel area runs 0.979–1.019 of
nominal over an SCA, so roman-phot vs MAST L4 changes by ~25 mmag from bottom
to top of every SCA.

Physics: an L2 pixel holds surface brightness (MJy/sr). roman-phot sums a
star's pixels and converts with the *nominal* pixel area Ω₀ (in the
zeropoint). The true flux is Σ SBᵢ Ωᵢ ≈ Ω(x★, y★) Σ SBᵢ, so

    flux_true = flux × pam,   pam = Ω(x★, y★) / Ω₀,   mag_true = mag − 2.5 log10(pam)

```
_phot_sca_core (per SCA)
  ├─ standard / crowdphot / legacy photometry → point table, bright stars
  ├─ WFI zp correction (per SCA constant)
  └─ _apply_point_source_pam            ← new, after every path
        Ω(x,y): exposure SIP WCS, cross product of the pixel's edge
                directions on the unit sphere (wcs_pixel_area_sr)
        pam = Ω/Ω₀ (Ω₀ = meta.photometry.pixel_area); 1 if no WCS
        every flux* column × pam, every mag* (not *_err) − 2.5 log10 pam
        new column `pam`; skipped for --mosaic-dir tiles and extended sources
```

`roman-l4 stats` now sees the `pam` column and does not fit its own
correction a second time.

Unit tests (`tests/test_point_source_pam.py`, 4): TAN WCS gives Ω = Ω₀ to
1e-6; a SIP `A_2_0` stretch gives the analytic 1 + 2a·u; no WCS → 1; columns
scaled, errors kept, `apply_pam=False` leaves everything alone.

### Real-data check (job 91915)

```bash
# array task 0 = pam (default), 1 = --no-pam; ROMAN_PHOT_OUTPUT_ROOT=release_1.0.0/pam_check/<mode>
sbatch --partition=cpun-2xlg pam_check.sbatch
#   --array=0-1 --ntasks=1 --cpus-per-task=8 --mem=64G --time=03:00:00
python -c 'import roman_phot; roman_phot.main()' --program 1043 --execution-plan 6 --pass 1 \
    --exposures 2,3 --scas 1,10,15 --no-zoo --no-rbt --workers 4 [--no-pam]
python -c 'import roman_l4; roman_l4.main()' stats $ROMAN_PHOT_OUTPUT_ROOT/01043
```

Expectation from 243: cell spread within an SCA (aperture) 6.5–8.8 mmag
without the PAM → 1.5–2.4 mmag with it.

Results (job 91915, both tasks ~35 min; same 8 filters, same stars):

| filter | cell spread aper, no PAM (mmag) | with PAM (mmag) |
| --- | --- | --- |
| F062 | 6.6–11.1 | 1.3–2.6 |
| F087 | 7.5–11.1 | 1.3–3.3 |
| F106 | 6.8–10.7 | 1.7–2.8 |
| F129 | 7.3–9.0 | 1.3–2.9 |
| F146 | 6.1–9.6 | 1.3–2.0 |
| F158 | 6.6–9.5 | 0.9–2.2 |
| F184 | 5.5–8.7 | 1.3–2.1 |
| F213 | 5.4–8.4 | 1.6–2.4 |

(std of the 1024-px cell medians of L4 − roman-phot aperture, per SCA; range over SCAs 1/10/15.)
Star-to-star scatter (F158–F213, aperture): ±0.012 → ±0.007 mag. Means unchanged
(F158 +0.002 both): the PAM averages to ~1 over an SCA. What is left is one
constant per SCA (WFI15 ≈ −2 mmag) = zeropoint, not pixel area.

![PAM money plot](figures/public_release/pam_money_1043.png)

`python scripts/public_release/pam_money.py release_1.0.0/pam_check notes/figures/public_release/pam_money_1043.png`

Cost: two duplicate tasks each rebuilt the STPSF aperture-correction grids;
running `--no-pam` after the first (shared cache) would save ~1/3.

## 5. Docs examples (user's choices)

- roman-phot example: **1084** visit 0108404003001008001 exp 4 (F158, 18 SCAs), job 91959:
  `roman-phot --visit-id 0108404003001008001 --exposures 4 --workers 8` (no token; 16 CPU, 96 GB, 3 h).
- Mosaic example: **1059** Carina, 6′ × 6′ at 10:36:53.671 −58:37:03.39 (159.223629, −58.617608),
  F062/F106/F129/F158/F213, one shared north-up grid (3275 × 3274 px, 0.11″), job 91953
  (array 1,3,4,5,7 = `--groups`; 8 CPU, 32 GB; 3.8–7.4 min each, 15 input SCAs):
  ```bash
  roman-mosaic --program 1059 --group-by filter --near 159.223629 -58.617608 --box 6 6 --north-up --write-grid grid_1059_6arcmin.json
  roman-mosaic --program 1059 --group-by filter --groups N --grid-from grid_1059_6arcmin.json --near 159.223629 -58.617608 --box 6 6
  ```
- Public branch: CLAUDE.md removed; file map + contributor rules in DEVELOPMENT.md (commit 8bc6093).

## 6. Environment robustness (user: "the public repo has to be robust to these global variables not being set")

```
every roman-* CLI ── roman_cmdlog.logged ── roman_env.apply_defaults()
                                               CRDS_SERVER_URL ← https://roman-crds.stsci.edu (if unset)
                                               CRDS_PATH       ← ~/crds_cache            (if unset)
roman-phot main ── stpsf_ready()? ── no ──► exit 1 with install instructions (unless --no-stpsf)
                                   └ yes ─► run
```

- Found by running the photometry test with `env -i PATH HOME`: every SCA failed on
  `STPSF data package has version 2.2.0, but 2.3.0 is needed` and roman-phot still exited 0.
- `stpsf.utils.get_stpsf_data_path()` alone passes on old data; pass `data_version_min`.
- stpsf is now a dependency; data files are a manual step (INSTALL.md section "For roman-phot").
- tests/test_clean_env.py (5 tests).

## 7. NEA: a MAST outage that looked like missing telemetry

- 1084 docs run (job 91959) failed the whole exposure after 18 SCAs: empty FAC frame →
  `sample_arrays` crashed on `RangeIndex - Timestamp`. Fixed (41292b4).
- Then every window gave 0 FAC samples, with or without token, branch and master alike —
  including 1043/1084 windows reduced earlier with 352/1504 samples. Verbose query:
  `503 Server Error: Service Unavailable` on mast.stsci.edu/edp. ~30 min later it answered
  again: 1084 EP14 window 1504 samples, NEA 3.2/5.3/104 mas = stored reduction.
- The warning now says "the Engineering DB did not answer (503 ...)" (08822fd).
- Anonymous EDB access works (no token).

## 8. Docs mosaic colours: Pixel Clarity → roman-zoom --color-json

- User styled the 5-filter `--sky overlap` mosaic in Pixel Clarity and exported
  `carina_1059_color.json` (pixel-clarity-color v2, MTF mid 0.0021, saturation 2.5, floor 0.18).
- `roman-zoom --color-json carina_1059_color.json mosaics_skyoverlap --format html,tiff`
  (job 91970, 0.2 min, 239 tiles) vs Pixel Clarity's own PNG export of the view:
  8-px blocks median |Δ| 5/255, p95 38; Pixel Clarity warmer in the brights
  (+12.9/+12.3/+5.7 R/G/B at Y > 180) = `auto.warmth` 0.28, which is not in the exported
  pipeline. Small extra: the 1024-pt MTF table is 5–7 counts too dark below x = 0.001.
  User: "close enough" → the docs show the roman-zoom picture.
- `--sky match` left faint SCA steps on the nebula (SCA medians are mostly nebula); `--sky overlap` fixed it.

![roman-zoom (left) vs Pixel Clarity (right)](../../../mnt/smdc-rom-com-ops/rrn-ops/mrizzo/release_1.0.0/mosaic1059/compare_zoom_vs_pc.jpg)

Follow-ups (not in 1.0.0): Pixel Clarity export should carry warmth; roman_pixclarity could
use the analytic stretch when the table is coarser than `mid`; roman-color has no N-filter mode.

## 9. Published (2026-12-13)

```bash
git push origin release/public-prep:public          # public = f3f3f96
git tag -a v1.0.0 release/public-prep -m "roman-mast-tools 1.0.0: first public release"
git push origin v1.0.0
```

- Real-SCA regression test `tests/test_real_phot.py` (1084 SCA 10): 4 passed, job 91979.
- Not in 1.0.0: program-catalog.md / zoo-artifacts.md still on 1062; 1084 outputs for them
  are in release_1.0.0/docs1084/ (job 91978) for a 1.0.1. roman-zoo-force failed on 2 WFI16
  files there (not investigated). The user's left: default branch → public, protection.
- Update: README Carina example = the real `--sky overlap` commands (a2a675b); program-catalog.md and
  zoo-artifacts.md moved to 1084 (248f97e, jobs 91973/91978/92030). Tag v1.0.0 moved to 248f97e
  (`git tag -f -a` + `git push -f origin v1.0.0`). Open bug: roman-zoo-force drops an SCA file when
  its SIP fit warns (LinAlgWarning), intermittent (WFI16 exp 2/4).
