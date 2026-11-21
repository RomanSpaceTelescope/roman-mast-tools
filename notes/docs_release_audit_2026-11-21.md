# Documentation audit for the public release (issue #233), 2026-11-21

Issue #233 asks for clean, tested, small examples of the main workflows,
one `.md` or notebook per workflow, many "money plots", Pixel Clarity
wherever it fits, and permission to reorganise scripts. This note records
where each requested workflow stands today, what was done in the first PR
(branch `issue-233`), and an order for the rest. It is a plan, not a
finished cleanup: the whole list is several days of real-data runs, many
of them on SLURM, which this container (8 GB, no SLURM) can't do.

## How the audit was done

```mermaid
flowchart TD
    I["issue #233: 10 workflows"] --> A["map each to docs/workflows/*.md,<br/>docs/reference/*.md, notes/, notebooks/"]
    A --> B["per page: last run date, figures (img tags),<br/>Pixel Clarity mentions, tested commands?"]
    B --> C["repo root: stray files,<br/>duplicates, internal paths"]
    C --> D["pick the first workflow that is missing<br/>and fits this machine: L3 vs roman-mosaic + --sky"]
    D --> E["run it on real MAST data (1084),<br/>write docs/workflows/mosaic-sky-and-l3.md"]
```

Commands used for the page survey (from the repo root):

```bash
for f in docs/workflows/*.md; do
  echo "$f imgs=$(grep -c '!\[' $f) pc=$(grep -ci 'pixel clarity' $f)"
  grep -oiE '(checked|tested|run) (on )?20[0-9-]+' $f | head -2
done
wc -l README.md docs/workflows/*.md
git ls-files | grep ' 2'                       # Finder duplicates
git grep -l -E '/home/[a-z]+|/Users/[a-z]+|/mnt/smdc' | wc -l
```

## The ten requested workflows

Status: **ok** = a workflow page with real commands and output exists;
**partial** = exists but misses part of the request; **missing** = only
notes or notebooks. "Figures" counts `<img>`/`![]` in the page itself.

| # | Requested | Page today | Status | Figures | What's missing |
| --- | --- | --- | --- | --- | --- |
| 1 | roman-mosaic, L3 vs own, the `--sky` modes, a few programs | [mosaics.md](../docs/workflows/mosaics.md) (1084, 1083, 1054), **new** [mosaic-sky-and-l3.md](../docs/workflows/mosaic-sky-and-l3.md) (1084) | partial → mostly ok | 1 + 5 new | A second program small enough for a laptop where `match` fails (nebula, e.g. a 1083 crop) to show `overlap` winning; `--sky-anchor`, `--destripe` |
| 2 | roman-phot, crowded and normal field, roman-zoo tutorial | [photometry.md](../docs/workflows/photometry.md) (1062, normal), [zoo-artifacts.md](../docs/workflows/zoo-artifacts.md), reference [crowded-photometry.md](../docs/reference/crowded-photometry.md), [crowdphot.md](../docs/reference/crowdphot.md) | partial | 0 | A crowded-field workflow page (1054 or M13 SCA, `--crowd`/CrowdPhot), zoo page screenshots, money plots (CMD, depth, sources on image) |
| 3 | roman-catalog from roman-phot and from L4 | [program-catalog.md](../docs/workflows/program-catalog.md) (1062) | partial | 0 | `roman-l4` / `--no-l4` path: 0 mentions in the workflow page (10 in program-tools.md) |
| 4 | roman-asdf / roman-fits | [look-at-an-exposure.md](../docs/workflows/look-at-an-exposure.md) (1062, run 2026-10-01; § 2b added 2026-11-21 on 1084) | partial → mostly ok | 1 new (focal plane) | Re-run the 1062 sections on current master; a single-SCA figure |
| 5 | ePSF workflows (1006) | [epsf-1059.md](../docs/workflows/epsf-1059.md) (1059, not 1006), notes `crowd_epsf_dumo_1006_*`, `epsf_gif_sca01_f106_p1006_*` | partial | 0 | A 1006 page; the 1059 page has no figures |
| 6 | L1 → L2 batch, flavours incl. dropping frames | [ramps-to-l2.md](../docs/workflows/ramps-to-l2.md) (1024) | partial | 0 | Dropped-resultant flavour (`skip2` runs: `slurm/skip2_*.sbatch`, notes `p1024_pass27_skip3_*`, `romancal_1.2.0_upgrade_*`); needs SLURM to re-test |
| 7 | ice | [ice.md](../docs/workflows/ice.md) (1043), [telemetry.md](../docs/workflows/telemetry.md) | ok, no figures in page | 0 (README has 4) | Move the README ice figures into the page; v3 (car-190) default from 2026-11-11 should be the headline |
| 8 | light curves (M13) | [m13-light-curves.md](../docs/workflows/m13-light-curves.md) | ok (orientation page) | 4 | A small runnable example (one SCA, a few epochs) |
| 9 | SEDs, isochrones (M13, LMC) | none; `roman_seds.py` in [program-tools.md](../docs/reference/program-tools.md); notes `cmd_1055_sca02_f146_blanks_*`, `ice_model_seds_plan_*`, `m13_sca02_v2_dia_*` | missing | — | Everything; needs a decision on which isochrone set |
| 10 | standards (1009) | none; plan in `notes/absflux_standards_plan_2026-11-03.md` | missing | — | Everything; 1009 wasn't in the `roman-stars` run the plan uses |

Pixel Clarity is mentioned in only two workflow pages (mosaics, pixel-clarity-colour).
`roman-mosaic` writes a HiPS folder by default, so every mosaic-based page
can point to it at no cost (done in the new page, § 6).

## Front page and index

- `README.md` is 2276 lines: a full manual per tool, duplicating
  `docs/reference/*`. For a public front page, cut it to: what the repo is,
  install, token, one 5-command quick start, a tools table, the workflows
  table with one figure each, and links. Not done here: the reference pages
  need a diff against the README first so nothing is lost.
- `docs/README.md` "Known problems (checked 2026-10-07)" is six weeks old.
  Each row needs a re-check against master before release.
- `docs/README.md` listed `program-tools.md` twice (fixed in this PR).

## Repo root

111 tracked files sit at the top level. Some are modules (`py-modules`
in `pyproject.toml`, keep them there or package them, see below), and
some are one-off scripts and data:

| Kind | Files | Proposal |
| --- | --- | --- |
| Finder duplicates | `plot_bkg_vs_zodi 2.py` (identical), `roman_pointext_demo 2.py` (older), `slurm/run_tool 2.sbatch` (older), `slurm/epsf_lib_report 2.sbatch` (identical) | **removed in this PR** |
| One-off scripts | `plot_*.py`, `ice_plot.py`, `ice_timeline.py`, `extract_car_info.py`, `aggregate_summaries.py`, `cache_sca.py`, `download_all_scas.sh`, `roman_phot_script.sh` | move to `scripts/` (check `docs/reference/internals.md` "other scripts" and the watch cycles first) |
| Data / scratch | `00340_f062_exp1.txt`, `single_sca.txt`, `tutorial_*uris*.txt`, `p01084_grid.json`, `thickness-261023.txt`, `ice_timeline.html`, `rst1pass.2026.11.04A/`, `roman-grid/`, `roman-grids/`, `01084/`, `explore/`, `plans/` | move to `examples/data/` or delete |
| Machine-specific | `s3-east2` (symlink to `/mnt/roman-science-east-2`) | delete |
| Modules | 75 `roman_*.py` | leave for now. Moving them into a package (`roman_mast_tools/`) changes every import and the watch cycles, which run the working tree. That needs its own PR |

## Before going public (not docs, but found on the way)

- 238 tracked files contain home or mount paths (`/home/...`, `/Users/...`,
  `/mnt/smdc...`), mostly `notes/` and notebooks. 8 mention the private
  bucket `s3://smdc-rom-com-ops`. Decide whether `notes/` ships at all.
- `notebooks/` is 247 MB, mostly saved outputs. Strip outputs or move the
  heavy ones out.
- `docs/workflows/grating-175/scripts/` holds 24 scripts inside the docs
  tree.

## Suggested order for the rest

1. (this PR) audit + L3 vs `roman-mosaic` + `--sky` page, duplicates removed.
2. Root cleanup: move the one-off scripts and data (table above), one PR,
   no code change.
3. roman-asdf / roman-fits: re-run the 1062 sections on master (§ 2b with a figure is in this PR).
4. roman-phot normal + crowded, with zoo screenshots (crowded part on SLURM).
5. Catalog from roman-phot and from L4.
6. 1006 ePSF, L1 → L2 with dropped frames (SLURM).
7. Standards 1009, SEDs/isochrones (need science decisions first).
8. README cut-down, once the pages above exist to link to.
