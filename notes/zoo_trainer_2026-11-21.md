# `roman-zoo-trainer`: one labelling app for every program (issue #235), 2026-11-21

Issue #235 asks for a repo-wide "galaxy zoo" tool. Load candidate extended
sources from a program (or a random one), let a person label them, and feed
the labels to a learning algorithm that gets better at rejecting artifacts.
roman-phot should then take that training into account.

User docs: [program-tools.md → roman-zoo-trainer](../docs/reference/program-tools.md#roman-zoo-trainer-one-labelling-app-for-every-program).
Design notes: [module-notes.md → roman_zoo_trainer.py](../docs/reference/module-notes.md).

## What existed before

`roman-zoo-label` (issue #144) already had most of the parts, but one
exposure at a time:

- roman-phot writes `zoo/{exp}_zoo.html`: every extended source as a
  clickable stamp, with the classifier's 8 numbers.
- Clicks are saved as a CSV next to each page.
- `roman-zoo-label train` fits a class-balanced logistic regression
  (galaxy vs not) on labelled **extended-table** rows.
- `roman-phot --class-model M.json` flags extended rows the model doubts
  (`ext_flag model_doubt`).

What was missing: one place to label across programs, one shared label
file, a model that updates as you label, and roman-phot using that model
without being told.

## What was built

```
               roman-phot (any program, any time)
                         │ writes
                         ▼
   <root>/<program>/exposures/<exp>/zoo/<exp>_zoo.html   (stamps + 8 shape numbers per row)
                         │ find_pages + read_page (JSON blob inside the page)
                         ▼
   Pool ── random program (or the chosen one) ── 2 random exposures ── extended-table rows
                         │
       no model yet ─────┤──── model exists
       60 random rows    │     42 rows nearest the threshold ("?") + 18 random ("r")
                         ▼
   browser app (127.0.0.1:8235) ── click: artifact / star / galaxy / unsure
                         │ POST key + label (server labels the row it served)
                         ▼
   calib/zoo/zoo_labels.csv   (append-only; newest label per object wins)
                         │ every 25 labels (after ≥ 10 galaxies + 10 non-galaxies)
                         ▼
   roman_zoo_label.train + save_model ──► calib/zoo/class_model.json, report, history.csv
                         │
                         ▼
   roman-phot: default --class-model = calib/zoo/class_model.json
               only if ≥ 50 galaxies, ≥ 50 non-galaxies and CV galaxies kept ≥ 90 %
               → extended rows below threshold get ext_flag model_doubt (flag, not removed)
```

**Uncertainty sampling, in one paragraph.** A logistic model gives each
object a probability p of being a galaxy. Objects with p near the
threshold (0.5) are the ones the model would most likely get wrong, so a
label there teaches it most. Objects with p ≈ 0 or 1 add little. The app
fills 70 % of each batch with the unlabelled rows nearest the threshold
(distance measured in log-odds) and 30 % at random. The random share stops
the model from only ever seeing its own boundary, and it keeps an honest
sample of the population.

## Commands run (no SLURM: this container has none; 10 cores, 7.8 GB)

Env: `/workspace/roman_mast_tools/.venv-scratch.nosync/bin/python` with
`PYTHONPATH` = the worktree; MAST token from `~/.mast_token`.

```bash
# 1. roman-phot on one 1062 exposure, 2 SCAs; writes the zoo page (no model)
#    config.ini: [paths] output_root = ~/claude-issue-runs/issue-235/phot
timeout 1500 python -m roman_phot --config ~/claude-issue-runs/issue-235/config.ini \
    --visit-id 0106201001001005001 --exposures 1 --scas 1,10 --workers 1      # ~10 min

# 2. the app over that output root, store outside the repo
python -m roman_zoo_trainer serve ~/claude-issue-runs/issue-235/phot \
    --store ~/claude-issue-runs/issue-235/store --port 8235 --seed 1
#    6 batches of 60 labelled through the app's API (/api/batch, /api/label)
#    from numbered contact sheets (scripts/sheet.py in the run folder)

# 3. refit + learning curve from the store
python -m roman_zoo_trainer train --store ~/claude-issue-runs/issue-235/store

# 4. the same exposure again, with the store's model copied to calib/zoo/
#    (temporarily, not committed) so roman-phot picks it up as its default
timeout 1500 python -m roman_phot --config ~/claude-issue-runs/issue-235/config_model.ini \
    --visit-id 0106201001001005001 --exposures 1 --scas 1,10 --workers 1

# 5. simulated labeller (truth = roman-phot's own ext_flag screens), 6 seeds
python ~/claude-issue-runs/issue-235/scripts/sim_active.py ~/claude-issue-runs/issue-235
```

## Results

**Pool.** The page holds 4670 extended-table rows: 4555 on the Extended tab
and 115 hidden by `ext_flag` on the Screened tab. Parsing the 17 MB page
takes well under a second.

**Labels (Claude, by eye, from 64-px stamps; for testing only).** 300
labels: 263 galaxy, 4 star, 12 artifact, 21 unsure. Artifacts in the
extended table are rare (~5 %): noise blobs, objects cut at masked edges,
hot-pixel clusters, diffuse streaks. Batch 4, the first one after the
first refit, is below. `?` marks the "least sure" picks, and they lean
bright (mag 20–22): the model had seen few bright non-galaxies.

![batch after the first refit](figures/zoo_trainer_batch_uncertain_2026-11-21.png)

**Refits** (history.csv). The first model came at 144 labels (10
non-galaxies). By 279 labels it was cross-validated at 80 % of galaxies
kept, 56 % of non-galaxies removed, balanced accuracy 68 %. The held-out
learning curve climbs from 54 % to 68 %. The hold-out has only 5
non-galaxies, so it is noisy.

![learning curve](figures/zoo_trainer_learning_curve_2026-11-21.png)

**roman-phot with that model as its default.** The two runs have the same
rows (4670 extended, 626 point, 1627 artifact); the model run adds
`p_galaxy` and `class_source`, and the summary gains `n_feedback_model`
(502 on WFI01, 486 on WFI10). 988 rows (21 %) were flagged `model_doubt`.
Share flagged by magnitude: 97 % at 18–19, 78 % at 20–21, 46 % at 21–22,
20 % at 22–23, 10–12 % at 23–25. By eye (below, 40 random flagged rows),
nearly all are galaxies, including large bright spirals. The 4 bright stars
labelled "not galaxy" taught the model that big and bright means not a
galaxy.

![what the test model doubted](figures/zoo_trainer_model_doubt_sample_2026-11-21.png)

→ **Change made:** roman-phot uses the repo model by default only when
`default_model_status` passes: ≥ 50 galaxies, ≥ 50 non-galaxies, and
cross-validated galaxies kept ≥ 90 %. Otherwise the log says why
(`NOT used by default: fitted on 263 galaxies and 16 non-galaxies; …`).
`--class-model PATH` still applies any model.

**Does "least sure first" learn faster? (money plot)** I had no
independent truth for the 4670 rows, so a simulated labeller answered with
roman-phot's own screens: "not galaxy" = `ext_flag` multi / on_spike /
edge / masked / star_blend (231 rows, 5 %). For each of 6 seeds, 30 % of
the rows were held out, never served, and used to score the model. The
app's own `Pool.batch` served 60-row batches, compared against purely
random batches.

![simulated labeller](figures/zoo_trainer_sim_active_vs_random_2026-11-21.png)

| labels | app batches: bal. acc / rare class found | random batches |
|---|---|---|
| 240 | 0.763 / 14.7 | 0.750 / 13.7 |
| 480 | 0.767 / 32.5 | 0.761 / 24.8 |
| 1200 | 0.775 / 70.8 | 0.775 / 60.3 |

Uncertainty sampling finds the rare class faster (+18 % at 1200 labels),
but held-out accuracy is the same. Both level off at ~0.77 after ~250
labels. With this truth, the 8 shape numbers are the limit, not the
labels: edges, masks and spikes aren't among the features, so no amount of
labelling teaches a linear model on these numbers to find them. For
real artifacts, better features would matter more than the sampling
strategy (see follow-ups).

## Traps hit

- `.gitignore` ignores every `*.csv`/`*.png`/`*.log`, so the store's
  `zoo_labels.csv` and `history.csv` needed `!calib/zoo/...` exceptions.
  Figures under `notes/figures/` need `git add -f`.
- `pgrep -f "roman_zoo_trainer serve"` inside a Bash call matched that
  call's own shell, and the kill ended the shell (exit 144). Kill by a PID
  found with a `[r]oman` pattern.
- A model can't be trusted just because it exists: see the doubted-rows
  figure.

## Follow-ups (not done)

- Features the screens use but the model doesn't: distance to the SCA edge,
  masked-pixel fraction, distance to the nearest bright star / spike. The
  zoo page and the catalogs would both need them.
- A non-linear model (e.g. gradient-boosted trees) once there are
  thousands of labels.
- Per-filter models, or the filter as a feature. Today one model serves
  every filter, and roman-phot warns when a filter wasn't in training.
- Pages written before issue #144 (no zoo page) can't be labelled: cutting
  stamps from the catalogs + MAST (like roman-zoo-force) would cover them.
