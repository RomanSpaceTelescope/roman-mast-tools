# Repo-wide zoo labels and class model (`roman-zoo-trainer`, issue #235)

`roman-zoo-trainer serve` writes here by default; `roman-phot` reads
`class_model.json` from here as its default `--class-model` (flag only:
`ext_flag` `model_doubt`), **if the file exists**. `--no-class-model`
turns it off for one run; deleting the file turns it off for everyone.

| File | What | Commit? |
|---|---|---|
| `zoo_labels.csv` | every click, append-only (newest label per object wins, empty label = erased) | yes: this is the training set |
| `class_model.json` | the model roman-phot uses (galaxy vs not, logistic regression, threshold inside) | yes, when you want roman-phot to use it |
| `history.csv` | one row per refit: labels, cross-validated rates | yes |
| `class_model_report.txt/.json` | the last refit's report | optional |
| `learning_curve.json` | held-out learning curve from `roman-zoo-trainer train` | optional |
| `class_model_report.png`, `class_model_labels.csv`, `learning_curve.png`, `roman_commands.log` | plots, per-label predictions, command log | no (git ignores them) |

The same labels also work object by object: `roman-phot --zoo-labels calib/zoo`.

| Installed | |
|---|---|
| (no model yet) | |
