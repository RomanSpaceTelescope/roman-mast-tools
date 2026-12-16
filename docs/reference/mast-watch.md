# What ran recently: `roman-mast-watch`

`roman-mast-watch` keeps an eye on MAST for you. Every 30 minutes (or once,
with `--once`) it asks MAST which Roman WFI exposures started in the last
week, works out which of them it has not seen before, and adds them to a
Markdown page for the week: what ran, where it pointed (on a DSS picture of
the sky), and a picture of the field made from MAST's own L3 previews. You
browse the pages in any Markdown viewer (VS Code, GitHub, a Jupyter file
browser). Nothing heavy is computed and no science data are downloaded.

MAST is queried anonymously: Roman data are public. `--login` uses
`MAST_API_TOKEN` instead (only needed for data that are not public yet).

## Quick start

```bash
# One poll over the last two weeks (first run: a few minutes, mostly pictures)
roman-mast-watch --out ~/roman-watch --once --days 14

# Then keep it running: a poll every 30 minutes, last 7 days each time
nohup roman-mast-watch --out ~/roman-watch > ~/roman-watch/watch.log 2>&1 &

# Or from cron, every 30 minutes
*/30 * * * *  roman-mast-watch --out $HOME/roman-watch --once --quiet

# Then open ~/roman-watch/README.md (one line per week) and click a week
```

### As a SLURM chain (twice a day)

```bash
cd ~/roman-mast-tools && source ~/env.sh
sbatch slurm/mast_watch.sbatch            # polls now, then at 11:00 and 23:00 UTC, forever
squeue -u $USER -n mast-watch -o "%i %T %S"   # job, state, scheduled start
scancel --name=mast-watch                 # stop
```

Each job queues the next one (`sbatch --begin=<next slot>`) before it polls,
so a failed poll does not end the chain, then runs
`roman-mast-watch --out <repo>/mast-watch --once --quiet --days 3`.
Resources: `cpun-2xlg`, 4 CPUs, 12 GB, 2 h. Knobs: `HOURS_UTC="05 17"`,
`OUT=DIR`; extra options after the script name go to the tool. Details and
what went wrong while setting it up: `notes/mast_watch_slurm_chain_2026-12-16.md`.
Put the output **inside the repo** (or any VS Code workspace folder), not
behind the `s3-nexus` symlink: the Markdown preview will not show images
from outside the workspace.

## What a poll does

```mermaid
flowchart LR
    A["MAST: one row per exposure<br/>(WFI01, last --days days)"] --> B["visits<br/>(new ones = not in state.json)"]
    B --> C["groups: one program segment<br/>on one field"]
    C --> D["DSS2 cutout (CDS hips2fits)<br/>+ 18 SCA outlines"]
    C --> E["MAST L3 tiles of the group?<br/>paste their _thumb.png"]
    D --> F["week page YYYY-Www/README.md<br/>+ index README.md"]
    E --> F
```

1. **Which exposures.** One MAST search for the rows of detector WFI01 whose
   exposure started in the last `--days` days (default 7): one row per
   exposure, with its V1 pointing, PA_V3, filter, exposure type and time.
   A week is a few hundred to a few thousand rows, ~30 s.
2. **What is new.** Exposures are grouped by visit and compared with
   `state.json`: visits not seen before are new; known visits with more
   exposures than before are updated. Only those groups get new pictures.
3. **Groups.** A visit is often a single exposure (wavefront sensing,
   detector mapping: dozens of visits an hour), so the pages show *groups*:
   the visits of one program segment (same program, execution plan, pass and
   segment, the first 13 digits of the visit ID) on one field (visits more
   than 1° from the group's first visit start a new group).
4. **Where.** The 18 SCAs of each distinct pointing are placed from V1 and
   PA_V3 with roman-sky's SCA offsets (≤ 4″), moved onto MAST's own WFI01
   position. The page gives the field center, galactic l/b, PA_V3, the Sun
   angle (pitch and roll too when `roman_opup_tools` is installed) and an
   Aladin Lite link. The DSS picture is a DSS2 color cutout from CDS
   (hips2fits, 1–10° wide) with the SCAs drawn on it; the first pointing is
   bold and numbered.
5. **L3 picture.** For every L3 visit-coadd skycell tile, MAST also serves a
   small color PNG: `<tile>_thumb.png` (256 px for the 5000-px tile, ~1″/px,
   10–200 kB) and `<tile>_preview.png` (1080 px, ~0.25″/px, 0.15 MB or more). Tiles of
   one projection cell share one pixel grid, so the PNGs are pasted on that
   grid (no resampling) and get an exact north-up TAN WCS: the tile corners
   land on MAST's own tile outlines to 10⁻⁴ pixel. MAST's previews are
   opaque, with white outside the data; white regions that touch a tile's
   edge are made transparent (white star cores inside the data stay). Every
   skycell gets the latest visit's tile; tiles of earlier visits then fill
   in skycells the latest visit covers only in part, up to 400 tiles per
   picture (`--l3-max-tiles`), pasted in time order so the latest visit is
   on top. A field that spans several projection cells is merged onto the
   grid of the cell with the most tiles (the others resampled, nearest
   pixel). By default one picture per group, in the filter with the most
   tiles (`--l3-filters`); the page lists the other filters MAST has. The
   stretch and colors are MAST's.
6. **Pages.** The weekly page and the index are rewritten from `state.json`
   (never appended to), so a visit that reaches MAST late, or gets its L3
   tiles a day later, updates its own entry in place.

## Output layout

```
<out>/
  README.md                index: one line per week, newest first
  2026-W51/
    README.md              this week's page
    img/<first visit>_dss.png
    img/<first visit>_l3_f158.png
  2026-W50/ ...
  state.json               visits and groups seen so far (delete to start over)
  cache/dss/, cache/l3/    DSS cutouts and MAST previews (safe to delete;
                           files older than --days + 7 days are deleted)
```

A week is an ISO week (Monday to Sunday, UTC) of *observation*: a visit is
on the page of the week its first exposure started, even if MAST released it
later. A new week starts a new page as soon as the first poll of that week
runs. Visits more than 8 weeks old are dropped from `state.json`; their pages
stay and the index keeps their line.

A week page has:

- a table of the week's programs (title, PI, visits, exposures, filters,
  exposure types, last exposure);
- one section per group on the sky, newest first: program, title, PI, when
  (first and last exposure, and when it first appeared on MAST), what
  (visits, exposures per filter × exposure time, exposure types), where,
  whether MAST has L3 tiles yet, the two pictures side by side, and the
  list of visits folded under a "N visits" line;
- a table of darks and lamp flats (no pictures).

## Options

| Option | What it means |
|---|---|
| `--out DIR` | Output folder (default `$ROMAN_MAST_WATCH_DIR`, else `./roman-mast-watch`) |
| `--once` | One poll, then exit (cron, tests). Without it: poll forever |
| `--interval MIN` | Minutes between polls (default 30) |
| `--days D` | Look at exposures that started in the last D days (default 7). Use 14–30 for a first backfill |
| `--programs 1084,1043` | Only these programs (one MAST search each) |
| `--no-darks` | Leave darks and lamp flats out |
| `--no-dss` | No DSS pictures (no requests to CDS) |
| `--no-l3` | No L3 pictures |
| `--l3-size thumb\|preview` | MAST's 256-px thumbnails (default) or 1080-px previews (15× the download, sharper) |
| `--l3-filters N` | L3 pictures for at most N filters per group, those with the most tiles (default 1) |
| `--l3-max-tiles N` | At most N tile previews per picture: every skycell once, then earlier visits filling in (default 400, ~35 MB of thumbnails) |
| `--l3-days D` | Keep asking MAST for L3 tiles until D days after a group (default `--days`) |
| `--l3-recheck-hours H` | Ask again for a group without L3 tiles after H hours (default 6) |
| `--max-l3 N` | At most N groups checked for L3 tiles per poll, newest first (default 40) |
| `--login` | Use `MAST_API_TOKEN` (default: anonymous) |
| `--rebuild` | Rewrite all pages from `state.json` without asking MAST |

## Things to know

- **Cost.** A poll with nothing new is one MAST search (~20–40 s). A new
  group costs one CDS cutout (~2 s, ~100 kB) and, for imaging, one MAST search
  for its L3 tiles (~3 s) plus the thumbnails: 75–120 kB each on average, so
  ~8 MB for a WFI field in one filter, up to ~35 MB at the 400-tile limit
  (groups of many dithered visits). `--l3-size preview` is ~10× that.
- **L3 tiles come later.** MAST makes the L3 visit coadds after the L2 files,
  often a day or more later; until then the entry says "none yet" with the
  time of the last check. Spectroscopic (GRISM/PRISM) visits get no L3 picture.
- **Exposures without WFI01.** The search asks for detector WFI01 only (one
  row per exposure). An exposure whose WFI01 file is not on MAST yet shows up
  once it is.
- **Placeholder pointings.** Some MAST rows carry V1 = (1°, 1°) before the
  pointing is filled in; those exposures get no footprint until it is.
- **Fields across projection cells.** Cells are merged onto one grid; cells
  that would make the picture wider than 8000 pixels are left out, and the
  page says how many tiles.
- **Many visits on one field.** The L3 search covers all visits of a group at
  once; if it hits MAST's 5000-row cap, the latest 12 visits are searched one
  by one instead.
- **MAST's stretch.** The L3 previews are MAST's quick looks: their stretch
  and colormap are fixed by MAST and change from tile to tile, so seams can
  show. For a science-grade image use `roman-fits --coadd` or `roman-mosaic`.
