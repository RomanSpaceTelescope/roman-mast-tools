# roman-zoom: Gaia DR3 + NED in "what is this?", Roman layer in Aladin (issue #224, 2026-11-16)

Issue #224 asks for two follow-ups that PR #128 listed:

1. an inline **Gaia DR3** list (VizieR) next to SIMBAD in the right-click
   popup, because most Roman stars are not in SIMBAD; the same for **NED**
   in extragalactic fields;
2. the **Roman picture itself as a layer** in the Aladin Lite panel, so it
   can be blinked against DSS / 2MASS in one view.

Both are in `roman_zoom.py` (the page is one HTML template plus a config
JSON written by `write_html`). PR #226.

## How it works

```mermaid
flowchart TD
    RC[right-click on the Roman image] --> R[radius = 15 screen px, >= 2 arcsec]
    R --> S[SIMBAD TAP<br/>CDS, then CfA mirror]
    R --> G[Gaia DR3: VizieR asu-tsv I/355/gaiadr3<br/>CDS, then CfA mirror]
    R --> N[NED TAP NEDTAP.objdir<br/>direct, then CDS JSONProxy alasky / alaskybis]
    S & G & N --> W{anything?}
    W -- no --> W2[ask once more, 5x wider, up to 1 arcmin]
    W -- yes --> T[table in the popup:<br/>SIMBAD 10 / Gaia 5 / NED 5 nearest]
    W2 --> T
```

```mermaid
flowchart TD
    B[roman-zoom build_pyramid] -->|overview=k| L[pyramid level binned k x k,<br/>k = smallest power of 2 with both sides <= 2048]
    L --> SIP{TAN-SIP WCS?}
    SIP -- yes --> RS[resample_to_tan:<br/>linear_tan fit of CRPIX/CD, exact pixel map every 16 px]
    SIP -- no --> WP
    RS --> WP[WebP q75, no-data alpha 0<br/>aladin_overlay.js: window.RZ_OVERLAY = data URI]
    WP --> CFG[config: overlay.wcs plain TAN + hips candidates]
    CFG --> P[page: Aladin panel opens]
    P --> H{http page and<br/>mosaic HiPS properties found?}
    H -- yes --> HL[A.imageHiPS mosaic _hips: full resolution]
    H -- no --> IL[load aladin_overlay.js, A.image data URI + WCS]
    HL & IL --> UI[Roman checkbox, opacity slider default 0.5, blink 0.8 s]
```

Why each piece is the way it is:

| Choice | Reason |
| --- | --- |
| VizieR **asu-tsv**, not TAPVizieR | `tapvizier.cds.unistra.fr` timed out from here; asu-tsv answers with `Access-Control-Allow-Origin: *` on the CfA mirror (and on CDS when it is up) |
| NED direct, then CDS proxy | NED TAP sends **no CORS header**, so a page cannot read it. Aladin Lite's own `catalogFromNED` goes through `alaskybis.cds.unistra.fr/cgi/JSONProxy`; same here |
| Mirrors for everything | CDS (SIMBAD, VizieR, Aladin Lite, alasky, hipscat) answered "Page unavailable" (HTTP 404) all day on 2026-11-16. Without mirrors the whole PR #128 feature was dead |
| Aladin Lite from jsDelivr with `import()` | The npm build of 3.8.2 is an ES module (`export{P as default}`), not CDS's classic script; jsDelivr sends CORS, so `import()` works from `file://` |
| Binned picture as a **data URI in a script** | Aladin's image layer reads pixels through a canvas; WebGL refuses images from `file://`, but a data URI is fine, and pages may load `<script src>` from `file://` |
| ≤ 2048 px, WebP q75 | One 4088² SCA of noisy sky is 10 MB at full resolution (white noise does not compress), 1.9–2.2 MB binned 2× (0.22"/px, still 5× finer than DSS2/2MASS) |
| **Resample SIP to plain TAN** | Aladin Lite 3.8.2 draws nothing, with no error, for an image whose WCS has SIP keywords (also with a fitted AP/BP inverse). Plain TAN alone would be off by up to 1.35" on the test SCA |
| HiPS first over http | roman-mosaic writes `<label>_hips/` for every mosaic (full resolution); Aladin cannot read HiPS tiles from `file://`. The zoom is written before the HiPS, so the page checks `properties` at run time |

## What was run

Environment: main checkout's `.venv-scratch` (`.venv`'s python symlink is
broken on this machine) with `PYTHONPATH` = the worktree; pytest from a side
folder (`uv pip install --target ~/claude-issue-runs/issue-224/pylib
pytest`). Browser: playwright's chromium-headless-shell in its own venv,
with the missing system libraries (libatk, libgbm, ...) unpacked from Debian
`.deb`s into the run folder (`apt-get download` + `dpkg -x`, no system
change), software WebGL (`--use-angle=swiftshader
--enable-unsafe-swiftshader`). No MAST token on this machine, so no real
Roman data: every test image is synthetic. All on the login node (each step
is seconds; nothing went to SLURM).

```bash
cd .claude/worktrees/issue-224
R=~/claude-issue-runs/issue-224
PY=/workspace/roman_mast_tools/.venv-scratch/bin/python

# unit tests (42, incl. 9 new parametrized cases for the layer and its WCS)
PYTHONPATH=$PWD:$R/pylib $PY -m pytest -q -p no:cacheprovider tests/

# synthetic SCAs on the real sky: Gaia DR3 stars (CfA VizieR, 11' box,
# G < 20.5, 113 stars) drawn at their TAN-SIP pixel positions; a second,
# mirrored one with plain TAN
$PY -I $R/scripts/make_gaia_synth.py $R/gaia
PYTHONPATH=$PWD $PY -m roman_zoom $R/gaia/gaia_sip.fits $R/gaia/gaia_mirror.fits --out-dir $R/zoom
#  gaia_sip: Aladin layer 2044x2044 px (binned x2), 1.9 MB; resampled from TAN-SIP to plain TAN (SIP bends up to 1.35" from it)
#  gaia_mirror: Aladin layer 2044x2044 px (binned x2), 2.4 MB

# headless browser checks (file:// pages)
$R/pw.sh $R/scripts/lookup_check.py file://$R/zoom/gaia_sip_zoom/index.html $R/popup_normal.png
$R/pw.sh $R/scripts/lookup_check.py file://$R/zoom/gaia_sip_zoom/index.html $R/popup_nocors.png --no-cors
$R/pw.sh $R/scripts/blink_check.py  file://$R/zoom/gaia_sip_zoom/index.html $R/gaia/gaia_stars.csv $R/blink_gaia_sip
$R/pw.sh $R/scripts/blink_check.py  file://$R/zoom/gaia_mirror_zoom/index.html $R/gaia/gaia_stars.csv $R/blink_gaia_mirror

# mosaic with a HiPS (copy of the issue-223 synthetic F158 mosaic): http vs file://
PYTHONPATH=$PWD $PY -m roman_zoom $R/mosaic/filter_F158_n185
(cd $R/mosaic/filter_F158_n185 && python3 -m http.server 8765 --bind 127.0.0.1 &)
$R/pw.sh $R/scripts/hips_check.py http://127.0.0.1:8765/filter_F158_n185_zoom/index.html $R/hips_http.png
$R/pw.sh $R/scripts/hips_check.py file://$R/mosaic/filter_F158_n185/filter_F158_n185_zoom/index.html $R/hips_file.png

# roman-mosaic plumbing
PYTHONPATH=$PWD $PY -m roman_mosaic --from-tiles $R/mosaic/filter_F158_n185 --zoom --aladin-overlay 1024
```

The browser tests pick ESASky's DSS2 / 2MASS HiPS mirrors
(`https://skies.esac.esa.int/DSSColor/`) as the panel's survey, because the
CDS surveys did not load during the outage.

## Results

![summary](../docs/img/zoom_aladin_roman_layer.jpg)

- **Lookups** at COSMOS (150.1163, +2.2058), radius 13.2": SIMBAD 10
  galaxies and Gaia DR3 1 star, both through the CfA mirrors after CDS
  failed (13.7 s in all, most of it NED timing out). NED: direct request
  blocked by CORS, CDS proxy down → "NED did not answer". With the
  browser's CORS check off (`--disable-web-security`), NED answers in
  2.6 s with 5 objects (COSMOS 1618649 at 0.97", zCOSMOS 824770 z = 0.661,
  ...), so the parsing works. **The NED-through-proxy path is untested**
  until CDS is back.
- **Roman layer position**: Aladin zoomed to 0.07"/screen px on each of 15
  bright, isolated Gaia stars; centroid of the Roman layer minus Aladin's
  own pixel for the Gaia position. TAN-SIP SCA (resampled): median 0.06",
  max 0.13". Mirrored plain-TAN SCA: median 0.06", max 0.09". Both share a
  ~0.05" shift in the same direction, half a screen pixel: the pixel
  convention of the measurement, not of the layer. One layer pixel is 0.22".
- **Before the SIP fix**, the same SIP page showed no layer at all. With the
  plain-TAN fit but no resampling the stars were up to 2.3" off at a
  coarse zoom (the fit's own bound is 1.35").
- **HiPS route**: over http the page found `../filter_F158_n185_hips/properties`
  and showed the HiPS (FITS tiles, Aladin's default cuts); from `file://`
  it used the binned picture. Both drawn over ESASky 2MASS.
- **Blink**: opacity alternates 0 ↔ slider value every 0.8 s; the checkbox
  stops it.

## Things that went differently than expected

- Aladin Lite 3.8.2 silently ignores image layers with SIP (and AP/BP).
  It also ignores the alpha channel of image layers: no-data shows black,
  not the survey. HiPS layers do not have this problem.
- The npm Aladin Lite build is an ES module; the CDS one is a classic script.
- When the survey (base layer) fails to load, Aladin makes the first
  overlay the base, and choosing another survey then replaces the Roman
  layer. Only seen during the CDS outage.
- `.venv/bin/python` points at a uv python that is no longer there; used
  `.venv-scratch`.

## Not done / follow-ups

- Real Roman data: no MAST token on this machine. Worth one look at a
  1084 mosaic and a 1055 SIP stack page against DSS2 / 2MASS.
- Proper-motion correction of Gaia positions to the observation epoch
  (needs the epoch in the page config).
- Gaia DR3 circles in the Aladin panel (a VizieR / HiPS catalogue layer),
  like the SIMBAD ones.
- A survey menu entry for ESASky's DSS2 / 2MASS mirrors, for CDS outages.
