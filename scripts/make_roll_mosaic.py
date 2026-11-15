#!/usr/bin/env python3
"""
Make a roll-angle mosaic of bkg_mosaic_full_fit.png images for program 1022.
One output PNG per (execution plan, filter).
- Only the second observation (_0002_) is used when both exist; falls back to _0001_.
- Thumbnails are laid out in a 3-column grid, sorted by roll left-to-right then
  top-to-bottom, with the roll label above each thumbnail.
"""
import csv
import re
import statistics
import sys
from pathlib import Path
from collections import defaultdict

import numpy as np
from PIL import Image, ImageDraw, ImageFont
from roman_zodi import dispersed_photmjsr

BASE = Path("/home/mrizzo/roman-mast-tools/s3-nexus/01022")
FULL_FIT_DIR = BASE / "background" / "full_fit"
EXPS_DIR = BASE / "exposures"
OUT_DIR = BASE / "background" / "roll_mosaics"

THUMB_W = 500    # thumbnail width in pixels
NCOLS = 3        # columns in the grid
COL_PAD = 8      # horizontal gap between columns
ROW_PAD = 24     # vertical gap between rows (room for label above thumb)
LABEL_H = 22     # height reserved for pitch label above each thumbnail
FONT_SIZE = 18
BORDER = 12      # outer border

EXEC_FILTER = {8}


def load_rows():
    # Observation number is the 4th-to-last digit of the visit_id (index -4).
    # Group by (exec, filter, visit_id with obs digit zeroed) and prefer obs 2.
    candidates = defaultdict(dict)   # group_key → {obs_num: entry}

    for png in sorted(FULL_FIT_DIR.glob("010220[8]*.png")):
        stem = png.stem
        m = re.match(r"((\d{19})_(\d{4})_(\w+))_bkg_mosaic_full_fit", stem)
        if not m:
            continue
        exp_label = m.group(1)
        visit_id = m.group(2)
        filter_name = m.group(4)
        exec_num = int(visit_id[6])
        if exec_num not in EXEC_FILTER:
            continue

        obs_num = int(visit_id[-4])   # 4th-to-last digit in visit_id
        group_id = visit_id[:-4] + "0" + visit_id[-3:]  # zero out obs digit for grouping

        meta_csv = EXPS_DIR / exp_label / f"{exp_label}_metadata.csv"
        if not meta_csv.exists():
            print(f"  missing metadata: {meta_csv.name}", file=sys.stderr)
            continue
        with open(meta_csv) as f:
            meta = next(csv.DictReader(f))
        pitch_str = meta.get("pitch_deg", "").strip()
        roll_str = meta.get("roll_deg", "").strip()
        if not pitch_str or not roll_str:
            print(f"  no pitch: {exp_label}", file=sys.stderr)
            continue

        # Median background in MJy/sr.
        # Science filters: bkg_fit_mjysr / bkg_level_mjysr in summary CSV.
        # Grism/prism: those columns are NaN — use nanmedian(npz bkg array) *
        # dispersed_photmjsr conversion, same as plot_wfi_background.py.
        bkg_median = float("nan")
        bkg_over_zodi = float("nan")
        bkg_over_rbt = float("nan")
        summary_csv = EXPS_DIR / exp_label / f"{exp_label}_summary.csv"
        if summary_csv.exists():
            with open(summary_csv) as f:
                srows = list(csv.DictReader(f))
            for col in ("bkg_fit_mjysr", "bkg_level_mjysr"):
                vals = [float(r[col]) for r in srows
                        if r.get(col, "").strip() not in ("", "nan")]
                if vals:
                    bkg_median = statistics.median(vals)
                    break

        # Dispersed fallback: median over SCAs of (npz median × PHOTMJSR)
        if bkg_median != bkg_median:
            npz_path = EXPS_DIR / exp_label / f"{exp_label}_mosaic_data.npz"
            if npz_path.exists():
                npz = np.load(npz_path)
                sca_vals = []
                for sca_idx in range(1, 19):
                    key = f"bkg_fit_{sca_idx:02d}"
                    conv = dispersed_photmjsr(filter_name, sca_idx)
                    if conv and key in npz:
                        v = float(np.nanmedian(npz[key])) * conv
                        if np.isfinite(v):
                            sca_vals.append(v)
                if sca_vals:
                    bkg_median = statistics.median(sca_vals)

        if bkg_median == bkg_median:  # not nan
            zodi = float(meta.get("zodi_exp_mjysr") or "nan")
            rbt  = float(meta.get("rbt_exp_mjysr")  or "nan")
            if zodi and zodi == zodi:
                bkg_over_zodi = bkg_median / zodi
            if rbt and rbt == rbt:
                bkg_over_rbt = bkg_median / rbt

        key = (exec_num, filter_name, group_id)
        candidates[key][obs_num] = {
            "exp_label": exp_label,
            "exec": exec_num,
            "filter": filter_name,
            "pitch": float(pitch_str),
            "roll": float(roll_str),
            "bkg_median": bkg_median,
            "bkg_over_zodi": bkg_over_zodi,
            "bkg_over_rbt": bkg_over_rbt,
            "png": png,
        }

    # Pick obs 2 if available, else obs 1
    rows = []
    for key, obs_dict in candidates.items():
        entry = obs_dict.get(2) or obs_dict.get(1)
        if entry:
            rows.append(entry)
    return rows


def make_mosaic(entries, exec_num, filter_name, out_path):
    entries = sorted(entries, key=lambda r: r["roll"])
    n = len(entries)
    ncols = NCOLS
    nrows = (n + ncols - 1) // ncols

    sample = Image.open(entries[0]["png"])
    aspect = sample.height / sample.width
    sample.close()
    thumb_h = int(THUMB_W * aspect)

    cell_w = THUMB_W
    cell_h = LABEL_H + thumb_h

    try:
        font = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf", FONT_SIZE)
    except Exception:
        font = ImageFont.load_default()

    title_h = FONT_SIZE + 12
    canvas_w = BORDER + ncols * cell_w + (ncols - 1) * COL_PAD + BORDER
    canvas_h = title_h + BORDER + nrows * cell_h + (nrows - 1) * ROW_PAD + BORDER

    canvas = Image.new("RGB", (canvas_w, canvas_h), (20, 20, 20))
    draw = ImageDraw.Draw(canvas)

    # Title
    title = f"Exec {exec_num}  |  {filter_name.upper()}  —  bkg_mosaic_full_fit  (obs 2, pitch {entries[0]['pitch']:+.1f}°, roll sweep)"
    draw.text((BORDER, 6), title, fill=(255, 255, 200), font=font)

    for i, entry in enumerate(entries):
        col = i % ncols
        row = i // ncols
        x = BORDER + col * (cell_w + COL_PAD)
        y = title_h + BORDER + row * (cell_h + ROW_PAD)

        # Label above thumbnail: roll | median bkg | /zodi | /rbt
        bkg = entry["bkg_median"]
        oz  = entry["bkg_over_zodi"]
        orbt= entry["bkg_over_rbt"]
        bkg_str  = f"{bkg:.3f} MJy/sr" if bkg == bkg else "bkg=?"
        zodi_str = f"/zodi={oz:.2f}"   if oz  == oz  else "/zodi=?"
        rbt_str  = f"/rbt={orbt:.2f}"  if orbt == orbt else "/rbt=?"
        label = f"roll {entry['roll']:+.1f}°   {bkg_str}   {zodi_str}   {rbt_str}"
        bbox = draw.textbbox((0, 0), label, font=font)
        lw = bbox[2] - bbox[0]
        draw.text((x + max(0, (cell_w - lw) // 2), y), label, fill=(220, 220, 100), font=font)

        # Thumbnail
        img = Image.open(entry["png"]).convert("RGB")
        img = img.resize((THUMB_W, thumb_h), Image.LANCZOS)
        canvas.paste(img, (x, y + LABEL_H))
        img.close()

    out_path.parent.mkdir(parents=True, exist_ok=True)
    canvas.save(str(out_path), optimize=True)
    print(f"  wrote {out_path}")


def main():
    print("Loading metadata …")
    rows = load_rows()
    print(f"  {len(rows)} entries after obs selection")

    groups = defaultdict(list)
    for r in rows:
        groups[(r["exec"], r["filter"])].append(r)

    for (exec_num, filter_name), entries in sorted(groups.items()):
        out_path = OUT_DIR / f"exec{exec_num}_{filter_name}_roll_mosaic.png"
        print(f"exec={exec_num} filter={filter_name}: {len(entries)} images → {out_path.name}")
        make_mosaic(entries, exec_num, filter_name, out_path)

    print("Done.")


if __name__ == "__main__":
    main()
