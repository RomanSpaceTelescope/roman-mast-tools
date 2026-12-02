"""Add calibration_software_version / crds_context to roman-phot summaries that lack them.

roman-phot writes both columns per SCA since 2026-12-01; roman-zp-correct reads them to
leave romancal >= 1.2.0 + CRDS >= roman_0102 SCAs uncorrected. Outputs written before
that have no columns (= treated as old data). This fills them from a MAST listing
(CSV with fileSetName, calibration_software_version, crds_context: one row per SCA file,
e.g. the query in notes/zp_correction_post1128_refcheck_2026-12-01.md).

    python scripts/zp_backfill_cal_columns.py LISTING.csv EXPOSURE_DIR... [--dry-run]

Only summaries without the columns are touched; others are left as roman-phot wrote them.
"""
import argparse
import csv
import glob
import os
import re


def load_listing(path):
    cal = {}
    for r in csv.DictReader(open(path, newline='')):
        m = re.match(r'r(\d{19})_(\d{4})_wfi(\d\d)_(\w+)$', r['fileSetName'])
        if m:
            cal[(f'{m[1]}_{m[2]}_{m[4]}', int(m[3]))] = (
                r.get('calibration_software_version', '').strip(),
                r.get('crds_context', '').strip().replace('--', ''))
    return cal


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('listing')
    ap.add_argument('folders', nargs='+')
    ap.add_argument('--dry-run', action='store_true')
    a = ap.parse_args(argv)
    cal = load_listing(a.listing)
    n_files = n_rows = 0
    for folder in a.folders:
        for p in glob.glob(os.path.join(folder, '*_summary.csv')):
            label = os.path.basename(p)[:-len('_summary.csv')]
            with open(p, newline='') as fh:
                rd = csv.DictReader(fh)
                rows, cols = list(rd), list(rd.fieldnames or [])
            if 'calibration_software_version' in cols:
                continue
            hit = 0
            for r in rows:
                v = cal.get((label, int(float(r['sca']))), ('', '')) if r.get('sca') else ('', '')
                r['calibration_software_version'], r['crds_context'] = v
                hit += bool(v[0])
            cols += ['calibration_software_version', 'crds_context']
            print(f'{label}: {hit}/{len(rows)} SCAs found in the listing')
            n_files += 1
            n_rows += hit
            if not a.dry_run:
                tmp = p + '.tmp'
                with open(tmp, 'w', newline='') as fh:
                    w = csv.DictWriter(fh, cols)
                    w.writeheader()
                    w.writerows(rows)
                os.replace(tmp, p)
    print(f'{"would fill" if a.dry_run else "filled"} {n_files} summaries, {n_rows} SCA rows')


if __name__ == '__main__':
    main()
