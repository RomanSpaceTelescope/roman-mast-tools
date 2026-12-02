"""Track MAST reprocessing (romancal 1.2.0 + CRDS >= roman_0102) of one program.

    python scripts/track_reprocessing.py [--program 1043] [--out DIR]

One MAST query (per-SCA L2 rows, no product list), then per exposure:
  new   every SCA at romancal >= 1.2.0 and CRDS >= roman_0102
  mixed some SCAs new, some old
  old   none new (romancal 1.0.3; MAST leaves crds_context empty for these)
Writes <out>/reproc_<program>_<UTC stamp>.csv (one row per exposure), appends one line to
<out>/reproc_<program>_history.csv (counts per status) and plots the history.
Also reports, per exposure, whether our roman-phot output already used the new L2
(summary column calibration_software_version, when present).
"""
import argparse
import collections
import csv
import datetime as dt
import glob
import os
import re

import roman_mast


def vkey(v):
    return tuple(int(x) for x in re.findall(r'\d+', v or '')[:3])


def ctx_num(c):
    m = re.search(r'roman_(\d+)', c or '')
    return int(m[1]) if m else 0


def is_new(ver, ctx):
    return vkey(ver) >= (1, 2, 0) and ctx_num(ctx) >= 102


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--program', default='1043')
    ap.add_argument('--out', default=os.path.join(
        os.environ.get('ROMAN_PHOT_OUTPUT_ROOT', '.'), 'reprocessing'))
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    stamp = dt.datetime.now(dt.timezone.utc).strftime('%Y%m%dT%H%M%SZ')

    res = roman_mast.list_data(
        program=int(a.program), sca_only=True, kinds=['cal'],
        columns=['fileSetName', 'exposure_start_time', 'optical_element',
                 'calibration_software_version', 'crds_context'])
    t = res.results
    exps = collections.defaultdict(list)
    for r in t:
        m = re.match(r'r(\d{19})_(\d{4})_wfi(\d\d)_(\w+)$', str(r['fileSetName']))
        if not m:
            continue
        lab = f'{m[1]}_{m[2]}_{m[4]}'
        exps[lab].append((str(r['exposure_start_time'])[:19],
                          str(r['calibration_software_version'] or '').strip(),
                          str(r['crds_context'] or '').replace('--', '').strip()))

    root = os.environ.get('ROMAN_PHOT_OUTPUT_ROOT', '.')
    rows = []
    for lab, sc in sorted(exps.items(), key=lambda kv: kv[1][0][0]):
        new = sum(is_new(v, c) for _, v, c in sc)
        status = 'new' if new == len(sc) else 'old' if new == 0 else 'mixed'
        vers = collections.Counter(v for _, v, _ in sc)
        # our roman-phot output: did it use a new-version L2?
        ours = ''
        for p in glob.glob(os.path.join(root, f'{int(a.program):05d}', 'exposures', lab + '*',
                                        '*_summary.csv')):
            with open(p, newline='') as fh:
                rd = list(csv.DictReader(fh))
            if rd and 'calibration_software_version' in rd[0]:
                n = sum(is_new(r['calibration_software_version'], r.get('crds_context', ''))
                        for r in rd)
                ours = 'new' if n == len(rd) else 'old' if n == 0 else 'mixed'
            elif rd:
                ours = 'old(no col)'
            break
        rows.append(dict(exp_label=lab, start=sc[0][0], n_sca=len(sc), mast=status,
                         versions=' '.join(f'{k or "?"}x{n}' for k, n in vers.items()),
                         phot_output=ours))

    path = os.path.join(a.out, f'reproc_{a.program}_{stamp}.csv')
    with open(path, 'w', newline='') as fh:
        w = csv.DictWriter(fh, list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    cnt = collections.Counter(r['mast'] for r in rows)
    stale = sum(r['mast'] == 'new' and r['phot_output'] != 'new' for r in rows)
    hist = os.path.join(a.out, f'reproc_{a.program}_history.csv')
    new_file = not os.path.exists(hist)
    with open(hist, 'a', newline='') as fh:
        w = csv.writer(fh)
        if new_file:
            w.writerow(['utc', 'n_exp', 'new', 'mixed', 'old', 'new_not_yet_in_our_output'])
        w.writerow([stamp, len(rows), cnt['new'], cnt['mixed'], cnt['old'], stale])
    print(f'{len(rows)} exposures: new {cnt["new"]}, mixed {cnt["mixed"]}, old {cnt["old"]}; '
          f'{stale} new on MAST but not yet in our roman-phot output')
    if rows:
        newest = [r for r in rows if r['mast'] == 'new']
        if newest:
            print('latest fully reprocessed:', newest[-1]['exp_label'], newest[-1]['start'])
    print('wrote', path)

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams['font.family'] = 'serif'
    h = list(csv.DictReader(open(hist)))
    x = [dt.datetime.strptime(r['utc'], '%Y%m%dT%H%M%SZ') for r in h]
    fig, ax = plt.subplots(figsize=(7, 3.8))
    for k, c in (('new', 'C2'), ('mixed', 'C1'), ('old', '0.5')):
        ax.plot(x, [int(r[k]) for r in h], 'o-', color=c, label=f'MAST {k}')
    ax.plot(x, [int(r['new_not_yet_in_our_output']) for r in h], 's--', color='C3',
            label='new, not yet in our output')
    ax.set_ylabel(f'1043 exposures' if a.program == '1043' else f'{a.program} exposures')
    ax.set_xlabel('UTC of check')
    ax.legend(frameon=False)
    fig.autofmt_xdate()
    fig.tight_layout()
    fig.savefig(os.path.join(a.out, f'reproc_{a.program}_history.png'), dpi=150)


if __name__ == '__main__':
    main()
