"""Make the README / docs figures from synthetic data (no MAST, no token).

    python tests/make_doc_figures.py [OUT_DIR]      # default docs/img

Writes:
    mosaic_synthetic.png   roman-mosaic of two dithered synthetic SCAs x 2 exposures
    trend_synthetic.png    roman-trend: three passes with a 1 %/day throughput loss
    ice_synthetic.png      roman-telem --ice-monitor on a stand-in Engineering DB
                           (LED band 3 grows 0.5 % per pass)
Takes about two minutes. The same data are used by tests/test_workflow_*.py.
"""
import os
import shutil
import sys
import tempfile
from pathlib import Path
from unittest import mock

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / 'src'))

import synthetic  # noqa: E402
from conftest import run_tool, tool_env  # noqa: E402


def _shrink(src, dst, width=900):
    from PIL import Image
    im = Image.open(src).convert('RGB')
    if im.width > width:
        im = im.resize((width, round(im.height * width / im.width)), Image.LANCZOS)
    im.save(dst, optimize=True)


def main(out=None):
    out = Path(out or HERE.parent / 'docs' / 'img').resolve()
    out.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix='roman_doc_figs_'))
    env = tool_env(work, ROMAN_PHOT_OUTPUT_ROOT=work / 'phot')
    try:
        # Mosaic
        synthetic.make_visit(work / 'l2', visit_id='0099901001001001001', exposures=(1, 2),
                             scas=(1, 2), dithers={2: (3.0, 2.0)})
        run_tool('roman-mosaic', '--l2-dir', work / 'l2', '--program', 999, '--filter', 'F158',
                 '--near', synthetic.RA0, synthetic.DEC0, '--radius', 1.1, '--north-up',
                 '--no-clean', '--no-hips', '--out-dir', work / 'mosaics', env=env)
        (png,) = [p for p in (work / 'mosaics').glob('*/*_bin1.png') if '_nexp_' not in p.name]
        _shrink(png, out / 'mosaic_synthetic.png')

        # Trend
        for k, sc in enumerate((1.00, 0.99, 0.98)):
            synthetic.make_visit(work / 'l2t', visit_id=f'0099703{k + 1:03d}001001001',
                                 exposures=(1, 2), scas=(1,), filters=('F158',),
                                 start=f'2026-10-0{k + 1}T00:00:00', scale=sc,
                                 dithers={2: (2.0, 1.0)})
        run_tool('roman-phot', '--l2-dir', work / 'l2t', '--program', 997, '--workers', 1,
                 '--no-rbt', '--no-nea', '--no-zoo', '--quiet', env=env, cwd=work)
        prog = work / 'phot' / '00997'
        run_tool('roman-catalog', prog, '--no-gaia', '--max-sources', 0, env=env)
        run_tool('roman-trend', prog, env=env)
        _shrink(prog / 'analysis' / 'trend' / '00997_trend.png', out / 'trend_synthetic.png', 600)

        # Ice monitor on a stand-in Engineering DB
        import roman_telem
        import roman_telem_ice as ICE
        import test_workflow_8_telemetry as T
        os.environ.update({k: env[k] for k in ('ROMAN_CMDLOG_DIR', 'MAST_TOKEN_FILE', 'MPLBACKEND')})
        with mock.patch.object(roman_telem.requests, 'get', T.fake_edb), \
                mock.patch.object(ICE, 'query_ice_passes', lambda prog, *a, **k: [
                    p for p in T._passes() if ICE.program_of(p.pass_id) == prog]):
            roman_telem.main(['--ice-monitor', '--ice-program', '1039', '-s', '2026-09-30',
                              '-e', '2026-10-05', '--ice-reset-after', 'none',
                              '--ice-warmup-pass', 'none', '--api-token', 'stand-in',
                              '-o', str(work / 'ice.csv'), '--plot-output',
                              str(work / 'ice.png'), '--quiet'])
        _shrink(work / 'ice.png', out / 'ice_synthetic.png', 800)
    finally:
        shutil.rmtree(work, ignore_errors=True)
    print('\n'.join(str(out / n) for n in ('mosaic_synthetic.png', 'trend_synthetic.png',
                                            'ice_synthetic.png')))


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else None)
