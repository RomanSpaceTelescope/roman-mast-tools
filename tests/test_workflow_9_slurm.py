"""Workflow 9: many exposures on a SLURM cluster, and the roman-phot
watchdog (README "Workflows", slurm/README.md).

No cluster needed: `sbatch`, `squeue` and `flock` are replaced by small
stand-ins on PATH. The `sbatch` stand-in runs a job script at once (every
array index in turn) unless it is asked to start later (--begin), so one
`slurm/submit.sh` call runs the real plan -> array -> report cycle of
roman-phot-batch on the synthetic L2. A second cycle must find nothing to
do, and slurm/watch.sbatch must queue its next run before it runs a cycle,
and not when one is already pending.
"""
import os
import stat
import subprocess
import sys
from pathlib import Path

import pytest

from conftest import REPO, run_tool, tool_env

SLURM = REPO / 'slurm'

SBATCH = r'''#!/bin/bash
# sbatch stand-in: log the call, print a job id, run the script now
# (each array index in turn), except --begin=... (a later start: log only).
echo "sbatch $*" >> "$FAKE_SLURM_LOG"
n=$(( $(wc -l < "$FAKE_SLURM_LOG") + 1000 ))
array=""; begin=""; script=""; args=()
for a in "$@"; do
  if [[ -z "$script" ]]; then
    case "$a" in
      --array=*) array="${a#--array=}";;
      --begin=*) begin=1;;
      --export=*) IFS=',' read -ra kv <<< "${a#--export=}"
                  for x in "${kv[@]}"; do [[ "$x" == *=* ]] && export "$x"; done;;
      -*) ;;
      *) script="$a";;
    esac
  else args+=("$a"); fi
done
echo "$n"
[[ -n "$begin" ]] && exit 0
if [[ -n "$array" ]]; then
  r="${array%%%*}"; lo="${r%-*}"; hi="${r#*-}"
  for ((i = lo; i <= hi; i++)); do
    SLURM_ARRAY_TASK_ID=$i SLURM_CPUS_PER_TASK=1 bash "$script" "${args[@]}" \
      >> "$FAKE_SLURM_LOG.jobs" 2>&1 || echo "task $i failed" >> "$FAKE_SLURM_LOG"
  done
else
  SLURM_CPUS_PER_TASK=1 bash "$script" "${args[@]}" >> "$FAKE_SLURM_LOG.jobs" 2>&1 \
    || echo "job failed" >> "$FAKE_SLURM_LOG"
fi
'''
SQUEUE = '#!/bin/bash\necho "squeue $*" >> "$FAKE_SLURM_LOG"\necho "$FAKE_SQUEUE_PENDING"\n'
FLOCK = '#!/bin/bash\nexit 0\n'


def _bin(tmp: Path) -> Path:
    b = tmp / 'fakebin'
    b.mkdir(exist_ok=True)
    for name, text in (('sbatch', SBATCH), ('squeue', SQUEUE), ('flock', FLOCK)):
        p = b / name
        p.write_text(text)
        p.chmod(p.stat().st_mode | stat.S_IEXEC)
    return b


def _slurm_env(tmp: Path, root: Path) -> dict:
    env_sh = tmp / 'env.sh'
    env_sh.write_text(f'export ROMAN_PHOT_OUTPUT_ROOT={root}\nexport MPLBACKEND=Agg\n')
    env = tool_env(tmp, ROMAN_PHOT_ENV=env_sh, FAKE_SLURM_LOG=tmp / 'slurm.log',
                   FAKE_SQUEUE_PENDING='', SLURM_SUBMIT_DIR=REPO, USER='tester')
    env['PATH'] = os.pathsep.join([str(_bin(tmp)), os.path.dirname(sys.executable),
                                   env.get('PATH', '')])
    return env


@pytest.mark.parametrize('script', sorted(p.name for p in SLURM.iterdir()
                                          if p.suffix in ('.sh', '.sbatch')))
def test_scripts_parse(script):
    subprocess.run(['bash', '-n', str(SLURM / script)], check=True)


def test_submit_cycle_then_nothing_to_do(l2_dir, tmp_path):
    root = tmp_path / 'phot'
    env = _slurm_env(tmp_path, root)
    args = ['--l2-dir', str(l2_dir), '--program', '999', '--',
            '--scas', '1,2', '--no-rbt', '--no-nea', '--quiet']
    p = subprocess.run([str(SLURM / 'submit.sh'), *args], env=env, cwd=REPO,
                       capture_output=True, text=True, timeout=900)
    log = (tmp_path / 'slurm.log').read_text()
    jobs = (tmp_path / 'slurm.log.jobs').read_text() if (tmp_path / 'slurm.log.jobs').exists() else ''
    assert p.returncode == 0, p.stderr + jobs[-4000:]
    assert 'task(s) -> array' in p.stdout
    assert 'failed' not in log, jobs[-4000:]
    # One array (exposures in chunks of 8) and a report that waits for it.
    calls = [l for l in log.splitlines() if l.startswith('sbatch')]
    assert len(calls) == 2 and '--array=0-0%20' in calls[0]
    assert '--dependency=afterany:' in calls[1]
    # Every exposure was measured, and the run is marked finished.
    for label in ('0099901001001001001_0001_f158', '0099901001001001001_0002_f158',
                  '0099901001001002001_0001_f062'):
        assert (root / '00999' / 'exposures' / label / f'{label}_summary.csv').exists()
    (run,) = [d for d in (root / '_runs').iterdir() if d.is_dir()]
    assert (run / 'report.done').exists() and (run / 'manifest.jsonl').exists()

    # The next cycle (cron, scrontab or watch.sbatch) has nothing to do.
    p2 = subprocess.run([str(SLURM / 'submit.sh'), *args], env=env, cwd=REPO,
                        capture_output=True, text=True, timeout=600)
    assert p2.returncode == 0 and 'nothing to do' in p2.stdout

    # Every roman-* run was logged; none failed.
    out = run_tool('roman-cmdlog', '--failed', '-n', 0, env=env).stdout
    assert 'roman-phot' not in out
    out = run_tool('roman-cmdlog', '--tool', 'roman-phot-batch', '-n', 0, env=env).stdout
    assert 'plan' in out and 'run' in out and 'report' in out


def _watch_dir(tmp: Path) -> Path:
    """slurm/ copy whose submit.sh only records its arguments."""
    d = tmp / 'slurm'
    d.mkdir()
    (d / 'watch.sbatch').write_text((SLURM / 'watch.sbatch').read_text())
    sub = d / 'submit.sh'
    sub.write_text('#!/bin/bash\necho "submit.sh $*" >> "$FAKE_SLURM_LOG"\n')
    sub.chmod(0o755)
    return d


def test_watchdog_requeues_then_runs_a_cycle(tmp_path):
    env = _slurm_env(tmp_path, tmp_path / 'phot')
    env['ROMAN_PHOT_SLURM_DIR'] = str(_watch_dir(tmp_path))
    p = subprocess.run(['bash', str(tmp_path / 'slurm' / 'watch.sbatch'), '--days', '2',
                        '--', '--gaia'], env=env, capture_output=True, text=True, timeout=60)
    assert p.returncode == 0, p.stderr
    log = (tmp_path / 'slurm.log').read_text().splitlines()
    i_sb = next(i for i, l in enumerate(log) if l.startswith('sbatch'))
    i_sub = next(i for i, l in enumerate(log) if l.startswith('submit.sh'))
    assert i_sb < i_sub                       # next run queued before this cycle
    assert '--begin=now+3hours' in log[i_sb] and log[i_sb].endswith('watch.sbatch --days 2 -- --gaia')
    assert log[i_sub] == 'submit.sh --days 2 -- --gaia'


def test_watchdog_does_not_queue_twice(tmp_path):
    env = _slurm_env(tmp_path, tmp_path / 'phot')
    env.update(ROMAN_PHOT_SLURM_DIR=str(_watch_dir(tmp_path)), FAKE_SQUEUE_PENDING='4242',
               INTERVAL='30minutes')
    p = subprocess.run(['bash', str(tmp_path / 'slurm' / 'watch.sbatch'), '--days', '1'],
                       env=env, capture_output=True, text=True, timeout=60)
    assert p.returncode == 0 and 'already pending' in p.stdout
    log = (tmp_path / 'slurm.log').read_text()
    assert 'sbatch' not in log and 'submit.sh --days 1' in log
