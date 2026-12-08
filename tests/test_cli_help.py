"""Every console script in pyproject.toml starts and prints its help
(catches import errors and broken argument parsers)."""
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

from conftest import SCRIPTS, tool_env

# Subcommand tools print usage without arguments and exit non-zero; their
# help is still reachable with -h.
def _help(name, env):
    module, func = SCRIPTS[name].split(':')
    code = f'import sys, {module}; sys.exit({module}.{func}())'
    p = subprocess.run([sys.executable, '-c', code, '--help'], env=env,
                       capture_output=True, text=True, timeout=300)
    return name, p


def test_every_tool_has_help(tmp_path):
    env = tool_env(tmp_path)
    with ThreadPoolExecutor(8) as pool:
        results = list(pool.map(lambda n: _help(n, env), sorted(SCRIPTS)))
    bad = {n: (p.returncode, (p.stderr or p.stdout)[-800:]) for n, p in results
           if p.returncode != 0 or 'usage' not in (p.stdout + p.stderr).lower()}
    assert not bad, bad
