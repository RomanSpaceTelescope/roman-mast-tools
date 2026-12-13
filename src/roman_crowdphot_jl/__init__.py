"""Julia side of ``roman-phot --crowdphot``: the driver scripts and the pinned
CrowdPhot.jl dependency.

CrowdPhot.jl (https://github.com/crowdphot/CrowdPhot.jl, Chris Garling, MIT
license) is not part of roman-mast-tools. It is an optional dependency,
declared in ``juliapkg.json`` next to this file (the pinned commit), and
installed outside the repository by ``juliapkg`` into the Python
environment's own Julia project:

    pip install "roman-mast-tools[crowd]"   # juliapkg
    roman-crowdphot-install                  # Julia (if needed) + CrowdPhot

The ``*.jl`` files here are roman-mast-tools' own driver scripts, run by
``roman_crowdphot`` as ``julia --project=<that project> run_crowdphot.jl JOBDIR``.
"""
from pathlib import Path

HERE = Path(__file__).resolve().parent
RUNNER = HERE / 'run_crowdphot.jl'
BUILD_EPSF = HERE / 'build_epsf.jl'
DEPS_FILE = HERE / 'juliapkg.json'
