#!/bin/bash
# Debug CrowdPhot "SingularException: matrix is singular" on 1006 F106 SCA01 visit 0100601001001003006, dumo
# (jobs 45881_6 and 45904_6; data on the same visit runs fine). Keeps the Julia job folder, reruns Julia on it
# to get the complete stack trace, and summarises the inputs (NaN / zero-error / bad pixels).
# Usage: cd repo; source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"; sbatch slurm/crowdphot_singular_debug.sbatch
#SBATCH --job-name=crowdphot-singular-debug
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=slurm/_runs/sbatch/crowdphot_singular_debug_%j.out
set -uo pipefail
source ~/env.sh
cd /home/mrizzo/roman-mast-tools
export MAST_API_TOKEN="${MAST_API_TOKEN:-$(cat mast_api_token.txt)}"
ROOT=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/experiments/crowdphot_singular_debug
KEEP=$ROOT/keep
mkdir -p "$KEEP"
printf '[paths]\noutput_root = %s\n' "$ROOT" > "$ROOT/config.ini"

echo "=== 1. roman-phot, dumo, job folder kept in $KEEP"
roman-phot --config "$ROOT/config.ini" --visit-id 0100601001001003006 --exposures 1 --scas 1 \
  --crowdphot on --crowdphot-image dumo --crowdphot-keep "$KEEP" --no-crowdphot-epsf

JD=$(ls -d "$KEEP"/crowdphot_* | head -1)
echo "=== 2. rerun Julia on $JD, full stderr"
~/.juliaup/bin/julia --project=julia/crowdphot --startup-file=no julia/crowdphot/run_crowdphot.jl "$JD" \
  > "$ROOT/julia_full.log" 2>&1
echo "julia exit $?"
grep -n "ERROR\|Exception\|@ CrowdPhot\|@ LinearAlgebra" "$ROOT/julia_full.log" | head -60

echo "=== 3. inputs"
python -I - "$JD" <<'EOF'
import sys, numpy as np, pathlib
d = pathlib.Path(sys.argv[1])
job = dict(l.split(' = ', 1) for l in (d / 'job.toml').read_text().splitlines() if ' = ' in l)
ny, nx = int(job['ny']), int(job['nx'])
data = np.fromfile(d / 'data.f32', np.float32).reshape(ny, nx)
err = np.fromfile(d / 'err.f32', np.float32).reshape(ny, nx)
bad = np.fromfile(d / 'bad.u8', np.uint8).reshape(ny, nx)
print('job:', job)
print(f'data: NaN {np.isnan(data).sum()}  inf {np.isinf(data).sum()}  <=-1e3 {(data < -1e3).sum()}')
print(f'err : NaN {np.isnan(err).sum()}  <=0 {(err <= 0).sum()}  inf {np.isinf(err).sum()}')
print(f'bad : {bad.sum()} px ({bad.mean():.2%})')
good = (bad == 0) & np.isfinite(data) & np.isfinite(err) & (err > 0)
print(f'usable pixels: {good.mean():.2%}')
EOF
