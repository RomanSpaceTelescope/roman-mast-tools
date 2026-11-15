#!/bin/bash
# Build a separate Julia project with CrowdPhot.jl at the merged #59 head (ef2bbbc), so the repo's pinned project (8aabb6a) and the watch cycles are untouched.
#SBATCH --job-name=cp59-setup
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=slurm/_runs/sbatch/cp59_setup_%j.out
set -euo pipefail
source ~/env.sh
cd /home/mrizzo/roman-mast-tools
P=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/experiments/crowd_epsf_cp59/julia_project
mkdir -p $P
cp julia/crowdphot/*.jl julia/crowdphot/Project.toml $P/
sed -i 's/8aabb6af1e000b98c63d4da9c058b2364c51a86c/ef2bbbc/' $P/Project.toml
grep rev $P/Project.toml
julia --project=$P --startup-file=no -e 'using Pkg; Pkg.instantiate(); Pkg.precompile(); Pkg.status(); using CrowdPhot; println("CrowdPhot loads")'
