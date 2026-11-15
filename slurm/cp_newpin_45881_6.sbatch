#!/bin/bash
# Re-run of failed task 45881_6 (dumo, visit 0100601001001003006, SCA01) on CrowdPhot ef2bbbc, in an isolated Julia project
# (/mnt/.../experiments/cp_newpin/project: Project.toml rev bumped, min_iter/few_sources dropped from FIT_KEYS). Live project untouched.
# Usage: cd repo; source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"; sbatch --export=ALL slurm/cp_newpin_45881_6.sbatch
#SBATCH --job-name=cp-newpin-45881-6
#SBATCH --partition=cpun-2xlg
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=slurm/_runs/sbatch/cp_newpin_%j.out
set -euo pipefail
source ~/env.sh
cd /home/mrizzo/roman-mast-tools
export MAST_API_TOKEN="${MAST_API_TOKEN:-$(cat mast_api_token.txt)}"
B=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/experiments/cp_newpin
export ROMAN_CROWDPHOT_PROJECT=$B/project
julia --project=$B/project -e 'using Pkg; Pkg.resolve(); Pkg.instantiate(); Pkg.precompile(); println(pkgversion(Pkg.project().dependencies["CrowdPhot"] |> x -> Base.PkgId(x, "CrowdPhot") |> Base.root_module))' || true
julia --project=$B/project -e 'using Pkg; Pkg.status()'
ROOT=$B/dumo
mkdir -p "$ROOT"
printf '[paths]\noutput_root = %s\n' "$ROOT" > "$ROOT/config.ini"
roman-phot --config "$ROOT/config.ini" --visit-id 0100601001001003006 --exposures 1 --scas 1 \
  --crowdphot on --crowdphot-image dumo --crowdphot-epsf-stars 3000 --crowdphot-epsf-min-snr 50 --crowdphot-epsf-cycles 2 --crowdphot-refit-epsf \
  --crowdphot-keep $B/keep
