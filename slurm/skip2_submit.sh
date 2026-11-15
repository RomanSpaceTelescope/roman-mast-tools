#!/bin/bash
# Chain the first-2-resultants-dropped rerun: plan -> L1->L2 (93 files) -> CrowdPhot data + dumo -> L-flats, movies.
# Usage: cd repo; source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"; bash slurm/skip2_submit.sh
set -euo pipefail
J1=$(sbatch --parsable --export=ALL slurm/skip2_plan.sbatch)
J2=$(sbatch --parsable --export=ALL --dependency=afterok:$J1 slurm/skip2_l1.sbatch)
J3D=$(sbatch --parsable --export=ALL,IMG=data --dependency=afterany:$J2 --job-name=skip2-phot-data slurm/skip2_phot.sbatch)
J3U=$(sbatch --parsable --export=ALL,IMG=dumo --dependency=afterany:$J2 --job-name=skip2-phot-dumo slurm/skip2_phot.sbatch)
J4=$(sbatch --parsable --export=ALL --dependency=afterany:$J3D:$J3U slurm/skip2_post.sbatch)
echo "plan $J1  l1 $J2  phot data $J3D dumo $J3U  post $J4"
