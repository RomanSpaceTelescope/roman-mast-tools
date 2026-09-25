#!/bin/bash
# One-off: precompute STPSF aperture corrections for every filter x SCA into
# $ROMAN_APCORR_CACHE_DIR, so photometry tasks never compute PSFs (a cold
# cache costs each SCA task 9 STPSF PSFs and a lot of RAM).
#   sbatch --export=ALL,ROMAN_PHOT_ENV=$PWD/env.sh slurm/warm_cache.sbatch
#SBATCH --job-name=roman-apcorr-warm
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=04:00:00
set -euo pipefail
: "${ROMAN_PHOT_ENV:?}"
source "$ROMAN_PHOT_ENV"
roman-phot-batch warm-cache --filters "${FILTERS:-F062,F087,F106,F129,F158,F184,F213,F146}" \
    --aper "${APER:-2.5}"
