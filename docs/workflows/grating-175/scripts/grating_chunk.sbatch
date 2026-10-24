#!/bin/bash
# one SCA file per array task, file index = OFFSET + SLURM_ARRAY_TASK_ID (arrays are capped at 1001)
set -euo pipefail
source "$ROMAN_PHOT_ENV"
OFF=$1; shift
exec roman-psf-grating "$@" --slurm-array --task $((OFF + SLURM_ARRAY_TASK_ID))
