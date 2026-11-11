#!/bin/bash
# Route R2 (CAR-94 re-flat) for one model release: reflat (array over SCAs) -> merge ->
# corrected tables (factor_r2a, factor_r2b) -> roman-trend runs.
# Needs the release's R1 factor parts (submit_pipeline.sh) and car94/flatstats.
# Run from the repo root:  bash notebooks/ice_public/submit_r2.sh [VERSION] [AFTER_JOB]
set -euo pipefail
source "${ROMAN_PHOT_ENV:-$HOME/env.sh}" >/dev/null 2>&1 || true
export STPSF_PATH=/home/mrizzo/stpsf-data
V=${1:-v3}
AFTER=${2:-}
P=s3-nexus/01043
CAT=$P/catalog_ice
R=$P/analysis/ice_public
L=$R/logs
dep() { [ -n "$1" ] && echo "--dependency=afterok:$1" || true; }
sb() { sbatch --parsable --chdir="$PWD" --output="$L/%x-%A_%a.out" --export=ALL "$@"; }
F=$R/$V/reflat
A=$(sb -p cpu-lg -c 2 --mem=40G -t 03:00:00 -J ice-reflat-$V --array=1-18 $(dep "$AFTER") --wrap \
    "roman-ice-public reflat $CAT --factors $R/$V/factors --stats $R/car94/flatstats --version $V \
     --sca \$SLURM_ARRAY_TASK_ID --out-dir $F")
M=$(sb -p cpu-lg -c 1 --mem=30G -t 01:00:00 -J ice-reflat-merge-$V --dependency=afterok:$A --wrap \
    "roman-ice-public reflat $CAT --factors $R/$V/factors --stats $R/car94/flatstats --version $V \
     --merge --out-dir $F")
TOPT="--drop-exposures F062:1:EP3 --sources $R/snapshot/stars.csv --cell 1024"
for col in factor_r2a factor_r2b; do
  out=$P/icecorr_${V}_${col}
  C=$(sb -p cpu-lg -c 1 --mem=50G -t 02:00:00 -J ice-apply-$V-$col --dependency=afterok:$M --wrap \
      "roman-ice-public apply $CAT --factors $F --column $col --out-dir $out")
  tag=${col#factor_}
  for fx in "aper_dumo_ee:--ee-correct" "aper_dumo:"; do
    IFS=: read -r ft opt <<< "$fx"
    for seg in auto none; do
      sb -p mem-lg -c 8 --mem=100G -t 04:00:00 -J "ice-tr-${tag^^}_${V}_${ft}_${seg}" \
         --dependency=afterok:$C --wrap \
         "roman-trend $out --flux aper_dumo $TOPT $opt --segments $seg \
          --out-dir $R/trends/${tag^^}_${V}_${ft}_${seg}" > /dev/null
    done
  done
done
echo "reflat $A, merge $M"
