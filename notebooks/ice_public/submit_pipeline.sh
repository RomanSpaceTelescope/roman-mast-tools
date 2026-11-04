#!/bin/bash
# Public ice model vs 1043, route R0 (raw) and R1 (model only) for model releases.
# catalog_ice -> star list -> SEDs -> factors per release (18-task arrays) -> merge
# -> corrected detection tables -> roman-trend runs.
# Run from the repo root:  bash notebooks/ice_public/submit_pipeline.sh [AFTER_JOB] [VERSIONS]
#   AFTER_JOB: job id the first step waits for (e.g. the roman-catalog job)
#   VERSIONS:  default "v1 v2 v3"
set -euo pipefail
source "${ROMAN_PHOT_ENV:-$HOME/env.sh}" >/dev/null 2>&1 || true
export MAST_API_TOKEN="$(cat mast_api_token.txt)"
export STPSF_PATH=/home/mrizzo/stpsf-data
PY=$HOME/.conda/envs/roman-mast-tools/bin/python
P=s3-nexus/01043
CAT=$P/catalog_ice
R=$P/analysis/ice_public
L=$R/logs
mkdir -p $L $R/snapshot
AFTER=${1:-}
VERSIONS=${2:-"v1 v2 v3"}
dep() { [ -n "$1" ] && echo "--dependency=afterok:$1" || true; }
sb() { sbatch --parsable --chdir="$PWD" --output="$L/%x-%A_%a.out" --export=ALL "$@"; }

# 1. star list + SEDs (the snapshot)
S=$(sb -p cpu-lg -c 1 --mem=30G -t 01:00:00 -J ice-stars $(dep "$AFTER") --wrap \
    "$PY -I notebooks/ice_public/make_star_list.py $CAT/01043_catalog.csv $R/snapshot/stars.csv")
E=$(sb -p mem-lg -c 8 --mem=100G -t 04:00:00 -J ice-seds --dependency=afterok:$S --wrap \
    "roman-seds $CAT/01043_catalog.csv --stars $R/snapshot/stars.csv --out-dir $R/snapshot/seds")
SEDS=$R/snapshot/seds/01043_seds.npz

# 2. trends of the raw table (R0)
TOPT="--drop-exposures F062:1:EP3 --sources $R/snapshot/stars.csv --cell 1024"
trend() {   # name, input, flux, extra options, dependency
  sb -p mem-lg -c 8 --mem=100G -t 04:00:00 -J "ice-tr-$1" --dependency=afterok:$5 --wrap \
     "roman-trend $2 --flux $3 $TOPT $4 --out-dir $R/trends/$1"
}
declare -a FLUX=("aper_dumo_ee:aper_dumo:--ee-correct" "aper_dumo:aper_dumo:" "psf_dumo_ee:psf_dumo:--ee-correct")
for fx in "${FLUX[@]}"; do
  IFS=: read -r tag flux opt <<< "$fx"
  trend "R0_${tag}_auto" $CAT "$flux" "$opt --segments auto" $S
  trend "R0_${tag}_none" $CAT "$flux" "$opt --segments none" $S
done

# 3. per release: factors (array over SCAs) -> merge -> corrected table -> trends
for v in $VERSIONS; do
  F=$R/$v/factors
  A=$(sb -p cpu-lg -c 1 --mem=30G -t 02:00:00 -J ice-fac-$v --array=1-18 --dependency=afterok:$E --wrap \
      "roman-ice-public factors $CAT --version $v --sca \$SLURM_ARRAY_TASK_ID --seds $SEDS \
       --sources $R/snapshot/stars.csv --out-dir $F")
  M=$(sb -p cpu-lg -c 1 --mem=30G -t 01:00:00 -J ice-merge-$v --dependency=afterok:$A --wrap \
      "roman-ice-public factors $CAT --version $v --merge --out-dir $F")
  for col in factor factor_flat_sed; do
    out=$P/icecorr_${v}_${col}
    C=$(sb -p cpu-lg -c 1 --mem=50G -t 02:00:00 -J ice-apply-$v-$col --dependency=afterok:$M --wrap \
        "roman-ice-public apply $CAT --factors $F --column $col --out-dir $out")
    if [ "$col" = factor ]; then
      for fx in "${FLUX[@]}"; do
        IFS=: read -r tag flux opt <<< "$fx"
        trend "R1_${v}_${tag}_auto" $out "$flux" "$opt --segments auto" $C
        trend "R1_${v}_${tag}_none" $out "$flux" "$opt --segments none" $C
      done
    else
      trend "R1_${v}_flatsed_aper_dumo_ee_auto" $out aper_dumo "--ee-correct --segments auto" $C
    fi
  done
done
echo "stars $S, seds $E"
