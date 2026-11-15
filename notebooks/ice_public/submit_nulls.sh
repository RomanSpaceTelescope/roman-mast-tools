#!/bin/bash
# Null tests and error-budget runs for release v3 (framework doc, "Why the result can be
# trusted" 1, 2, 6): the model evaluated at the wrong place / resolution / time, or with
# WFI01's throughput, through the same route as R1 (factors -> apply -> roman-trend
# aper_dumo, segments auto), then one scorecard with R0 and R1_v3.
# Run from the repo root:  bash notebooks/ice_public/submit_nulls.sh [NAMES...]
set -euo pipefail
source "${ROMAN_PHOT_ENV:-$HOME/env.sh}" >/dev/null 2>&1 || true
export STPSF_PATH=/home/mrizzo/stpsf-data
P=s3-nexus/01043
CAT=$P/catalog_ice
R=$P/analysis/ice_public
N=$R/nulls
L=$N/logs
SEDS=$R/snapshot/seds/01043_seds.npz
mkdir -p $L
sb() { sbatch --parsable --chdir="$PWD" --output="$L/%x-%A_%a.out" --export=ALL "$@"; }
# name:factors options
ALL=("sca1:--null sca+1" "sca9:--null sca+9" "rot180:--null rot180" "shift64:--null shift:64"
     "shift256:--null shift:256" "shift1024:--null shift:1024" "bin64:--null bin:64"
     "bin256:--null bin:256" "bin4096:--null bin:4096" "trev:--null time:reverse"
     "tput1:--throughput-sca 1")
TOPT="--drop-exposures F062:1:EP3 --sources $R/snapshot/stars.csv --cell 1024"
TR=()
for spec in "${ALL[@]}"; do
  name=${spec%%:*}; opt=${spec#*:}
  if [ $# -gt 0 ] && [[ ! " $* " =~ " $name " ]]; then continue; fi
  F=$N/$name/factors
  case $name in bin256|bin4096) T=08:00:00;; bin64) T=03:00:00;; *) T=01:00:00;; esac
  A=$(sb -p cpu-lg -c 1 --mem=30G -t $T -J ice-null-fac-$name --array=1-18 --wrap \
      "roman-ice-public factors $CAT --version v3 --sca \$SLURM_ARRAY_TASK_ID --seds $SEDS \
       --sources $R/snapshot/stars.csv $opt --out-dir $F")
  M=$(sb -p cpu-lg -c 1 --mem=30G -t 01:00:00 -J ice-null-merge-$name --dependency=afterok:$A --wrap \
      "roman-ice-public factors $CAT --version v3 --merge --out-dir $F")
  out=$P/icecorr_null_$name
  C=$(sb -p cpu-lg -c 1 --mem=50G -t 02:00:00 -J ice-null-apply-$name --dependency=afterok:$M --wrap \
      "roman-ice-public apply $CAT --factors $F --column factor --out-dir $out")
  j=$(sb -p mem-lg -c 8 --mem=100G -t 04:00:00 -J ice-null-tr-$name --dependency=afterok:$C --wrap \
      "roman-trend $out --flux aper_dumo $TOPT --segments auto --out-dir $N/trends/N_${name}_aper_dumo_auto")
  TR+=($j); echo "$name: factors $A merge $M apply $C trend $j"
done
DEP=$(IFS=:; echo "${TR[*]}")
S=$(sb -p cpu-lg -c 1 --mem=8G -t 00:30:00 -J ice-null-score --dependency=afterany:$DEP --wrap \
    "bash -lc 'cd $PWD; roman-ice-public score R0_aper_dumo_auto=$R/trends/R0_aper_dumo_auto \
     R1_v3_aper_dumo_auto=$R/trends/R1_v3_aper_dumo_auto \$(for d in $N/trends/*; do echo \"\$(basename \$d)=\$d\"; done) \
     --out-dir $N/score'")
echo "score $S"
