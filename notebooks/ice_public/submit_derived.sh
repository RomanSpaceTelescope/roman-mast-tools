#!/bin/bash
# A star-calibrated derived release (v3 + a roman_ice_phase.py mode-amplitude shift)
# through route R1: build release -> factors (array over SCAs) -> merge -> apply ->
# trends (aper_dumo +- EE, auto / none) -> rescore -> money plots + spectra + stars.
# Run from the repo root:
#   bash notebooks/ice_public/submit_derived.sh TAG FIT_DIR VARIANT [FOLD]
#   e.g. bash notebooks/ice_public/submit_derived.sh v3m10 \
#            s3-nexus/01043/analysis/ice_public/phase_led12/aper_dumo_modes_rcs0.05 m10
set -euo pipefail
source "${ROMAN_PHOT_ENV:-$HOME/env.sh}" >/dev/null 2>&1 || true
export STPSF_PATH=/home/mrizzo/stpsf-data
PY=$HOME/.conda/envs/roman-mast-tools/bin/python
TAG=$1; FIT=$2; VAR=$3; FOLD=${4:-all}
P=s3-nexus/01043
CAT=$P/catalog_ice
R=$P/analysis/ice_public
L=$R/logs
REL=$R/releases/$TAG
SEDS=$R/snapshot/seds/01043_seds.npz
T=$R/trends
mkdir -p $L
sb() { sbatch --parsable --chdir="$PWD" --output="$L/%x-%A_%a.out" --export=ALL "$@"; }

B=$(sb -p cpu-lg -c 1 --mem=8G -t 01:00:00 -J ice-rel-$TAG --wrap \
    "$PY -I notebooks/ice_public/make_derived_release.py $FIT/fits/${VAR}__${FOLD}.json $FIT/phase.json $REL")
F=$R/$TAG/factors
A=$(sb -p cpu-lg -c 1 --mem=30G -t 02:00:00 -J ice-fac-$TAG --array=1-18 --dependency=afterok:$B --wrap \
    "roman-ice-public factors $CAT --version $REL --sca \$SLURM_ARRAY_TASK_ID --seds $SEDS \
     --sources $R/snapshot/stars.csv --out-dir $F")
M=$(sb -p cpu-lg -c 1 --mem=30G -t 01:00:00 -J ice-merge-$TAG --dependency=afterok:$A --wrap \
    "roman-ice-public factors $CAT --version $REL --merge --out-dir $F")
out=$P/icecorr_${TAG}_factor
C=$(sb -p cpu-lg -c 1 --mem=50G -t 02:00:00 -J ice-apply-$TAG --dependency=afterok:$M --wrap \
    "roman-ice-public apply $CAT --factors $F --column factor --out-dir $out")
TOPT="--drop-exposures F062:1:EP3 --sources $R/snapshot/stars.csv --cell 1024"
TR=()
for spec in "aper_dumo:aper_dumo:" "aper_dumo_ee:aper_dumo:--ee-correct"; do
  IFS=: read -r tag flux opt <<< "$spec"
  for seg in auto none; do
    j=$(sb -p mem-lg -c 8 --mem=100G -t 04:00:00 -J "ice-tr-R1_${TAG}_${tag}_$seg" --dependency=afterok:$C --wrap \
        "roman-trend $out --flux $flux $TOPT $opt --segments $seg --out-dir $T/R1_${TAG}_${tag}_$seg")
    TR+=($j)
  done
done
DEP=$(IFS=:; echo "${TR[*]}")
MO=$R/money/${TAG}_aper_dumo
S=$(sb -p cpu-lg -c 4 --mem=40G -t 03:00:00 -J ice-money-$TAG --dependency=afterok:$DEP --wrap \
    "bash -lc 'set -e; cd $PWD; roman-ice-public score \$(for d in $T/*; do echo \"\$(basename \$d)=\$d\"; done) --out-dir $R/score;
     roman-ice-public plots --raw $T/R0_aper_dumo_auto --corr $T/R1_${TAG}_aper_dumo_auto --scorecard $R/score/scorecard.csv \
       --model-last-utc 2026-10-29T15:03 --label \"1043, v3 + $VAR (stars + RCS)\" --out-dir $MO;
     roman-ice-public spectrum --raw $T/R0_aper_dumo_auto --corr $T/R1_${TAG}_aper_dumo_auto --version $REL --compare v3 --out-dir $MO;
     roman-ice-public stars --corr-table $out --factors $F --out-dir $MO/stars'")
echo "release $B, factors $A, merge $M, apply $C, trends ${TR[*]}, money $S"
