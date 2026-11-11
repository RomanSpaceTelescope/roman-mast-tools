#!/bin/bash
# factors (release $VERSION, default v3) with the flight QE (eswitzer QE2a, per 16 px superpixel) in the band weight,
# modes (QE_SPECS="mode:tput ...", tput = notes/work_qe/tput_flightqe_<tput>.npz), -> apply -> roman-trend -> rescore with the existing runs.
# AFTER=JOB: the factor arrays wait for it (e.g. the fit_seds job). notes/ice_public_flight_qe_2026-11-03.md.  Run from the repo root: bash notebooks/ice_public/submit_qe.sh
set -euo pipefail
source "${ROMAN_PHOT_ENV:-$HOME/env.sh}" >/dev/null 2>&1 || true
export STPSF_PATH=/home/mrizzo/stpsf-data
QE=/mnt/roman-science-internal/eswitzer/QE_reference/QE2a_flight_qe_sca256_v3.h5
P=s3-nexus/01043; CAT=$P/catalog_ice; R=$P/analysis/ice_public; L=$R/logs
# SEDs: default the Pickles x CCM89 fit with the flux-scale (zp) correction (submit_pipeline.sh / fit_seds.py
# --zp-correction), run names +pickleszp; SEDS=$R/snapshot/seds/01043_seds.npz SEDTAG= = old pivot SEDs.
SEDS=${SEDS:-$R/snapshot/seds_pickleszp/01043_seds.npz}
SEDTAG=${SEDTAG-pickleszp}
[ -n "${AFTER:-}" ] || [ -f "$SEDS" ] || { echo "no SEDs at $SEDS (run fit_seds.py, see submit_pipeline.sh)"; exit 1; }
TOPT="--drop-exposures F062:1:EP3 --sources $R/snapshot/stars.csv --cell 1024"
sb() { sbatch --parsable --chdir="$PWD" --output="$L/%x-%A_%a.out" --export=ALL "$@"; }
TR=()
for spec in ${QE_SPECS:-shape: noS0:}; do
  IFS=: read -r mode tp <<< "$spec"
  v=$(echo ${VERSION:-v3} | tr + x)${SEDTAG:+$SEDTAG}qe_$mode${tp:+_$tp}; TPO=${tp:+--throughput-npz notes/work_qe/tput_flightqe_$tp.npz}; F=$R/$v/factors; out=$P/icecorr_${v}_factor
  A=$(sb -p cpu-lg -c 1 --mem=30G -t 02:00:00 -J ice-fac-$v --array=1-18 ${AFTER:+--dependency=afterok:$AFTER} --wrap \
      "roman-ice-public factors $CAT --version ${VERSION:-v3} --qe $QE --qe-mode $mode $TPO --sca \$SLURM_ARRAY_TASK_ID \
       --seds $SEDS --sources $R/snapshot/stars.csv --out-dir $F")
  M=$(sb -p cpu-lg -c 1 --mem=30G -t 01:00:00 -J ice-merge-$v --dependency=afterok:$A --wrap \
      "roman-ice-public factors $CAT --version ${VERSION:-v3} --merge --out-dir $F")
  C=$(sb -p cpu-lg -c 1 --mem=50G -t 02:00:00 -J ice-apply-$v --dependency=afterok:$M --wrap \
      "roman-ice-public apply $CAT --factors $F --column factor --out-dir $out")
  for fx in "aper_dumo_ee:aper_dumo:--ee-correct" "aper_dumo:aper_dumo:"; do
    IFS=: read -r tag flux opt <<< "$fx"
    for seg in auto none; do
      TR+=($(sb -p mem-lg -c 8 --mem=100G -t 04:00:00 -J ice-tr-${v}_${tag}_$seg --dependency=afterok:$C --wrap \
        "roman-trend $out --flux $flux $TOPT $opt --segments $seg --out-dir $R/trends/R1_${v}_${tag}_$seg"))
    done
  done
done
D=$(IFS=:; echo "${TR[*]}")
if [ -n "${NO_SCORE:-}" ]; then echo "trends $D"; exit 0; fi   # NO_SCORE=1: score later, once
S=$(sb -p cpu-lg -c 1 --mem=30G -t 01:00:00 -J ice-score-qe${VERSION:-} --dependency=afterok:$D --wrap \
    "roman-ice-public score \$(for d in $R/trends/*; do echo \"\$(basename \$d)=\$d\"; done) --out-dir $R/score")
echo "score job $S after $D"
