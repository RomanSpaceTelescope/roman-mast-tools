#!/bin/bash
# 1043 ice chain on MAST's L4 (romancal) catalogs of the roman_0104 reprocessing, instead of roman-phot.
#   aper04 (main): convert -> catalog -> star map -> v3/v4 factors -> flat (+ice) factors -> apply x5 -> trends -> score
#   psf (check):   convert -> catalog -> flat factors -> R0 / R0f trends
# Run from the repo root: bash notes/work_1043_l4/submit_l4.sh
set -euo pipefail
source ~/env.sh >/dev/null 2>&1 || true
export PATH=$HOME/.conda/envs/roman-mast-tools/bin:$PATH
export MAST_API_TOKEN="$(cat mast_api_token.txt)"
export STPSF_PATH=/home/mrizzo/stpsf-data
OLD=s3-nexus/01043/analysis/ice_public
NEWP=s3-nexus/01043/reproc_nozp_noflat_20261207/01043
PER=$NEWP/analysis/flat_medians/flatfix_factors_per_exposure_sca.csv
QE=/mnt/roman-science-internal/eswitzer/QE_reference/QE2a_flight_qe_sca256_v3.h5
S=scripts/ice_l4_1043
SEL="--select EP3 --select EP4 --select EP5 --select EP6 --exclude 'EP4 O1' --exclude 'EP5 O1' --exclude 'EP6 O1'"
TOPT="--drop-exposures F062:1:EP3 --cell 1024 --segments auto"
sb() { sbatch --parsable --chdir="$PWD" --output="$L/%x-%A_%a.out" --export=ALL "$@"; }

for var in aper04 psf; do
  P=$NEWP/l4_$var; CAT=$P/catalog; R=$P/analysis/ice_public; L=$R/logs; T=$R/trends; mkdir -p $L $T
  CV=$(sb -p cpun-2xlg -c 2 --mem=60G -t 08:00:00 -J l4-$var-convert --wrap \
       "roman-l4 convert $NEWP --star-flux $var --no-zp-correction --out-dir $P")
  CA=$(sb -p mem-big-st -c 8 --mem=400G -t 10:00:00 -J l4-$var-catalog --dependency=afterok:$CV --wrap \
       "roman-catalog $P $SEL --max-sources 0 --out-dir $CAT")
  MP=$(sb -p cpun-2xlg -c 2 --mem=120G -t 01:00:00 -J l4-$var-starmap --dependency=afterok:$CA --wrap \
       "python -I $S/l4_star_map.py s3-nexus/01043/catalog_ice_ep5/01043_catalog.csv $OLD/snapshot/stars.csv \
        $OLD/model_seds/full/01043_seds.npz $CAT/01043_catalog.csv $R/stars")
  ICE=""; FDEP=$MP
  if [ $var = aper04 ]; then
    for ver in v3 v4; do
      F=$R/${ver}boszqe_noS0/factors
      FA=$(sb -p cpu-lg -c 1 --mem=55G -t 03:00:00 -J l4-$ver-fac --array=1-18 --dependency=afterok:$MP --wrap \
           "roman-ice-public factors $CAT --version $ver --qe $QE --qe-mode noS0 --sca \$SLURM_ARRAY_TASK_ID \
            --seds $R/stars/seds_l4.npz --sources $R/stars/stars_l4.csv --out-dir $F")
      FM=$(sb -p cpu-lg -c 1 --mem=55G -t 01:00:00 -J l4-$ver-fac-merge --dependency=afterok:$FA --wrap \
           "roman-ice-public factors $CAT --version $ver --merge --out-dir $F")
      ICE="$ICE $ver=$F"; FDEP=$FDEP:$FM
    done
  fi
  FF=$R/flatfix_factors
  MK=$(sb -p cpun-2xlg -c 2 --mem=170G -t 02:00:00 -J l4-$var-flatfac --dependency=afterok:$FDEP --wrap \
       "python -I $S/l4_flat_factors.py $CAT/01043_detections.csv $PER $FF $ICE")
  T0=$(sb -p cpun-2xlg -c 8 --mem=170G -t 06:00:00 -J l4-$var-tr-R0 --dependency=afterok:$MP --wrap \
       "roman-trend $CAT $TOPT --sources $R/stars/stars_l4.csv --out-dir $T/R0_auto")
  DEPS=$T0; RUNS="R0=$T/R0_auto"
  COLS="factor"; [ $var = aper04 ] && COLS="factor ice_v3 ice_v3_flat ice_v4 ice_v4_flat"
  for col in $COLS; do
    out=$P/corr_$col
    AP=$(sb -p cpun-2xlg -c 2 --mem=120G -t 03:00:00 -J l4-$var-apply-$col --dependency=afterok:$MK --wrap \
         "roman-ice-public apply $CAT --factors $FF --column $col --out-dir $out")
    TR=$(sb -p cpun-2xlg -c 8 --mem=170G -t 06:00:00 -J l4-$var-tr-$col --dependency=afterok:$AP --wrap \
         "roman-trend $out $TOPT --sources $R/stars/stars_l4.csv --out-dir $T/R_${col}_auto")
    case $col in factor) nm=R0f;; ice_v?) nm=R1_${col#ice_}_asis;; *) v=${col#ice_}; nm=R1_${v%_flat}_flatfix;; esac
    DEPS=$DEPS:$TR; RUNS="$RUNS ${nm}_auto=$T/R_${col}_auto"
  done
  SC=$(sb -p cpu-lg -c 4 --mem=55G -t 02:00:00 -J l4-$var-score --dependency=afterok:$DEPS --wrap \
       "roman-ice-public score --out-dir $R/score $RUNS")
  echo "$var: convert $CV catalog $CA starmap $MP flatfac $MK R0 $T0 score $SC (deps $DEPS)"
done
