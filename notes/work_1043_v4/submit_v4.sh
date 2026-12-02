#!/bin/bash
# v4 (car-190, released 2026-11-28, fitted to 2026-11-18 21:29) scorecard on 1043 EP3 -> EP5.
# Same recipe as notes/work_1043_ep4p67/submit_bosz.sh (BOSZ SEDs, flight QE noS0, aper_dumo, COG 10 px),
# but on a grown copy of the catalog (catalog_ice_ep5) so v3 and v4 are scored on the same detections.
# copy+update catalog | COG of new exposures -> factors v3, v4 -> apply -> trends R0, R1 v3, R1 v4 -> score.
# Run from the repo root: bash notes/work_1043_v4/submit_v4.sh
set -euo pipefail
source ~/env.sh >/dev/null 2>&1 || true
export PATH=$HOME/.conda/envs/roman-mast-tools/bin:$PATH
export MAST_API_TOKEN="$(cat mast_api_token.txt)"
export STPSF_PATH=/home/mrizzo/stpsf-data
P=s3-nexus/01043; CAT0=$P/catalog_ice; CAT=$P/catalog_ice_ep5; R=$P/analysis/ice_public; L=$R/logs; T=$R/trends
QE=/mnt/roman-science-internal/eswitzer/QE_reference/QE2a_flight_qe_sca256_v3.h5
SEDS=$R/model_seds/full/01043_seds.npz
STARS=$R/snapshot/stars.csv
sb() { sbatch --parsable --chdir="$PWD" --output="$L/%x-%A_%a.out" --export=ALL "$@"; }

CA=$(sb -p mem-lg -c 8 --mem=100G -t 06:00:00 -J v4-catalog --wrap \
     "set -e; [ -d $CAT ] || cp -r $CAT0 $CAT; roman-catalog $P --update --select EP3 --select EP4 --select EP5 \
      --exclude 'EP4 O1' --out-dir $CAT")
CG=$(sb -p cpun-2xlg -c 8 --mem=28G -t 02:00:00 -J v4-cog --array=0-131%30 --wrap \
     "roman-cog $P --out-dir $P/analysis/cog --select 0104304 0104305 --dumo --workers 6 --slurm-array")
CM=$(sb -p mem-int -c 1 --mem=8G -t 00:30:00 -J v4-cog-merge --dependency=afterok:$CG --wrap \
     "roman-cog $P --out-dir $P/analysis/cog --merge")

TOPT="--flux aper_dumo --drop-exposures F062:1:EP3 --sources $STARS --cell 1024 --cog-correct --cog-radius 10"
T0=$(sb -p mem-lg -c 8 --mem=100G -t 04:00:00 -J v4-tr-R0 --dependency=afterok:$CA:$CM --wrap \
     "roman-trend $CAT $TOPT --segments auto --out-dir $T/R0_aper_dumo_cog10_auto_ep5")
DEPS=$T0
for ver in v3 v4; do
  v=${ver}boszqe_noS0_ep5; F=$R/$v/factors; out=$P/icecorr_${v}_factor
  FA=$(sb -p cpu-lg -c 1 --mem=30G -t 02:00:00 -J $ver-fac --array=1-18 --dependency=afterok:$CA --wrap \
       "roman-ice-public factors $CAT --version $ver --qe $QE --qe-mode noS0 --sca \$SLURM_ARRAY_TASK_ID \
        --seds $SEDS --sources $STARS --out-dir $F")
  FM=$(sb -p cpu-lg -c 1 --mem=30G -t 01:00:00 -J $ver-fac-merge --dependency=afterok:$FA --wrap \
       "roman-ice-public factors $CAT --version $ver --merge --out-dir $F")
  AP=$(sb -p cpu-lg -c 1 --mem=50G -t 02:00:00 -J $ver-apply --dependency=afterok:$FM --wrap \
       "roman-ice-public apply $CAT --factors $F --column factor --out-dir $out")
  for seg in auto none; do
    J=$(sb -p mem-lg -c 8 --mem=100G -t 04:00:00 -J $ver-tr-$seg --dependency=afterok:$AP:$CM --wrap \
        "roman-trend $out $TOPT --segments $seg --out-dir $T/R1_${v}_aper_dumo_cog10_$seg")
    DEPS=$DEPS:$J
  done
done
SC=$(sb -p cpu-lg -c 4 --mem=40G -t 02:00:00 -J v4-score --dependency=afterok:$DEPS --wrap \
     "bash -lc 'set -e; cd $PWD; roman-ice-public score --out-dir $R/score_ep5_v3v4 \
        R0_aper_dumo_cog10_auto_ep5=$T/R0_aper_dumo_cog10_auto_ep5 \
        R1_v3boszqe_noS0_ep5_aper_dumo_cog10_auto=$T/R1_v3boszqe_noS0_ep5_aper_dumo_cog10_auto \
        R1_v3boszqe_noS0_ep5_aper_dumo_cog10_none=$T/R1_v3boszqe_noS0_ep5_aper_dumo_cog10_none \
        R1_v4boszqe_noS0_ep5_aper_dumo_cog10_auto=$T/R1_v4boszqe_noS0_ep5_aper_dumo_cog10_auto \
        R1_v4boszqe_noS0_ep5_aper_dumo_cog10_none=$T/R1_v4boszqe_noS0_ep5_aper_dumo_cog10_none;
      for ver in v3 v4; do roman-ice-public plots --raw $T/R0_aper_dumo_cog10_auto_ep5 \
        --corr $T/R1_\${ver}boszqe_noS0_ep5_aper_dumo_cog10_auto --scorecard $R/score_ep5_v3v4/scorecard.csv \
        --label \"1043 EP3 P1-EP5, \$ver + BOSZ QE noS0, COG10\" --out-dir $R/money/\${ver}boszqe_noS0_ep5_aper_dumo_cog10; done'")
echo "catalog $CA cog $CG/$CM R0 $T0 score $SC"
