#!/bin/bash
# 1043 EP4 P6 + P7 (2026-11-06): after roman-phot (report job $1) ->
#   roman-catalog --update catalog_ice  |  roman-cog on the new exposures -> merge
#   -> v3 pickleszp flight-QE noS0 factors (array) -> merge -> apply
#   -> roman-trend R0 / R1 with --cog-correct --cog-radius 10, --segments auto -> score.
# New outputs carry the suffix _p7 so the runs through EP4 P5 stay for comparison.
# Run from the repo root: bash notes/work_1043_ep4p67/submit_chain.sh PHOT_REPORT_JOB
# CM=JOB: reuse a running cog merge job (skip the cog steps). Catalog on mem-lg: 28G OOM-killed the update (41817).
set -euo pipefail
source ~/env.sh >/dev/null 2>&1 || true
export PATH=$HOME/.conda/envs/roman-mast-tools/bin:$PATH
export MAST_API_TOKEN="$(cat mast_api_token.txt)"
export STPSF_PATH=/home/mrizzo/stpsf-data
AFTER=${1:-}; DEP=${AFTER:+--dependency=afterok:$AFTER}  # empty = phot already done
P=s3-nexus/01043; CAT=$P/catalog_ice; R=$P/analysis/ice_public; L=$R/logs; TAG=_p7
QE=/mnt/roman-science-internal/eswitzer/QE_reference/QE2a_flight_qe_sca256_v3.h5
SEDS=$R/snapshot/seds_pickleszp/01043_seds.npz
STARS=$R/snapshot/stars.csv
mkdir -p $L
sb() { sbatch --parsable --chdir="$PWD" --output="$L/%x-%A_%a.out" --export=ALL "$@"; }

# catalog: add the new exposures (selection EP3+EP4, minus EP4 O1, reused from the state file)
CA=${CA:-}; [ -n "$CA" ] || CA=$(sb -p mem-lg -c 8 --mem=100G -t 04:00:00 -J p7-catalog $DEP --wrap \
     "roman-catalog $P --update --out-dir $CAT")
# COG of the new exposures (own PSF): list -> one task per exposure -> merge
if [ -z "${CM:-}" ]; then
CC=$(sb -p mem-int -c 1 --mem=8G -t 00:20:00 -J p7-cog-count $DEP --wrap \
     "roman-cog $P --out-dir $P/analysis/cog --select 0104303 0104304 --count")
CG=$(sb -p cpun-2xlg -c 8 --mem=28G -t 02:00:00 -J p7-cog --array=0-69%20 --dependency=afterok:$CC --wrap \
     "roman-cog $P --out-dir $P/analysis/cog --select 0104303 0104304 --dumo --workers 6 --slurm-array")
CM=$(sb -p mem-int -c 1 --mem=8G -t 00:30:00 -J p7-cog-merge --dependency=afterok:$CG --wrap \
     "roman-cog $P --out-dir $P/analysis/cog --merge")
fi
# ice factors for every detection of the updated catalog (same stars + SEDs snapshot)
v=v3pickleszpqe_noS0$TAG; F=$R/$v/factors; out=$P/icecorr_${v}_factor
FA=$(sb -p cpu-lg -c 1 --mem=30G -t 02:00:00 -J p7-fac --array=1-18 --dependency=afterok:$CA --wrap \
     "roman-ice-public factors $CAT --version v3 --qe $QE --qe-mode noS0 --sca \$SLURM_ARRAY_TASK_ID \
      --seds $SEDS --sources $STARS --out-dir $F")
FM=$(sb -p cpu-lg -c 1 --mem=30G -t 01:00:00 -J p7-fac-merge --dependency=afterok:$FA --wrap \
     "roman-ice-public factors $CAT --version v3 --merge --out-dir $F")
AP=$(sb -p cpu-lg -c 1 --mem=50G -t 02:00:00 -J p7-apply --dependency=afterok:$FM --wrap \
     "roman-ice-public apply $CAT --factors $F --column factor --out-dir $out")
TOPT="--flux aper_dumo --drop-exposures F062:1:EP3 --sources $STARS --cell 1024 --cog-correct --cog-radius 10"
T0=$(sb -p mem-lg -c 8 --mem=100G -t 04:00:00 -J p7-tr-R0 --dependency=afterok:$CA:$CM --wrap \
     "roman-trend $CAT $TOPT --segments auto --out-dir $R/trends/R0_aper_dumo_cog10_auto$TAG")
T1=$(sb -p mem-lg -c 8 --mem=100G -t 04:00:00 -J p7-tr-R1 --dependency=afterok:$AP:$CM --wrap \
     "roman-trend $out $TOPT --segments auto --out-dir $R/trends/R1_${v}_aper_dumo_cog10_auto")
T2=$(sb -p mem-lg -c 8 --mem=100G -t 04:00:00 -J p7-tr-R1n --dependency=afterok:$AP:$CM --wrap \
     "roman-trend $out $TOPT --segments none --out-dir $R/trends/R1_${v}_aper_dumo_cog10_none")
SC=$(sb -p mem-int -c 1 --mem=20G -t 01:00:00 -J p7-score --dependency=afterok:$T0:$T1:$T2 --wrap \
     "roman-ice-public score --out-dir $R/score$TAG \
      R0_aper_dumo_cog10_auto=$R/trends/R0_aper_dumo_cog10_auto \
      R0_aper_dumo_cog10_auto$TAG=$R/trends/R0_aper_dumo_cog10_auto$TAG \
      R1_v3_aper_dumo_cog10_auto=$R/trends/R1_v3_aper_dumo_cog10_auto \
      R1_${v}_aper_dumo_cog10_auto=$R/trends/R1_${v}_aper_dumo_cog10_auto \
      R1_${v}_aper_dumo_cog10_none=$R/trends/R1_${v}_aper_dumo_cog10_none")
echo "catalog $CA cog ${CC:-}/${CG:-}/$CM factors $FA/$FM apply $AP trends $T0 $T1 $T2 score $SC"
