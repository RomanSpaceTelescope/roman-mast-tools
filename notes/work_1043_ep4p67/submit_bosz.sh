#!/bin/bash
# 1043 through EP4 P7 with BOSZ + MIST + Bayestar19 SED fits (model_seds/full) instead of Pickles+zp
# (2026-11-07). Catalog, COG and the R0 trend are reused from submit_chain.sh's run.
# factors (array) -> merge -> apply -> R1 trends auto/none -> score (vs Pickles+zp) -> money + per-SCA plots.
# Run from the repo root: bash notes/work_1043_ep4p67/submit_bosz.sh
set -euo pipefail
source ~/env.sh >/dev/null 2>&1 || true
export PATH=$HOME/.conda/envs/roman-mast-tools/bin:$PATH
export MAST_API_TOKEN="$(cat mast_api_token.txt)"
export STPSF_PATH=/home/mrizzo/stpsf-data
P=s3-nexus/01043; CAT=$P/catalog_ice; R=$P/analysis/ice_public; L=$R/logs; T=$R/trends
QE=/mnt/roman-science-internal/eswitzer/QE_reference/QE2a_flight_qe_sca256_v3.h5
SEDS=$R/model_seds/full/01043_seds.npz
STARS=$R/snapshot/stars.csv
sb() { sbatch --parsable --chdir="$PWD" --output="$L/%x-%A_%a.out" --export=ALL "$@"; }
v=v3boszqe_noS0_p7; F=$R/$v/factors; out=$P/icecorr_${v}_factor; pk=v3pickleszpqe_noS0_p7
FA=$(sb -p cpu-lg -c 1 --mem=30G -t 02:00:00 -J bz-fac --array=1-18 --wrap \
     "roman-ice-public factors $CAT --version v3 --qe $QE --qe-mode noS0 --sca \$SLURM_ARRAY_TASK_ID \
      --seds $SEDS --sources $STARS --out-dir $F")
FM=$(sb -p cpu-lg -c 1 --mem=30G -t 01:00:00 -J bz-fac-merge --dependency=afterok:$FA --wrap \
     "roman-ice-public factors $CAT --version v3 --merge --out-dir $F")
AP=$(sb -p cpu-lg -c 1 --mem=50G -t 02:00:00 -J bz-apply --dependency=afterok:$FM --wrap \
     "roman-ice-public apply $CAT --factors $F --column factor --out-dir $out")
TOPT="--flux aper_dumo --drop-exposures F062:1:EP3 --sources $STARS --cell 1024 --cog-correct --cog-radius 10"
T1=$(sb -p mem-lg -c 8 --mem=100G -t 04:00:00 -J bz-tr-R1 --dependency=afterok:$AP --wrap \
     "roman-trend $out $TOPT --segments auto --out-dir $T/R1_${v}_aper_dumo_cog10_auto")
T2=$(sb -p mem-lg -c 8 --mem=100G -t 04:00:00 -J bz-tr-R1n --dependency=afterok:$AP --wrap \
     "roman-trend $out $TOPT --segments none --out-dir $T/R1_${v}_aper_dumo_cog10_none")
MO=$R/money/${v}_aper_dumo_cog10
SC=$(sb -p cpu-lg -c 4 --mem=40G -t 02:00:00 -J bz-score --dependency=afterok:$T1:$T2 --wrap \
     "bash -lc 'set -e; cd $PWD; roman-ice-public score --out-dir $R/score_p7_bosz \
        R0_aper_dumo_cog10_auto_p7=$T/R0_aper_dumo_cog10_auto_p7 \
        R1_${pk}_aper_dumo_cog10_auto=$T/R1_${pk}_aper_dumo_cog10_auto \
        R1_${pk}_aper_dumo_cog10_none=$T/R1_${pk}_aper_dumo_cog10_none \
        R1_${v}_aper_dumo_cog10_auto=$T/R1_${v}_aper_dumo_cog10_auto \
        R1_${v}_aper_dumo_cog10_none=$T/R1_${v}_aper_dumo_cog10_none;
      roman-ice-public plots --raw $T/R0_aper_dumo_cog10_auto_p7 --corr $T/R1_${v}_aper_dumo_cog10_auto \
        --scorecard $R/score_p7_bosz/scorecard.csv --model-last-utc 2026-10-29T15:03 \
        --label \"1043 through EP4 P7, v3 + BOSZ QE noS0, COG10\" --out-dir $MO;
      python -I notebooks/ice_public/plot_sca_model.py $T/R0_aper_dumo_cog10_auto_p7 $T/R1_${v}_aper_dumo_cog10_auto \
        $MO/sca_model --label \"1043 EP3 P1-EP4 P7, v3 BOSZ QE noS0, COG10\"'")
echo "factors $FA/$FM apply $AP trends $T1 $T2 score+plots $SC"
