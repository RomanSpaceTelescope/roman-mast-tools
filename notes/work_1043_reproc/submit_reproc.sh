#!/bin/bash
# Ice workflow (v3 + v4 car-190 public model, BOSZ SEDs, flight QE noS0, aper_dumo, COG 10 px) on the
# full 1043 roman-phot rerun of 2026-12-07 (no zp table, no L-flat, every exposure CRDS roman_0104).
# Same chain as notes/work_1043_v4/submit_v4.sh, with:
#   - new tree NEWP (roman-phot job 79501), all outputs under NEWP
#   - catalog = copy of catalog_ice_ep5 + roman-catalog --update -> every exposure is "changed" and re-read,
#     detections keep their roman_source_id, so snapshot/stars.csv and the BOSZ SEDs still apply
#   - EP6 added; EP5 O1 and EP6 O1 (lone F062 openers, like EP4 O1) excluded
# Run from the repo root: bash notes/work_1043_reproc/submit_reproc.sh
set -euo pipefail
source ~/env.sh >/dev/null 2>&1 || true
export PATH=$HOME/.conda/envs/roman-mast-tools/bin:$PATH
export MAST_API_TOKEN="$(cat mast_api_token.txt)"
export STPSF_PATH=/home/mrizzo/stpsf-data
OLD=s3-nexus/01043/analysis/ice_public
NEWP=s3-nexus/01043/reproc_nozp_noflat_20261207/01043
CAT0=s3-nexus/01043/catalog_ice_ep5; CAT=$NEWP/catalog_ice
R=$NEWP/analysis/ice_public; L=$R/logs; T=$R/trends
QE=/mnt/roman-science-internal/eswitzer/QE_reference/QE2a_flight_qe_sca256_v3.h5
SEDS=$OLD/model_seds/full/01043_seds.npz
STARS=$OLD/snapshot/stars.csv
mkdir -p $L $T
sb() { sbatch --parsable --chdir="$PWD" --output="$L/%x-%A_%a.out" --export=ALL "$@"; }

SEL="--select EP3 --select EP4 --select EP5 --select EP6 --exclude 'EP4 O1' --exclude 'EP5 O1' --exclude 'EP6 O1'"
CA=$(sb -p mem-big-st -c 8 --mem=400G -t 10:00:00 -J rp-catalog --wrap \
     "set -e; [ -d $CAT ] || cp -r $CAT0 $CAT; roman-catalog $NEWP --update $SEL --out-dir $CAT")
NC=$(roman-cog $NEWP --out-dir $NEWP/analysis/cog --select 0104303 0104304 0104305 0104306 --dumo --count)
CG=$(sb -p cpun-2xlg -c 8 --mem=28G -t 02:00:00 -J rp-cog --array=0-$((NC-1))%30 --wrap \
     "roman-cog $NEWP --out-dir $NEWP/analysis/cog --select 0104303 0104304 0104305 0104306 --dumo --workers 6 --slurm-array")
CM=$(sb -p mem-int -c 1 --mem=8G -t 00:30:00 -J rp-cog-merge --dependency=afterok:$CG --wrap \
     "roman-cog $NEWP --out-dir $NEWP/analysis/cog --merge")

TOPT="--flux aper_dumo --drop-exposures F062:1:EP3 --sources $STARS --cell 1024 --cog-correct --cog-radius 10"
T0=$(sb -p cpun-2xlg -c 8 --mem=170G -t 06:00:00 -J rp-tr-R0 --dependency=afterok:$CA:$CM --wrap \
     "roman-trend $CAT $TOPT --segments auto --out-dir $T/R0_aper_dumo_cog10_auto")
DEPS=$T0
for ver in v3 v4; do
  v=${ver}boszqe_noS0; F=$R/$v/factors; out=$NEWP/icecorr_${v}_factor
  FA=$(sb -p cpu-lg -c 1 --mem=55G -t 03:00:00 -J rp-$ver-fac --array=1-18 --dependency=afterok:$CA --wrap \
       "roman-ice-public factors $CAT --version $ver --qe $QE --qe-mode noS0 --sca \$SLURM_ARRAY_TASK_ID \
        --seds $SEDS --sources $STARS --out-dir $F")
  FM=$(sb -p cpu-lg -c 1 --mem=55G -t 01:00:00 -J rp-$ver-fac-merge --dependency=afterok:$FA --wrap \
       "roman-ice-public factors $CAT --version $ver --merge --out-dir $F")
  AP=$(sb -p cpun-2xlg -c 2 --mem=120G -t 03:00:00 -J rp-$ver-apply --dependency=afterok:$FM --wrap \
       "roman-ice-public apply $CAT --factors $F --column factor --out-dir $out")
  for seg in auto none; do
    J=$(sb -p cpun-2xlg -c 8 --mem=170G -t 06:00:00 -J rp-$ver-tr-$seg --dependency=afterok:$AP:$CM --wrap \
        "roman-trend $out $TOPT --segments $seg --out-dir $T/R1_${v}_aper_dumo_cog10_$seg")
    DEPS=$DEPS:$J
  done
done
SC=$(sb -p cpu-lg -c 4 --mem=55G -t 02:00:00 -J rp-score --dependency=afterok:$DEPS --wrap \
     "bash -lc 'set -e; cd $PWD; export PATH=$PATH; roman-ice-public score --out-dir $R/score_v3v4 \
        R0_aper_dumo_cog10_auto=$T/R0_aper_dumo_cog10_auto \
        R1_v3boszqe_noS0_aper_dumo_cog10_auto=$T/R1_v3boszqe_noS0_aper_dumo_cog10_auto \
        R1_v3boszqe_noS0_aper_dumo_cog10_none=$T/R1_v3boszqe_noS0_aper_dumo_cog10_none \
        R1_v4boszqe_noS0_aper_dumo_cog10_auto=$T/R1_v4boszqe_noS0_aper_dumo_cog10_auto \
        R1_v4boszqe_noS0_aper_dumo_cog10_none=$T/R1_v4boszqe_noS0_aper_dumo_cog10_none;
      for ver in v3 v4; do roman-ice-public plots --raw $T/R0_aper_dumo_cog10_auto \
        --corr $T/R1_\${ver}boszqe_noS0_aper_dumo_cog10_auto --scorecard $R/score_v3v4/scorecard.csv \
        --label \"1043 reproc 12-07 (roman_0104, no zp), EP3 P1-EP6, \$ver + BOSZ QE noS0, COG10\" \
        --out-dir $R/money/\${ver}boszqe_noS0_aper_dumo_cog10; done'")
echo "catalog $CA cog $CG ($NC tasks) merge $CM R0 $T0 deps $DEPS score $SC"
