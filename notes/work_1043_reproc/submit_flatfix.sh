#!/bin/bash
# Undo the CRDS time-dependent flats on the 1043 reprocessing: factors from flat medians -> apply -> roman-trend.
# Run from repo root after flat_medians merge: bash notes/work_1043_reproc/submit_flatfix.sh DEPJOB
set -euo pipefail
source ~/env.sh >/dev/null 2>&1 || true
export PATH=$HOME/.conda/envs/roman-mast-tools/bin:$PATH
NEWP=s3-nexus/01043/reproc_nozp_noflat_20261207/01043
CAT=$NEWP/catalog_ice; R=$NEWP/analysis/ice_public; T=$R/trends; FM=$NEWP/analysis/flat_medians; L=$FM/logs
STARS=s3-nexus/01043/analysis/ice_public/snapshot/stars.csv
FF=$FM/flatfix_factors
sb() { sbatch --parsable --chdir="$PWD" --output="$L/%x-%j.out" --export=ALL "$@"; }
MK=$(sb -p cpun-2xlg -c 2 --mem=120G -t 01:00:00 -J ff-make ${1:+--dependency=afterok:$1} --wrap \
  "python -I scripts/ice_reproc1043/make_flat_factors.py $FM/flat_medians.csv $CAT $R/v4boszqe_noS0/factors/factors.parquet $FF")
TOPT="--flux aper_dumo --drop-exposures F062:1:EP3 --sources $STARS --cell 1024 --cog-correct --cog-radius 10 --segments auto"
for col in factor factor_cell factor_icenorm; do
  out=$NEWP/flatfix_${col}
  AP=$(sb -p cpun-2xlg -c 2 --mem=120G -t 03:00:00 -J ff-apply-$col --dependency=afterok:$MK --wrap \
       "roman-ice-public apply $CAT --factors $FF --column $col --out-dir $out")
  TR=$(sb -p cpun-2xlg -c 8 --mem=170G -t 06:00:00 -J ff-tr-$col --dependency=afterok:$AP --wrap \
       "roman-trend $out $TOPT --out-dir $T/R0f_${col}_aper_dumo_cog10_auto")
  echo "$col apply $AP trend $TR"
done
echo "make $MK"
