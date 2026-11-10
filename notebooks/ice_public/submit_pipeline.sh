#!/bin/bash
# Public ice model vs 1043, route R0 (raw) and R1 (model only) for model releases.
# catalog_ice -> star list -> SEDs -> factors per release (18-task arrays) -> merge
# -> corrected detection tables -> roman-trend runs.
# Run from the repo root:  bash notebooks/ice_public/submit_pipeline.sh [AFTER_JOB] [VERSIONS]
#   AFTER_JOB: job id the first step waits for (e.g. the roman-catalog job)
#   VERSIONS:  default "v1 v2 v3"
# SEDs (2026-11-06): Pickles x CCM89 by default (SED_KIND=pickles): roman-seds -> v3 factors with
# the roman-seds SEDs (only to ice-correct the Roman means) -> fit_seds.py with the newest
# calib/wfi_zp_correction_*.ecsv (ZP_TABLE=...) -> every release's factors. Names carry
# SEDTAG (default pickleszp). SED_KIND=pivot SEDTAG= = the old roman-seds pivot SEDs.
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
SED_KIND=${SED_KIND:-pickles}
SEDTAG=${SEDTAG-pickleszp}
ZP_TABLE=${ZP_TABLE:-$(ls calib/wfi_zp_correction_*.ecsv | sort | tail -1)}
SED_DEP=$E
if [ "$SED_KIND" = pickles ]; then
  B=$R/snapshot/seds_boot_factors
  BA=$(sb -p cpu-lg -c 1 --mem=30G -t 02:00:00 -J ice-fac-boot --array=1-18 --dependency=afterok:$E --wrap \
      "roman-ice-public factors $CAT --version v3 --sca \$SLURM_ARRAY_TASK_ID --seds $SEDS \
       --sources $R/snapshot/stars.csv --out-dir $B")
  BM=$(sb -p cpu-lg -c 1 --mem=30G -t 01:00:00 -J ice-merge-boot --dependency=afterok:$BA --wrap \
      "roman-ice-public factors $CAT --version v3 --merge --out-dir $B")
  PK=$R/snapshot/seds_$SEDTAG
  SED_DEP=$(sb -p mem-lg -c 8 --mem=100G -t 04:00:00 -J ice-pickles --dependency=afterok:$BM --wrap \
      "bash -c 'source ~/env.sh; $PY -I notebooks/ice_public/fit_seds.py $R/snapshot/seds/01043_sed_sources.csv \
       $SEDS $PK --factors $B/factors.parquet --zp-correction $ZP_TABLE && \
       $PY -I notebooks/ice_public/plot_sed_samples.py $R/snapshot/seds/01043_sed_sources.csv $PK/sed_samples.png \
       --sed pivot=$SEDS --sed pickles=$PK/01043_seds.npz --fit $PK/sed_fit.csv --zp-dmag $PK/roman_zp_dmag.csv'")
  SEDS=$PK/01043_seds.npz
else
  SED_DEP=$(sb -p mem-int --mem=20G -t 00:30:00 -J ice-sedplot --dependency=afterok:$E --wrap \
      "$PY -I notebooks/ice_public/plot_sed_samples.py $R/snapshot/seds/01043_sed_sources.csv \
       $R/snapshot/seds/sed_samples.png --sed pivot=$SEDS")
fi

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
for rel in $VERSIONS; do
  v=$rel$SEDTAG
  F=$R/$v/factors
  A=$(sb -p cpu-lg -c 1 --mem=30G -t 02:00:00 -J ice-fac-$v --array=1-18 --dependency=afterok:$SED_DEP --wrap \
      "roman-ice-public factors $CAT --version $rel --sca \$SLURM_ARRAY_TASK_ID --seds $SEDS \
       --sources $R/snapshot/stars.csv --out-dir $F")
  M=$(sb -p cpu-lg -c 1 --mem=30G -t 01:00:00 -J ice-merge-$v --dependency=afterok:$A --wrap \
      "roman-ice-public factors $CAT --version $rel --merge --out-dir $F")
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
