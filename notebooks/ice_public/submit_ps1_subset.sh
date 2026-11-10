#!/bin/bash
# Do the SEDs matter where we really have optical photometry? Trends of raw, v3+QE noS0 with
# pivot SEDs, Pickles x CCM89 SEDs and Pickles with the 2026-11-06 zp correction, each over all stars and over the PS1-SED stars
# only (roman-seds optical = ps1 or xp), with colour groups (colour slope) -> scorecard.
# notes/ice_sed_extinction_2026-11-06.md.  Run from the repo root:
#   bash notebooks/ice_public/submit_ps1_subset.sh
set -euo pipefail
source "${ROMAN_PHOT_ENV:-$HOME/env.sh}" >/dev/null 2>&1 || true
P=s3-nexus/01043; CAT=$P/catalog_ice; R=$P/analysis/ice_public; L=$R/logs
OUT=$R/sed_checks; mkdir -p $OUT
PY=$HOME/.conda/envs/roman-mast-tools/bin/python
sb() { sbatch --parsable --chdir="$PWD" --output="$L/%x-%A_%a.out" --export=ALL "$@"; }

# PS1 star list (stars.csv layout: roman_source_id)
$PY -I - <<EOF
import pandas as pd
st = pd.read_csv('$R/snapshot/stars.csv')
s = pd.read_csv('$R/snapshot/seds/01043_sed_sources.csv', usecols=['roman_source_id', 'optical'])
keep = set(s.roman_source_id[s.optical.isin(['ps1', 'xp'])])
st[st.roman_source_id.isin(keep)].to_csv('$OUT/stars_ps1.csv', index=False)
print(len(st), 'stars,', st.roman_source_id.isin(keep).sum(), 'with PS1/XP optical SEDs')
EOF

TR=(); RUNS=()
for tab in "R0:$CAT" "R1_v3qe_noS0:$P/icecorr_v3qe_noS0_factor" "R1_v3picklesqe_noS0:$P/icecorr_v3picklesqe_noS0_factor" \
           "R1_v3pickleszpqe_noS0:$P/icecorr_v3pickleszpqe_noS0_factor" "R1_v3boszqe_noS0:$P/icecorr_v3boszqe_noS0_factor"; do
  IFS=: read -r name dir <<< "$tab"
  for sub in "all:$R/snapshot/stars.csv" "ps1:$OUT/stars_ps1.csv"; do
    IFS=: read -r sn list <<< "$sub"
    run=${name}_aper_dumo_groups_$sn
    TR+=($(sb -p mem-lg -c 8 --mem=100G -t 04:00:00 -J ice-tr-$run --wrap \
      "roman-trend $dir --flux aper_dumo --drop-exposures F062:1:EP3 --sources $list --cell 1024 \
       --segments auto --color auto --color-groups 3 --out-dir $OUT/trends/$run"))
    RUNS+=("$run=$OUT/trends/$run")
  done
done
D=$(IFS=:; echo "${TR[*]}")
S=$(sb -p cpu-lg -c 1 --mem=30G -t 01:00:00 -J ice-score-ps1 --dependency=afterok:$D --wrap \
    "roman-ice-public score ${RUNS[*]} --out-dir $OUT/score")
echo "trends $D; score $S"
