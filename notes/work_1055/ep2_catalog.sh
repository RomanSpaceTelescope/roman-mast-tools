#!/bin/bash
# M13 EP2 super catalog: EP1 cmd_sca02 catalog updated with the 96 EP2 SCA 14 data+dumo exposures
# (notes/m13_ep2_pipeline_2026-11-07.md, handoff step 2). Keeps EP1 roman_source_ids.
set -euo pipefail
cd /home/mrizzo/roman-mast-tools; source ~/env.sh
E=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055; C=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_ep2/catalog
[ -d $C ] || cp -r $E/analysis/cmd_sca02/catalog $C
ARGS="$E/exposures/0105501001001002001_0001_f087 $E/exposures/0105501001001003001_0001_f146  $E/exposures/0105501001001014001_0001_f158 $E/exposures/0105501001001001001_0001_f213  $E/analysis/m13_ep2/phot_sca14/01055/exposures/0105502* --out-dir $C  --select '0105501001001002001_0001_f087;0105501001001003001_0001_f146;0105501001001014001_0001_f158;0105501001001001001_0001_f213;EP2'"
eval roman-catalog --update $ARGS --list
eval roman-catalog --update $ARGS
