#!/bin/bash
# 11 UMi (1028 EP14 P17 SCA 1, F129) extracted with each background mode; everything else as the side run.
set -uo pipefail
source ~/env.sh; export MAST_API_TOKEN=$(cat /home/mrizzo/roman-mast-tools/mast_api_token.txt)
cd /home/mrizzo/roman-mast-tools
for MODE in "$@"; do
  O=$ROMAN_PHOT_OUTPUT_ROOT/01028/analysis/grating175/g1028_p17_sca01_11UMi_$MODE; W=~/grating175/work1028u_$MODE
  mkdir -p $O $W
  roman-psf-grating --program 1028 --execution-plan 14 --pass 17 --scas 1 --min-sat 20000 --r-min 200 \
      --angles 60.7,240.7,0,180 --no-fit-angles --bg-mode $MODE --width 5 --bg-in 8 --bg-out 12 \
      --traces --workers 2 --star-plots 0 --check-plots 1 --work-dir $W --out-dir $O > $W/run.log 2>&1
  echo "$MODE exit $?"
done
