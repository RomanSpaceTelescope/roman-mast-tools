#!/bin/bash
# Fit every epsf_sweep.sh build, plus the previous ePSFs, to the held-out stars
# (the 6th dither of every pointing). Usage:
#   LIB=... OUT=... [PHOT=...] [LIB_OLD=...] [DATE=...] scripts/epsf_compare.sh FILTER SCA
# PHOT: the roman-phot output folder of the collection runs (each exposure's own
# ePSF, roman-phot's default); LIB_OLD: an older library (e.g. from 1043);
# DATE: an exposure start time, to add the CRDS model (needs asdf + CRDS access).
set -e
F=$1; SCA=$2
: "${LIB:?set LIB}"; : "${OUT:?set OUT}"
S=$OUT/$F/sca$SCA
EPL="${EPL:-roman-epsf-lib}"
SS=$(printf %02d $SCA)
OBS=$(ls $LIB/stars/$F/sca$SS/ | grep -o '^[0-9]\{19\}' | sort -u)
HOLD=$(for v in $OBS; do echo -n "${v}_0006 "; done)
M=""
[ -n "$PHOT" ] && M="$M --model exposure=own:$PHOT"
[ -n "$LIB_OLD" ] && [ -f $LIB_OLD/epsf/$F/sca$SS.fits ] && M="$M --model lib_old=$LIB_OLD"
if [ -n "$DATE" ]; then
  [ -d $S/crds ] || $EPL crds $S/crds --filters $F --scas $SCA --date $DATE
  [ -d $S/crds_rot180_blur0.25 ] || $EPL crds $S/crds_rot180_blur0.25 --filters $F --scas $SCA --date $DATE --orient rot180 --blur 0.25
fi
for d in crds crds_rot180_blur0.25 \
         n025_os4 n050_os4 n100_os4 n200_os4 n400_os4 n600_os4 n600_os2 n600_os3 n600_os5 \
         n600_os4_it10 n600_os4_quadratic n600_os4_nosmooth n600_os4_clean n600_os4_clean_nb \
         sca_n600_os4 sca_n1800_os4 sca_n5400_os4 n400_os4_zs1 n600_os4_zs1 n600_os4_zs2 \
         halfA_n240_os4 halfB_n240_os4; do
  [ -d $S/$d ] && M="$M --model $d=$S/$d"
done
$EPL compare $LIB --filter $F --scas $SCA --exposures $HOLD $M --ref n600_os4 --out $S/compare
