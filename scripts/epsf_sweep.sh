#!/bin/bash
# ePSF-library build sweep on one (filter, SCA) of program 1059 (issue #182;
# docs/workflows/epsf-1059.md). Usage:
#   LIB=... OUT=... scripts/epsf_sweep.sh FILTER SCA       (QUICK=1: the key builds only)
# LIB holds the stars (roman-phot --program 1059 --observation N --scas SCA --epsf-lib-add LIB);
# each build goes to OUT/FILTER/scaN/<name>. The 6th dither of every pointing is
# held out of every build (for epsf_compare.sh). Builds that exist are skipped.
set -e
F=$1; SCA=$2
: "${LIB:?set LIB}"; : "${OUT:?set OUT}"
S=$OUT/$F/sca$SCA; mkdir -p $S
EPL="${EPL:-roman-epsf-lib}"
SS=$(printf %02d $SCA)
OBS=$(ls $LIB/stars/$F/sca$SS/ | grep -o '^[0-9]\{19\}' | sort -u)
HOLD=$(for v in $OBS; do echo -n "${v}_0006 "; done)
# b NAME [build options]; $X = more exposures to leave out (one --exclude: a second one would replace the first)
b() { name=$1; shift; [ -f $S/$name/epsf/$F/sca$SS.fits ] && return 0
      echo "== build $name $*"; t0=$SECONDS
      $EPL build $LIB --filters $F --scas $SCA --exclude $HOLD $X --out $S/$name --quiet "$@"
      echo "   $((SECONDS - t0)) s"; }
if [ -n "$QUICK" ]; then
  for n in 100 200 600; do b n$(printf %03d $n)_os4 --max-stars $n --oversampling 4; done
  b n600_os3 --max-stars 600 --oversampling 3
  b sca_n5400_os4 --max-stars 5400 --min-stars 100000 --oversampling 4
  b n600_os4_zs1 --max-stars 600 --oversampling 4 --zone-smooth 1
  b n600_os4_clean --max-stars 600 --oversampling 4 --reject neighbour core_hit masked_core
  echo "held out: $HOLD"; exit 0
fi
# 1. stars per zone (oversampling 4, the auto value from 100 stars up)
for n in 25 50 100 200 400 600; do b n$(printf %03d $n)_os4 --max-stars $n --oversampling 4; done
# 2. oversampling (600 stars per zone)
for o in 2 3 5; do b n600_os$o --max-stars 600 --oversampling $o; done
# 3. builder iterations and smoothing
b n600_os4_it10 --max-stars 600 --oversampling 4 --maxiters 10
b n600_os4_quadratic --max-stars 600 --oversampling 4 --smoothing quadratic
b n600_os4_nosmooth --max-stars 600 --oversampling 4 --smoothing none
# 4. star cleaning: drop the stars inspect flags
b n600_os4_clean --max-stars 600 --oversampling 4 --reject neighbour core_hit masked_core
b n600_os4_clean_nb --max-stars 600 --oversampling 4 --reject neighbour
# 5. no position dependence: one ePSF for the SCA (600, 1800, 5400 stars)
for n in 600 1800 5400; do b sca_n${n}_os4 --max-stars $n --min-stars 100000 --oversampling 4; done
# 5b. zones = whole-SCA ePSF + smoothed zone difference
for z in 1 2; do b n600_os4_zs$z --max-stars 600 --oversampling 4 --zone-smooth $z; done
b n400_os4_zs1 --max-stars 400 --oversampling 4 --zone-smooth 1
# 6. noise: two independent halves (dithers 1,3,5 vs 2,4), 240 stars per zone each
X=$(for v in $OBS; do echo -n "${v}_0002 ${v}_0004 "; done) b halfA_n240_os4 --max-stars 240 --oversampling 4
X=$(for v in $OBS; do echo -n "${v}_0001 ${v}_0003 ${v}_0005 "; done) b halfB_n240_os4 --max-stars 240 --oversampling 4
echo "held out: $HOLD"
