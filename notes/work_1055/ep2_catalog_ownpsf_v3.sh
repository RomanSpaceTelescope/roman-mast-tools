#!/bin/bash
# v3: + EP1 SCA 2 exp 1-6 (F158 obs 14, F146 obs 3; bad rebuilds refit with EP1 medians). v2: 9 failed rebuilds refit with the filter median ePSF (43037); the 3 exposures without an own-ePSF fit excluded
# Catalog from the own-ePSF CrowdPhot runs (phot_ownpsf: 96 EP2 SCA 14 + 4 EP1 SCA 2), ids carried from m13_ep2/catalog,
# then catalog plots and the EP1-vs-EP2 comparison.
set -euo pipefail
cd /home/mrizzo/roman-mast-tools; source ~/env.sh; export MPLBACKEND=Agg
E=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01055/analysis/m13_ep2; C=$E/catalog_ownpsf_v3; PY=/home/mrizzo/.conda/envs/roman-mast-tools/bin/python
n=$(ls -d $E/phot_ownpsf/01055/exposures/0105* | wc -l); echo "exposure folders: $n"
roman-catalog $E/phot_ownpsf/01055/exposures/0105* --max-sources 0 --out-dir $C --exclude 0105502001001003001_0004_f106 --exclude 0105502001001002001_0001_f062 --exclude 0105502001001007001_0012_f146
$PY -I notes/work_1055/carry_ids.py $C $E/catalog
roman-catalog-plots $C/01055_catalog.csv --out-dir $E/analysis/catalog_plots_ownpsf_v3
$PY -I notes/work_1055/ep1_ep2_compare.py $C $E/analysis/ep1_ep2_ownpsf_v3
