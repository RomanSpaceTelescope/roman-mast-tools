#!/bin/bash
# WFI zp correction (calib/wfi_zp_correction_2026-11-06.ecsv) in place on 1055 roman-phot outputs:
# phot_sca14 (EP2 SCA 14 data+dumo) + all of 01055/exposures. Arg = list of folders. Idempotent.
set -euo pipefail
cd /home/mrizzo/roman-mast-tools; source ~/env.sh
roman-zp-correct --report "$1.report.csv" --quiet $(cat "$1")
