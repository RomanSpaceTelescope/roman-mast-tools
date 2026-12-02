#!/bin/bash
#SBATCH --job-name=sn1084-test
#SBATCH --partition=mem-med
#SBATCH --cpus-per-task=4
#SBATCH --mem=60G
#SBATCH --time=2:00:00
#SBATCH --output=scripts/sn1084/logs/test-%j.out
set -euo pipefail
cd /home/mrizzo/roman-mast-tools
source ~/env.sh >/dev/null 2>&1 || true
T=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/transients/_test
python scripts/sn1084/make_fake_epochs.py $T
python scripts/sn1084/diff.py --root $T --tile x05y04
python scripts/sn1084/diff.py --root $T --tile x05y04 --inject 300
