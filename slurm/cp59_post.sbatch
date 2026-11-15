#!/bin/bash
# Compare CrowdPhot.jl #59 (experiments/crowd_epsf_cp59) with the old pin (experiments/crowd_epsf_movie): ePSF comparison + L-flats (tight, wide and both grids, data and dumo).
#SBATCH --job-name=cp59-post
#SBATCH --partition=mem-lg
#SBATCH --cpus-per-task=8
#SBATCH --mem=100G
#SBATCH --time=03:00:00
#SBATCH --output=slurm/_runs/sbatch/cp59_post_%j.out
set -uo pipefail
source ~/env.sh
cd /home/mrizzo/roman-mast-tools
E=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/experiments; N=$E/crowd_epsf_cp59
T=0100601001001003; W=0100601002001003
for IMG in data dumo; do
  mkdir -p $N/lists
  for SET in tight wide both; do
    case $SET in tight) PF="$T";; wide) PF="$W";; both) PF="$T $W";; esac
    L=$N/lists/new_${IMG}_${SET}.txt; : > $L
    for p in $PF; do ls -d $N/$IMG/01006/exposures/${p}*_f106 >> $L; done
    echo "=== lflat new $IMG $SET: $(wc -l < $L) exposures"
    roman-lflat fit $(cat $L) --filters F106 --flux corrected \
      --title "1006 F106 SCA01 CrowdPhot.jl #59 ($IMG, $SET grid)" --out-dir $N/lflat/new_${IMG}_${SET}
  done
done
mkdir -p notes/figures
python -I notebooks/epsf_gif/compare_epsf_skip2.py $E/crowd_epsf_movie $N notes/figures/crowd_epsf_cp59_vs_old_1006_f106.png notes/figures/crowd_epsf_cp59_vs_old_1006_f106.csv
