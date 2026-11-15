#!/bin/bash
# Step 4/4: L-flats (tight, wide, both x data, dumo; skip-2 and, for wide, full-ramp), ePSF movies and the full-vs-skip2 ePSF comparison.
# Only exposures whose phot_method contains "own-ePSF" are fitted. Full-ramp roots: experiments/crowd_epsf_movie/{data,dumo}.
#SBATCH --job-name=skip2-post
#SBATCH --partition=mem-lg
#SBATCH --cpus-per-task=8
#SBATCH --mem=100G
#SBATCH --time=06:00:00
#SBATCH --output=slurm/_runs/sbatch/skip2_post_%j.out
set -uo pipefail
source ~/env.sh
cd /home/mrizzo/roman-mast-tools
E=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/experiments
TIGHT=0100601001001003; WIDE=0100601002001003
lst() {   # lst ROOT IMG PREFIX... -> exposure folders with an own-ePSF
  python -I - "$@" <<'PY'
import glob, sys, pandas as pd
root, img, *pfx = sys.argv[1:]
for f in sorted(glob.glob(f"{root}/{img}/01006/exposures/*/*_summary.csv")):
    d = f.rsplit('/', 1)[0]
    if any(d.split('/')[-1].startswith(p) for p in pfx) and 'own-ePSF' in str(pd.read_csv(f)['phot_method'].iloc[0]):
        print(d)
PY
}
for TAG in skip2 full; do
  if [ $TAG = skip2 ]; then R=$E/crowd_epsf_skip2; else R=$E/crowd_epsf_movie; fi
  for IMG in data dumo; do
    for SET in tight wide both; do
      case $SET in tight) PF="$TIGHT";; wide) PF="$WIDE";; both) PF="$TIGHT $WIDE";; esac
      L=$E/crowd_epsf_skip2/lists/${TAG}_${IMG}_${SET}.txt; mkdir -p $(dirname $L)
      lst $R $IMG $PF > $L
      echo "=== lflat $TAG $IMG $SET: $(wc -l < $L) exposures"
      [ -s $L ] && roman-lflat fit $(cat $L) --filters F106 --flux corrected \
        --title "1006 F106 SCA01 CrowdPhot own-ePSF ($IMG, $SET grid, $TAG)" \
        --out-dir $E/crowd_epsf_skip2/lflat/${TAG}_${IMG}_${SET}
    done
  done
done
mkdir -p notes/figures
python -I notebooks/epsf_gif/make_crowd_epsf_movie.py $E/crowd_epsf_skip2 notes/figures/crowd_epsf_movie_skip2_tight_1006_f106_sca01.gif $TIGHT "first 2 resultants dropped, tight grid"
python -I notebooks/epsf_gif/make_crowd_epsf_movie.py $E/crowd_epsf_skip2 notes/figures/crowd_epsf_movie_skip2_wide_1006_f106_sca01.gif $WIDE "first 2 resultants dropped, wide grid"
python -I notebooks/epsf_gif/make_crowd_epsf_movie.py $E/crowd_epsf_movie notes/figures/crowd_epsf_movie_full_wide_1006_f106_sca01.gif $WIDE "full ramp, wide grid"
python -I notebooks/epsf_gif/compare_epsf_skip2.py $E/crowd_epsf_movie $E/crowd_epsf_skip2 notes/figures/crowd_epsf_skip2_vs_full_1006_f106.png notes/figures/crowd_epsf_skip2_vs_full_1006_f106.csv
