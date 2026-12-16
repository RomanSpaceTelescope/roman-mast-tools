#!/bin/bash
#SBATCH --job-name=hm-fits
#SBATCH --partition=cpu-lg
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=03:00:00
#SBATCH --output=/home/mrizzo/roman-mast-tools/notes/figures/hips_match/%x_%j.out
# usage: HM_CFG=cfg.json OUT=dir FILTERS=F062,... CENTER=ra,dec sbatch run_all.sbatch
cd /home/mrizzo/roman-mast-tools
S=scripts/hips_match
python $S/scatter.py 9 $OUT/scatter_o9.png
python $S/fit2.py $OUT/scatter_o9.npz $OUT/fit.json --filters $FILTERS --center $CENTER
python $S/fit2.py $OUT/scatter_o9.npz $OUT/fitsat.json --filters $FILTERS --center $CENTER --init $OUT/fit.json --sat &
python $S/fit2.py $OUT/scatter_o9.npz $OUT/fitbg.json --filters $FILTERS --center $CENTER --init $OUT/fit.json --bg &
python $S/fit2.py $OUT/scatter_o9.npz $OUT/fitsatbg.json --filters $FILTERS --center $CENTER --init $OUT/fit.json --sat --bg &
wait
