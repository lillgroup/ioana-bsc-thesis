#!/bin/bash
#SBATCH --job-name=movie-prep
#SBATCH --time=00:30:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=1
#SBATCH --output=%x-%j.out
set -euo pipefail
NAME=${1:?usage: sbatch make_movie_inputs.sbatch <name>}
export MAMBA_ROOT_PREFIX=/scicore/home/lill0000/popa0002/software/md-stack
eval "$($MAMBA_ROOT_PREFIX/bin/micromamba shell hook -s bash)"
micromamba activate analysis-env-main
# slurm runs a spool copy of this script, so $0 is not the real location
cd /scicore/home/lill0000/popa0002/thesis/bsc-thesis/analysis/pymol
python -I make_movie_inputs.py --name "$NAME"