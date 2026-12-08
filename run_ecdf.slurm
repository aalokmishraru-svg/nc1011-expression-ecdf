#!/bin/bash
#SBATCH --job-name=ecdf
#SBATCH --partition=kamiak
#SBATCH --time=00:10:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --output=ecdf_%j.out

cd $SLURM_SUBMIT_DIR
/opt/apps/conda/envs/jupyter_kernels/bin/python ecdf_one_genome.py Xylcub1
