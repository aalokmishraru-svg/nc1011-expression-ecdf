#!/bin/bash
# ---------------------------------------------------------------------------
# run_ecdf.slurm
# Runs ecdf_one_genome.py as a batch job on the Kamiak HPC cluster (WSU).
#
# Submit (from the repository folder, the one that contains data/):
#     sbatch run_ecdf.slurm            # analyses Xylcub1 (NC1011)
#     sbatch run_ecdf.slurm Bisme1     # analyses another genome folder in data/
#
# Check the job:   squeue -u $USER
# Job log:         ecdf_<jobID>.out   (written in the folder you submitted from)
# ---------------------------------------------------------------------------
#SBATCH --job-name=ecdf
#SBATCH --partition=kamiak          # change if your account uses another partition
#SBATCH --time=00:10:00             # the analysis takes well under a minute
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --output=ecdf_%j.out        # %j is replaced by the job ID

# Python used for this project: the Jupyter (Open OnDemand) environment on Kamiak,
# which has a working SciPy. pandas and SciPy were added to it with
#     pip install --user scipy pandas
# Replace this path if you use a different Python installation.
PYTHON=/opt/apps/conda/envs/jupyter_kernels/bin/python

GENOME=${1:-Xylcub1}                # genome folder name in data/ (default: Xylcub1)

cd "$SLURM_SUBMIT_DIR"
$PYTHON ecdf_one_genome.py "$GENOME"
