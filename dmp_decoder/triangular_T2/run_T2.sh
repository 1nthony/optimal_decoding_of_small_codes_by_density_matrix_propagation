#!/bin/bash
# Slurm job for run_T2.jl: one Julia worker per task. Submit from this folder, e.g.
#   mkdir -p logs && sbatch run_T2.sh 3 3.0 1e-8,1e-10,1e-12
# (r = 3 rounds, p = 10^-3, three cutoffs). Adapt the partition and time to your cluster.
#SBATCH --job-name=dmp_T2
#SBATCH --ntasks=400
#SBATCH --cpus-per-task=1
#SBATCH --time=3-00:00:00
#SBATCH --partition=normal
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

cd "${SLURM_SUBMIT_DIR:-.}"
export JULIA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

echo "Starting on $(date): $SLURM_NTASKS tasks on $SLURM_NNODES nodes; arguments: $*"
julia --project=. run_T2.jl "$@"
