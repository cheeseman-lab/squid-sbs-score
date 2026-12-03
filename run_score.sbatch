#!/bin/bash
#SBATCH --job-name=mdiberna_squid_sbs_score
#SBATCH --partition=20
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=0-01:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.out

# Usage: sbatch run_score.sbatch score --acq <acquisition folder> --out out/<name> [--fields 4 ...]
eval "$(conda shell.bash hook)" && conda activate brieflow_zion
cd "$SLURM_SUBMIT_DIR"
PYTHONPATH=src python -m squid_sbs_score.cli "$@" --jobs 4
