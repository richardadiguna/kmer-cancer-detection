#!/bin/bash
#SBATCH --job-name=kmer_counts
#SBATCH --output=kmer_counts_%j.log
#SBATCH --error=kmer_counts_%j.err
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=64
#SBATCH --mem=64G

# Optional: load modules if your cluster uses them
# module load python

# Activate your conda environment
source ~/.bashrc

# Load necessary modules if needed
# module load python/3.x
# module load samtools

source ~/miniconda3/etc/profile.d/conda.sh
# Activate the environment (change the name of env if necessary)
conda activate kmer
# Execute the Python script (add argument as necessary)
~/.conda/envs/radigun1-comp-gen/bin/python main.py

# Example:
# (from your terminal)
# sbatch job_req.sh 