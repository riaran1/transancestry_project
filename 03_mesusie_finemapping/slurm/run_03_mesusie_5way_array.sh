#!/bin/bash
#SBATCH --job-name=mesusie_5way_arr
#SBATCH --output=logs/mesusie_5way_%A_%a.out
#SBATCH --error=logs/mesusie_5way_%A_%a.err
#SBATCH --array=1-118%20
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G

module load rhel8/default-icl
module load R/4.3.1-icelake
cd /home/rr759/transancestry_project

Rscript 03_mesusie_finemapping/scripts/06_run_5way_joint_array.R
