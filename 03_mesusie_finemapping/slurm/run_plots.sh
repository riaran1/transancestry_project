#!/bin/bash
#SBATCH -J mesusie_plots
#SBATCH -A KAR-SL2-CPU
#SBATCH -p icelake
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH -o /home/rr759/transancestry_project/logs/%x_%j.out
#SBATCH -e /home/rr759/transancestry_project/logs/%x_%j.err

module purge
module load rhel8/default-icl
module load R/4.3.1-icelake

cd /home/rr759/transancestry_project

echo "=== Starting 04a: Pairwise 3x4 LocusZoom grids ==="
Rscript 03_mesusie_finemapping/scripts/04a_plot_pairwise_3x4_grid.R

echo "=== Starting 04b: Kessler lead SNP EAF harmonization & heatmap ==="
Rscript 03_mesusie_finemapping/scripts/04b_plot_eaf_summary.R

echo "=== Finished all plotting jobs ==="
