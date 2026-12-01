#!/bin/bash
#SBATCH -J stage3_mesusie_pw
#SBATCH -A KAR-SL2-CPU
#SBATCH -p icelake
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH -o /home/rr759/transancestry_project/logs/%x_%j.out
#SBATCH -e /home/rr759/transancestry_project/logs/%x_%j.err

module purge
module load rhel8/default-icl
module load R/4.3.1-icelake

cd /home/rr759/transancestry_project

echo "=== Stage 3A: Pairwise EUR+X MESuSiE Fine-Mapping ==="
Rscript 03_mesusie_finemapping/scripts/02_run_mesusie.R

echo "=== Stage 3B: Cross-Ancestry Lead vs. Top PIP Concordance Summary ==="
Rscript 03_mesusie_finemapping/scripts/03_concordance_summary.R

echo "=== Stage 3C: Pairwise 3x4 LocusZoom Grids ==="
Rscript 03_mesusie_finemapping/scripts/04a_plot_pairwise_3x4_grid.R

echo "=== Stage 3D: Kessler Lead SNP EAF Harmonization & Heatmap ==="
Rscript 03_mesusie_finemapping/scripts/04b_plot_eaf_summary.R

echo "=== Stage 3 Complete ==="
