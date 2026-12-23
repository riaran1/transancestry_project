#!/bin/bash
#SBATCH -J stage3_mesusie_5way
#SBATCH -A KAR-SL2-CPU
#SBATCH -p icelake
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH -o /home/rr759/transancestry_project/logs/%x_%j.out
#SBATCH -e /home/rr759/transancestry_project/logs/%x_%j.err

module purge
module load rhel8/default-icl
module load R/4.3.1-icelake

cd /home/rr759/transancestry_project

echo "=== Stage 3-5way A: Build MESuSiE-Paper Merged Regions (EUR 5e-8, non-EUR 5e-6, no MHC) ==="
Rscript 03_mesusie_finemapping/scripts/05_build_mesusie_paper_regions.R

echo "=== Stage 3-5way B: Run 5-Way Joint MESuSiE (Kessler +/-500kb & Paper 94 Regions) ==="
Rscript 03_mesusie_finemapping/scripts/06_run_5way_joint_kessler_and_paper.R

echo "=== Stage 3-5way Complete ==="
