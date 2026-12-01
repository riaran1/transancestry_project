#!/bin/bash
#SBATCH -J stage1_canonical_qc
#SBATCH -A KAR-SL2-CPU
#SBATCH -p icelake
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH -o /home/rr759/transancestry_project/logs/%x_%j.out
#SBATCH -e /home/rr759/transancestry_project/logs/%x_%j.err

module purge
module load rhel8/default-icl
module load R/4.3.1-icelake

cd /home/rr759/transancestry_project
echo "=== Stage 1: Unified Canonical QC (INFO>=0.3, MAF>=0.001, 64GB RAM) ==="
Rscript 01_qc_and_harmonization/scripts/01_run_canonical_qc.R
echo "=== Stage 1 Complete ==="
