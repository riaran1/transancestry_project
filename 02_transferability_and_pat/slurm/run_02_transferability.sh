#!/bin/bash
#SBATCH -J stage2_pat_vep
#SBATCH -A KAR-SL2-CPU
#SBATCH -p icelake
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=03:00:00
#SBATCH -o /home/rr759/transancestry_project/logs/%x_%j.out
#SBATCH -e /home/rr759/transancestry_project/logs/%x_%j.err

module purge
module load rhel8/default-icl

export PATH="/rds/user/rr759/hpc-work/envs/kessler_env/bin:$PATH"
PY_BIN="/rds/user/rr759/hpc-work/envs/kessler_env/bin/python"

cd /home/rr759/transancestry_project

echo "=== Stage 2A: Credible Sets, Concordance & LD Scores ==="
$PY_BIN 02_transferability_and_pat/scripts/01_credible_sets_and_concordance.py

echo "=== Stage 2B: Locus Transferability & Power-Adjusted Transferability (PAT) ==="
$PY_BIN 02_transferability_and_pat/scripts/02_transferability_and_pat.py

echo "=== Stage 2C: Ensembl VEP Functional Enrichment ==="
$PY_BIN 02_transferability_and_pat/scripts/03_vep_enrichment.py

echo "=== Stage 2 Complete ==="
