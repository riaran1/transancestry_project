#!/bin/bash
#SBATCH -J stage4a_mama_joint
#SBATCH -A KAR-SL2-CPU
#SBATCH -p icelake
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=02:00:00
#SBATCH -o /home/rr759/transancestry_project/logs/%x_%j.out
#SBATCH -e /home/rr759/transancestry_project/logs/%x_%j.err

set -euo pipefail

module purge
module load rhel8/default-icl
module use /usr/local/software/spack/spack-modules/icelake-20220710/linux-rocky8-icelake
module load python/3.9.12/gcc/pdcqf4o5
source /rds/user/rr759/hpc-work/envs/mama_env/bin/activate

# Prevent OpenBLAS/OMP from spawning 76 threads on an icelake node (optimal for 5x5 GLS)
export OMP_NUM_THREADS=4
export OPENBLAS_NUM_THREADS=4
export MKL_NUM_THREADS=4
export NUMEXPR_NUM_THREADS=4

cd /home/rr759/transancestry_project

MAMA_REPO="/rds/user/rr759/hpc-work/mama_run/mama"
LD_DIR="${MAMA_REPO}/kessler_data_ldsc_inputs/ldscores"
WORK_DIR="/rds/user/rr759/hpc-work/kessler_data/mesusie_github_workflow_500kb"
MAMA_OUT="${WORK_DIR}/mama_meta_analysis"
SS_DIR="${MAMA_OUT}/formatted_sumstats"
mkdir -p "${MAMA_OUT}/joint_5anc"

echo "=== [1/2] Formatting Stage 1 Canonical QC outputs for MAMA ==="
python -u 04_mama_meta_analysis/scripts/01_prepare_mama_inputs.py

echo "=== [2/2] Running 5-Ancestry Joint MAMA (16 CPUs / 54 GB RAM, 4 BLAS threads) ==="
python -u "${MAMA_REPO}/mama.py" \
  --sumstats \
    "${SS_DIR}/EUR_mama_ready.tsv.gz,EUR,CHIP" \
    "${SS_DIR}/AFR_mama_ready.tsv.gz,AFR,CHIP" \
    "${SS_DIR}/EAS_mama_ready.tsv.gz,EAS,CHIP" \
    "${SS_DIR}/SAS_mama_ready.tsv.gz,SAS,CHIP" \
    "${SS_DIR}/AMR_mama_ready.tsv.gz,AMR,CHIP" \
  --ld-scores "${LD_DIR}/1000G_GRCh38_chr*_ldscores.txt" \
  --add-a1-col-match "^EA$" \
  --add-a2-col-match "^OA$" \
  --input-sep $'\t' \
  --out-reg-coef \
  --out-harmonized \
  --verbose \
  --out "${MAMA_OUT}/joint_5anc/CHIP_5anc_mama"

echo "=== Stage 4A Joint MAMA Complete ==="
