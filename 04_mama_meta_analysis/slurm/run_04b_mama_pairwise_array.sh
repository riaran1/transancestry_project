#!/bin/bash
#SBATCH -J stage4b_mama_pw
#SBATCH -A KAR-SL2-CPU
#SBATCH -p icelake
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=01:30:00
#SBATCH --array=1-4
#SBATCH -o /home/rr759/transancestry_project/logs/%x_%A_%a.out
#SBATCH -e /home/rr759/transancestry_project/logs/%x_%A_%a.err

set -euo pipefail

module purge
module load rhel8/default-icl
module use /usr/local/software/spack/spack-modules/icelake-20220710/linux-rocky8-icelake
module load python/3.9.12/gcc/pdcqf4o5
source /rds/user/rr759/hpc-work/envs/mama_env/bin/activate

export OMP_NUM_THREADS=4
export OPENBLAS_NUM_THREADS=4
export MKL_NUM_THREADS=4
export NUMEXPR_NUM_THREADS=4

PAIRS=("EUR,AFR" "EUR,EAS" "EUR,SAS" "EUR,AMR")
PAIR="${PAIRS[$((SLURM_ARRAY_TASK_ID - 1))]}"
ANC1="${PAIR%,*}"
ANC2="${PAIR#*,}"

MAMA_REPO="/rds/user/rr759/hpc-work/mama_run/mama"
LD_DIR="${MAMA_REPO}/kessler_data_ldsc_inputs/ldscores"
WORK_DIR="/rds/user/rr759/hpc-work/kessler_data/mesusie_github_workflow_500kb"
MAMA_OUT="${WORK_DIR}/mama_meta_analysis"
SS_DIR="${MAMA_OUT}/formatted_sumstats"
PAIR_DIR="${MAMA_OUT}/pairwise_${ANC1}_${ANC2}"
mkdir -p "${PAIR_DIR}"

echo "=== [Task ${SLURM_ARRAY_TASK_ID}/4] Running Pairwise MAMA: ${ANC1} + ${ANC2} ==="
python -u "${MAMA_REPO}/mama.py" \
  --sumstats \
    "${SS_DIR}/${ANC1}_mama_ready.tsv.gz,${ANC1},CHIP" \
    "${SS_DIR}/${ANC2}_mama_ready.tsv.gz,${ANC2},CHIP" \
  --ld-scores "${LD_DIR}/1000G_GRCh38_chr*_ldscores.txt" \
  --add-a1-col-match "^EA$" \
  --add-a2-col-match "^OA$" \
  --input-sep $'\t' \
  --out-reg-coef \
  --out "${PAIR_DIR}/CHIP_${ANC1}_${ANC2}"

echo "=== Pairwise MAMA ${ANC1}+${ANC2} Complete ==="
