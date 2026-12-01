import os
import shlex
from pathlib import Path

KESSLER_DATA_PATH = Path("/rds/user/rr759/hpc-work/kessler_data")
WORK_DIR = Path("/rds/user/rr759/hpc-work/kessler_data/mesusie_github_workflow_500kb")
CANONICAL_QC_DIR = WORK_DIR / "canonical_qc"
OUTPUT_DIR = WORK_DIR / "transferability_and_pat"
CS_DIR = OUTPUT_DIR / "credible_sets"
(CS_DIR / "tmp").mkdir(parents=True, exist_ok=True)

POPS = ["EUR", "AFR", "EAS", "SAS", "AMR"]
NON_EUR = ["AFR", "EAS", "SAS", "AMR"]
CORE_NON_EUR = ["AFR", "EAS", "SAS"]
POP_COLORS = {"EUR": "blue", "AFR": "red", "EAS": "gold", "SAS": "green", "AMR": "purple"}

CASE_CONTROL_MANUAL = {
    "EUR": (25657, 342869),
    "AFR": (375, 8177),
    "EAS": (101, 2044),
    "SAS": (494, 9054),
    "AMR": (4249, 132152),
}

GWS_P = 5e-8
NOMINAL_P = 0.05
NEAR_P = 1e-3

REF_BASE = Path("/rds/user/rr759/hpc-work/reference_data/1000_genomes/true_hg38_panels")
PLINK_BIN = "/rds/user/rr759/hpc-work/tools/plink"
CRED_WIN = 50_000
R2_THRESH = 0.8
CRED_PMULT = 100
LEAD_WINDOW_BP = 500_000
N_WORKERS = int(os.environ.get("SLURM_CPUS_PER_TASK", 8))
USE_CACHE = True
PANEL_POSITION_FALLBACK = True

LD_DIR = Path("/rds/user/rr759/hpc-work/kessler_outputs/EURem8Oem2/ld_scores_all")
LD_PROXY_WINDOW_BP = 10_000
LD_NEAR_MAX_BP = 1_000

LOCI_CSV = KESSLER_DATA_PATH / "41586_2022_5448_MOESM5_ESM_loci.csv"
TRAIT_FILTER = "CHIP_inclusive"
MODEL_FILTER = "ADD-WGR-FIRTH"
COLLAPSE_BY_LOCUS = True

VEP_BIN = os.environ.get("VEP_BIN", "/rds/user/rr759/hpc-work/clones/ensembl-vep/vep")
VEP_CMD_PREFIX = shlex.split(os.environ.get("VEP_CMD_PREFIX", ""))
VEP_CACHE_DIR = Path(os.environ.get("VEP_CACHE_DIR", str(Path.home() / ".vep")))
VEP_ASSEMBLY = "GRCh38"
VEP_FORK = N_WORKERS
VEP_DISTANCE = 5000
VEP_MODE = "any"
VEP_RUN_COMPARISON = True
