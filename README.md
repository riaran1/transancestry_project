# Multi-Ancestry Fine-Mapping, Transferability, and Meta-Analysis of Clonal Hematopoiesis (CHIP)

Modular, unified multi-ancestry genetics pipeline built on GRCh38 summary statistics from **Kessler et al. (*Nature*, 2022)** across five continental populations (`EUR`, `AFR`, `EAS`, `SAS`, `AMR`).

All downstream analytical modules—cross-ancestry transferability & Power-Adjusted Transferability (PAT), functional annotation (Ensembl VEP), pairwise multi-ancestry fine-mapping (`MESuSiE`), and multi-ancestry meta-analysis (`MAMA`)—consume a **single canonical quality-controlled dataset** generated in Stage 1.

---

## Repository Architecture

```text
transancestry_project/
├── config/
│   └── config.R                                    # Shared paths, N_eff definitions, & merged +/- 500 kb Kessler windows
├── 01_qc_and_harmonization/
│   ├── R/utils_unified_qc.R                        # Unified single-ancestry GWAS & 1000G .bim QC functions
│   ├── scripts/
│   │   ├── 01_run_canonical_qc.R                   # Generates genome-wide canonical TSVs + +/- 500 kb RDS caches
│   │   └── 02_plot_canonical_qc_summary.R          # Stage 1 QC attrition, N_eff, lambda_GC, & MAF dashboard
│   └── slurm/run_01_qc.sh                          # Slurm submission script (64 GB RAM, icelake)
├── 02_transferability_and_pat/
│   ├── scripts/
│   │   ├── config.py                               # Python paths, PLINK/LD score parameters, and VEP settings
│   │   ├── 01_credible_sets_and_concordance.py     # EUR credible sets (r^2 >= 0.8, 50 kb) & Tier A/B concordance
│   │   ├── 02_transferability_and_pat.py           # Binary-trait power, PAT (bootstrap CIs), & locus classification
│   │   └── 03_vep_enrichment.py                    # Ensembl VEP functional enrichment (transferable vs. non-transferable)
│   └── slurm/run_02_transferability.sh             # Slurm submission script (kessler_env)
├── 03_mesusie_finemapping/
│   ├── R/
│   │   ├── utils_qc.R                              # Pairwise allele harmonization & 1000G panel alignment
│   │   ├── utils_ld.R                              # PLINK2 in-sample LD extraction & Kriging diagnostics
│   │   └── utils_plot.R                            # Multi-panel LocusZoom & GRCh38 gene track plotting utilities
│   ├── scripts/
│   │   ├── 01_prepare_and_qc.R                     # Delegates directly to Stage 1 canonical QC
│   │   ├── 02_run_mesusie.R                        # Pairwise EUR + X MESuSiE fine-mapping (AFR, EAS, SAS, AMR)
│   │   ├── 03_concordance_summary.R                # Sentinel lead SNP vs. top PIP concordance summary
│   │   ├── 04a_plot_pairwise_3x4_grid.R            # 3x4 pairwise LocusZoom + PIP comparison grids
│   │   ├── 04b_plot_eaf_summary.R                  # EUR-anchored allele harmonization audit & EAF heatmap
│   │   ├── 04b_plot_top_shared_pip_r2_grid.R       # 4x4 grids anchored to top shared EUR_POP PIP SNP (1000G PLINK r^2)
│   │   └── 04c_plot_epas1_chr2_grid.R              # Standalone 4x4 multi-ancestry grid template for EPAS1 (chr2)
│   └── slurm/
│       ├── run_03_mesusie.sh                       # Slurm submission script for pairwise MESuSiE
│       └── run_plots.sh                            # Slurm submission script for MESuSiE plotting suite
├── 04_mama_meta_analysis/
│   ├── scripts/
│   │   ├── 01_prepare_mama_inputs.py               # Formats canonical QC sumstats (rsID, exact total N) for MAMA
│   │   └── 02_plot_pairwise_mama_summary.R         # Pairwise MAMA Manhattan/QQ calibration & Kessler loci boost plots
│   └── slurm/
│       ├── run_04a_mama_joint.sh                   # 5-ancestry joint MAMA (16 CPUs / 54 GB RAM, 4 BLAS threads)
│       └── run_04b_mama_pairwise_array.sh          # Parallel Slurm job array (--array=1-4) for pairwise EUR + X MAMA
└── logs/                                           # Slurm stdout/stderr logs
