# transancestry_project

```text
transancestry_project/
├── config/
│   └── config.R                                    # Shared paths, N_eff definitions, & merged +/- 500 kb Kessler windows
├── 01_qc_and_harmonization/
│   ├── R/utils_unified_qc.R                        # Unified single-ancestry GWAS & 1000G .bim QC functions
│   ├── scripts/
│   │   ├── 01_run_canonical_qc.R                   # Generates genome-wide canonical TSVs + +/- 500 kb RDS caches
│   │   └── 02_plot_canonical_qc_summary.R          # Stage 1 QC attrition, N_eff, lambda_GC, & MAF dashboard (with MAF >= 0.001 line)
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
│   │   ├── utils_qc.R                              # Legacy pairwise allele harmonization & 1000G panel alignment (unused)
│   │   ├── utils_ld.R                              # PLINK2 in-sample LD extraction & Kriging diagnostics
│   │   └── utils_plot.R                            # Multi-panel LocusZoom & GRCh38 gene track plotting utilities
│   ├── scripts/
│   │   ├── 01_prepare_and_qc.R                     # Delegates directly to Stage 1 canonical QC
│   │   ├── 02_run_mesusie.R                        # Pairwise EUR + X MESuSiE fine-mapping (AFR, EAS, SAS, AMR)
│   │   ├── 03_concordance_summary.R                # Sentinel lead SNP vs. top PIP concordance summary
│   │   ├── 04a_plot_pairwise_3x4_grid.R            # 3x4 pairwise LocusZoom + PIP comparison grids
│   │   ├── 04b_plot_eaf_summary.R                  # EUR-anchored allele harmonization audit & EAF heatmap
│   │   ├── 04b_plot_top_shared_pip_r2_grid.R       # 4x4 grids anchored to top shared EUR_POP PIP SNP (1000G PLINK r^2)
│   │   ├── 04c_plot_epas1_chr2_grid.R              # Standalone 4x4 multi-ancestry grid template for EPAS1 (chr2)
│   │   ├── 05_build_mesusie_paper_regions.R        # Builds 94 merged 5-ancestry regions (EUR P <= 5e-8, non-EUR P <= 5e-6, no MHC)
│   │   ├── 06_run_5way_joint_kessler_and_paper.R   # 5-way joint MESuSiE (Kessler +/- 500 kb & 94 merged paper regions)
│   │   └── 07_plot_5way_mesusie_filtered.R         # Tier-filtered MESuSiE_Plot() runner (Tier 1/2 plotted, Tier 3 logged/skipped)
│   └── slurm/
│       ├── run_03_mesusie.sh                       # Slurm submission script for pairwise MESuSiE
│       ├── run_03_mesusie_5way_joint.sh            # Slurm submission script for 5-way joint MESuSiE (64 GB RAM, 6h)
│       └── run_plots.sh                            # Slurm submission script for MESuSiE plotting suite
├── 04_mama_meta_analysis/
│   ├── scripts/
│   │   ├── 01_prepare_mama_inputs.py               # Formats canonical QC sumstats (rsID, exact total N) for MAMA
│   │   └── 02_plot_pairwise_mama_summary.R         # Pairwise MAMA Manhattan/QQ calibration & Kessler loci boost plots
│   └── slurm/
│       ├── run_04a_mama_joint.sh                   # 5-ancestry joint MAMA (16 CPUs / 54 GB RAM, 4 BLAS threads)
│       └── run_04b_mama_pairwise_array.sh          # Parallel Slurm job array (--array=1-4) for pairwise EUR + X MAMA
└── logs/                                           # Slurm stdout/stderr logs
