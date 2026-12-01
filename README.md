mesusie-kessler-finemapping/
├── README.md                  # Execution order, R packages, data sources (GWAS Catalog IDs)
├── .gitignore                 # Ignores results/, logs/, *.rds, *.bed, *.bim, *.fam, *.png
├── config/
│   └── config.R               # All /rds/... paths, sample sizes, HALF_WIN, and .libPaths()
├── R/
│   ├── utils_qc.R             # format_for_gwas_qc()
│   └── utils_ld.R             # create_correlation_matrix()
├── scripts/
│   ├── 01_prepare_and_qc.R    # Steps 0, 0B, & 1 -> saves loci + cached QC lists
│   ├── 02_run_mesusie.R       # Step 2 -> runs 5-way & pairwise fine-mapping, saves PIPs
│   ├── 03_concordance_summary.R # Step 3 -> generates manuscript summary tables
│   └── 04_make_figures.R      # Steps 4 & 5 -> completely standalone plotting script
└── slurm/
    ├── run_01_qc.sh           # High-memory job for reading full GWAS summary stats
    └── run_02_mesusie.sh      # Compute job for PLINK2 + meSuSie_core
