# Multi-Ancestry Genetic Architecture & Fine-Mapping (`transancestry_project`)

Repository for multi-ancestry GWAS fine-mapping, cross-ancestry allele frequency harmonization, and locus visualization across European (`EUR`), African (`AFR`), East Asian (`EAS`), South Asian (`SAS`), and Admixed American (`AMR`) cohorts.

---

## Repository Structure

```text
transancestry_project/
├── README.md
├── .gitignore
├── config/
│   └── config.R                                    # Shared paths, cohort metadata, and R library config
└── 03_mesusie_finemapping/
    ├── R/
    │   ├── utils_qc.R                              # GWAS/BIM formatting, strand & allele harmonization
    │   ├── utils_ld.R                              # 1000G GRCh38 LD correlation matrix computation
    │   └── utils_plot.R                            # LocusZoom r2 bins, MESuSiE signal shapes, GRCh38 gene track
    ├── scripts/
    │   ├── 01_prepare_and_qc.R                     # QC summary stats, define +/- 500 kb loci, cache references
    │   ├── 02_run_mesusie.R                        # Run 5-way joint & pairwise (EUR+X) MESuSiE fine-mapping
    │   ├── 03_concordance_summary.R                # Concordance, transferability, and credible set summaries
    │   ├── 04a_plot_pairwise_3x4_grid.R            # 3x4 LocusZoom grids (GWAS P, MESuSiE PIP shapes, GRCh38 genes)
    │   └── 04b_plot_eaf_summary.R                  # Kessler lead-SNP allele flip audit & harmonized EAF heatmap
    └── slurm/
        └── run_plots.sh                            # CSD3 Slurm batch submission script for figure generation
