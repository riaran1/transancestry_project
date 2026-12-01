.libPaths(c("/rds/user/rr759/hpc-work/R_libs", .libPaths()))



library(MESuSiE)

library(data.table)

library(dplyr)

library(snpStats)

library(ggplot2)



# ==============================================================================

# 0. PATHS & SAMPLE SIZE CONFIGURATION (Consistent +/- 500 kb Windows)

# ==============================================================================

gwas_dir <- "/rds/user/rr759/hpc-work/kessler_data"

panel_dir <- "/rds/user/rr759/hpc-work/reference_data/1000_genomes/true_hg38_panels"

work_dir <- "/rds/user/rr759/hpc-work/kessler_data/mesusie_github_workflow_500kb"

kessler_csv <- "/rds/user/rr759/hpc-work/kessler_data/41586_2022_5448_MOESM5_ESM_loci.csv"

plink2 <- "/rds/user/rr759/hpc-work/tools/plink2"



HALF_WIN <- 500000L



dir.create(work_dir, showWarnings = FALSE, recursive = TRUE)

dir.create(file.path(work_dir, "summary_plots"), showWarnings = FALSE, recursive = TRUE)

dir.create(file.path(work_dir, "locuszoom_plots"), showWarnings = FALSE, recursive = TRUE)



calc_neff <- function(n_cases, n_controls) {

round(4 / ((1 / n_cases) + (1 / n_controls)))

}



gwas_meta <- list(

EUR = list(file = file.path(gwas_dir, "GCST90165267.h.tsv.gz"), N_eff = calc_neff(25657, 342869)), # 95,483

AFR = list(file = file.path(gwas_dir, "GCST90165263.h.tsv.gz"), N_eff = calc_neff(375, 8177)), # 1,434

EAS = list(file = file.path(gwas_dir, "GCST90165265.h.tsv.gz"), N_eff = calc_neff(101, 2044)), # 385

SAS = list(file = file.path(gwas_dir, "GCST90165269.h.tsv.gz"), N_eff = calc_neff(494, 9054)), # 1,874

AMR = list(file = file.path(gwas_dir, "GCST90435341.h.tsv.gz"), N_eff = calc_neff(4249, 132152)) # 16,467

)

pops <- names(gwas_meta)

cache_dir <- file.path(work_dir, "cache")
dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
