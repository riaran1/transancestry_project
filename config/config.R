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

# ==============================================================================
# 1. SHARED KESSLER LEAD LOCI & +/- 500 KB FINE-MAPPING WINDOWS
# ==============================================================================
kessler_raw <- fread(kessler_csv)
if ("Trait" %in% names(kessler_raw)) kessler_raw <- kessler_raw[Trait == "CHIP_inclusive"]
if ("Model" %in% names(kessler_raw)) kessler_raw <- kessler_raw[Model == "ADD-WGR-FIRTH"]

chr_col <- names(kessler_raw)[grep("^(chr|chromosome|chr_hg38)$", names(kessler_raw), ignore.case = TRUE)][1]
pos_col <- names(kessler_raw)[grep("^(pos_hg38|bp_hg38|pos|bp|position|base_pair_location)$", names(kessler_raw), ignore.case = TRUE)][1]

kessler_raw[, CHR_clean := suppressWarnings(as.integer(gsub("^chr", "", as.character(get(chr_col)), ignore.case = TRUE)))]
kessler_raw[, FINAL_POS := suppressWarnings(as.integer(get(pos_col)))]
kessler_dt <- kessler_raw[CHR_clean %in% 1:22 & !is.na(FINAL_POS)]

# Merge overlapping +/- 500 kb windows around Kessler lead SNPs
tmp_win <- kessler_dt[, .(
  CHR     = CHR_clean,
  w_start = pmax(1L, FINAL_POS - HALF_WIN),
  w_end   = FINAL_POS + HALF_WIN
)]
setorder(tmp_win, CHR, w_start, w_end)
tmp_win[, grp := cumsum(w_start > shift(cummax(w_end), fill = -1L)), by = CHR]
loci_dt <- tmp_win[, .(START = min(w_start), END = max(w_end)), by = .(CHR, grp)]
loci_dt[, locus_id := sprintf("chr%d_%d_%d", CHR, START, END)]
loci_dt[, grp := NULL]

win_dt <- loci_dt[, .(CHR, w_start = START, w_end = END)]
setkey(win_dt, CHR, w_start, w_end)
