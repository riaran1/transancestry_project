source("config/config.R")
source("03_mesusie_finemapping/R/utils_ld.R")
library(MESuSiE)

target_pops <- c("EUR", "AFR", "EAS", "SAS", "AMR")
target_pops <- target_pops[target_pops %in% pops]

hd   <- readRDS(file.path(work_dir, "joint_5way_kessler_500kb", "harmonized_data.rds"))
loci <- readRDS(file.path(cache_dir, "loci_dt.rds"))
loc  <- loci[1, ]

idx <- which(hd$bim_final$CHR == loc$CHR & hd$bim_final$POS >= loc$START & hd$bim_final$POS <= loc$END)
snps_in_reg <- hd$bim_final$V2[idx]
cpos_in_reg <- hd$bim_final$CHR_POS[idx]

R_list <- list()
z_list <- list()

for (pop in target_pops) {
  geno_prefix <- file.path(panel_dir, sprintf("1000G.%s.GRCh38", pop))
  R_mat <- create_correlation_matrix(geno_prefix, snps_in_reg, cpos_in_reg, plink2_bin = plink2)
  if (is.null(R_mat) || nrow(R_mat) < 5L) stop(sprintf("LD matrix failed for %s", pop))
  R_list[[pop]] <- R_mat

  df_sub <- hd$gwas_used[[pop]][idx, , drop = FALSE]
  z_list[[pop]] <- data.frame(
    SNP  = snps_in_reg,
    Beta = df_sub$BETA,
    Se   = df_sub$SE,
    Z    = df_sub$Z,
    N    = df_sub$N,
    POS  = df_sub$POS,
    row.names = snps_in_reg,
    stringsAsFactors = FALSE
  )
}

valid_snps <- Reduce(intersect, lapply(R_list, rownames))
R_list <- lapply(R_list, function(m) m[valid_snps, valid_snps, drop = FALSE])
z_list <- lapply(z_list, function(df) df[valid_snps, , drop = FALSE])

message(sprintf("Running meSuSie_core smoke test on %s (%d shared SNPs, %d pops)...",
                loc$locus_id, length(valid_snps), length(target_pops)))

fit <- meSuSie_core(R_list, z_list, L = 10)
if (is.null(fit)) stop("meSuSie_core returned NULL")

message("SMOKE TEST PASSED!")
print(str(fit, max.level = 1))
