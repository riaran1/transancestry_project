source("config/config.R")
source("03_mesusie_finemapping/R/utils_ld.R")
source("01_qc_and_harmonization/R/utils_unified_qc.R")

library(MESuSiE)
library(data.table)
library(dplyr)
library(snpStats)

target_pops <- c("EUR", "AFR", "EAS", "SAS", "AMR")
target_pops <- target_pops[target_pops %in% pops]

create_correlation_matrix <- function(geno_name, SNPs_in_region) {
  geno_data  <- read.plink(paste0(geno_name, ".bed"), select.snps = SNPs_in_region)
  plink_geno <- as(geno_data$genotypes, "numeric")
  plink_geno <- plink_geno[, match(SNPs_in_region, geno_data$map$snp.name), drop = FALSE]

  plink_geno <- apply(plink_geno, 2, function(x) {
    x[is.na(x)] <- mean(x, na.rm = TRUE)
    return(x)
  })

  sds <- apply(plink_geno, 2, sd)
  valid_cols <- which(!is.na(sds) & sds > 0)

  cov_mat <- cov2cor(crossprod(scale(plink_geno[, valid_cols, drop = FALSE])))
  rownames(cov_mat) <- colnames(cov_mat) <- SNPs_in_region[valid_cols]
  return(cov_mat)
}

run_5way_joint <- function(run_label, loci_df, gwas_list, bim_list) {
  sub_dir <- file.path(work_dir, run_label)
  dir.create(file.path(sub_dir, "locus_results"), showWarnings = FALSE, recursive = TRUE)

  message(sprintf("\n========================================================"))
  message(sprintf("5-WAY JOINT MESuSiE: %s (%d regions)", run_label, nrow(loci_df)))
  message(sprintf("Ancestries: %s", paste(target_pops, collapse = " + ")))
  message(sprintf("========================================================"))

  # 1. Harmonize GWAS alleles to EUR across all 5 ancestries
  common_snp_list <- lapply(target_pops[-1], function(p) find_common_snps(gwas_list[["EUR"]], gwas_list[[p]]))
  common_SNP <- Reduce(intersect, common_snp_list)

  gwas_subset <- list()
  for (pop in target_pops) {
    df <- gwas_list[[pop]] %>%
      filter(CHR_POS %in% common_SNP) %>%
      arrange(match(CHR_POS, common_SNP))
    if (pop != "EUR") {
      df <- allele_flip(gwas_subset[["EUR"]], df)
      df$Z <- df$BETA / df$SE
    }
    gwas_subset[[pop]] <- df
  }

  # 2. Harmonize 1000G BIM alleles to EUR across all 5 ancestries
  common_bim_list <- lapply(target_pops[-1], function(p) find_common_snps(bim_list[["EUR"]], bim_list[[p]]))
  common_bim <- Reduce(intersect, common_bim_list)
  eur_bim_sub <- bim_list[["EUR"]] %>% filter(CHR_POS %in% common_bim)

  # 3. Intersect GWAS & BIM
  shared_chr_pos <- intersect(common_SNP, common_bim)
  gwas_used <- lapply(gwas_subset, function(df) {
    df %>% filter(CHR_POS %in% shared_chr_pos) %>% arrange(match(CHR_POS, shared_chr_pos))
  })
  bim_final <- eur_bim_sub %>%
    filter(CHR_POS %in% shared_chr_pos) %>%
    arrange(match(CHR_POS, shared_chr_pos))

  saveRDS(list(gwas_used = gwas_used, bim_final = bim_final),
          file.path(sub_dir, "harmonized_data.rds"))

  # 4. Run MESuSiE per region
  summary_rows <- list()
  for (i in seq_len(nrow(loci_df))) {
    loc <- loci_df[i, ]
    w_s <- if (!is.null(loc$w_start)) loc$w_start else loc$START; w_e <- if (!is.null(loc$w_end)) loc$w_end else loc$END; idx <- which(bim_final$CHR == loc$CHR & bim_final$POS >= w_s & bim_final$POS <= w_e)
    if (length(idx) < 10L) {
      message(sprintf("  [%d/%d] Skipping %s (only %d common SNPs)", i, nrow(loci_df), loc$locus_id, length(idx)))
      next
    }

    snps_in_reg <- bim_final$V2[idx]
    z_list <- list()
    R_list <- list()
    ok <- TRUE

    for (pop in target_pops) {
      geno_prefix <- file.path(panel_dir, sprintf("1000G.%s.GRCh38", pop))
      R_mat <- tryCatch(
        create_correlation_matrix(geno_prefix, snps_in_reg, bim_final$CHR_POS[idx], plink2_bin = plink2),
        error = function(e) NULL
      )
      if (is.null(R_mat) || nrow(R_mat) < 5L) { ok <- FALSE; break }
      R_list[[pop]] <- R_mat

      z_vec <- gwas_used[[pop]]$Z[idx]
      names(z_vec) <- snps_in_reg
      z_list[[pop]] <- z_vec
    }
    if (!ok) {
      message(sprintf("  [%d/%d] Skipping %s (LD matrix error)", i, nrow(loci_df), loc$locus_id))
      next
    }

    # Keep only SNPs with non-zero variance in ALL 5 LD matrices
    valid_snps <- Reduce(intersect, lapply(R_list, rownames))
    if (length(valid_snps) < 10L) next
    R_list <- lapply(R_list, function(m) m[valid_snps, valid_snps, drop = FALSE])
    z_list <- lapply(z_list, function(z) z[valid_snps])

    N_vec <- sapply(target_pops, function(p) gwas_meta[[p]]$N_eff)
    fit <- tryCatch(
      meSuSie_core(R_list, z_list, L = 10, N = N_vec),
      error = function(e) {
        message(sprintf("  [%d/%d] Error in %s: %s", i, nrow(loci_df), loc$locus_id, e$message))
        NULL
      }
    )

    if (!is.null(fit)) {
      saveRDS(fit, file.path(sub_dir, "locus_results", sprintf("%s_mesusie_fit.rds", loc$locus_id)))
      n_cs    <- if (is.null(fit$cs$CS)) 0L else length(fit$cs$CS)
      max_pip <- max(fit$pip_config, na.rm = TRUE)
      min_cs  <- if (n_cs > 0L) min(vapply(fit$cs$CS, length, integer(1))) else NA_integer_

      summary_rows[[length(summary_rows) + 1L]] <- data.table(
        locus_id = loc$locus_id,
        CHR      = loc$CHR,
        w_start  = loc$w_start,
        w_end    = loc$w_end,
        n_snps   = length(valid_snps),
        n_cs     = n_cs,
        min_cs_n = min_cs,
        max_pip  = round(max_pip, 4)
      )
      message(sprintf("  [%d/%d] %s: %d SNPs | CS=%d | maxPIP=%.3f",
                      i, nrow(loci_df), loc$locus_id, length(valid_snps), n_cs, max_pip))
    }
  }

  sum_dt <- rbindlist(summary_rows)
  fwrite(sum_dt, file.path(sub_dir, "joint_5way_locus_summary.tsv"), sep = "\t")
  message(sprintf("Saved summary for %s -> %s", run_label, file.path(sub_dir, "joint_5way_locus_summary.tsv")))
}

# ==============================================================================
# RUN A: 5-way joint on original Kessler +/- 500 kb windows (uses cached RDS)
# ==============================================================================
loci_kessler <- as.data.frame(readRDS(file.path(cache_dir, "loci_dt.rds")))
gwas_kessler <- readRDS(file.path(cache_dir, "gwas_qc_list.rds"))
bim_kessler  <- readRDS(file.path(cache_dir, "bim_qc_list.rds"))
run_5way_joint("joint_5way_kessler_500kb", loci_kessler, gwas_kessler, bim_kessler)

# ==============================================================================
# RUN B: 5-way joint on the 94 merged MESuSiE-paper regions
# ==============================================================================
loci_paper_dt <- readRDS(file.path(cache_dir, "loci_dt_mesusie_paper.rds"))
win_paper <- loci_paper_dt[, .(CHR, w_start, w_end)]
setkey(win_paper, CHR, w_start, w_end)

gwas_paper <- list()
bim_paper  <- list()
qc_dir <- file.path(work_dir, "canonical_qc")

for (pop in target_pops) {
  message("Slicing paper regions from canonical QC for: ", pop)
  dt <- fread(file.path(qc_dir, sprintf("%s.canonical_qc.tsv.gz", pop)))
  dt[, `:=`(CHR_POS = paste0(CHR, "_", POS), s_pos = POS, e_pos = POS)]
  setkey(dt, CHR, s_pos, e_pos)
  dt_w <- foverlaps(dt, win_paper, nomatch = 0L)[, `:=`(w_start = NULL, w_end = NULL, s_pos = NULL, e_pos = NULL)]
  dt_w <- unique(dt_w, by = "CHR_POS")
  gwas_paper[[pop]] <- as.data.frame(dt_w)

  bim_path <- file.path(panel_dir, sprintf("1000G.%s.GRCh38.bim", pop))
  bim_paper[[pop]] <- unified_bim_qc(bim_path = bim_path, win_dt = win_paper)
  rm(dt, dt_w); gc(verbose = FALSE)
}

run_5way_joint("joint_5way_mesusie_paper", as.data.frame(loci_paper_dt), gwas_paper, bim_paper)
message("\n=== Both 5-Way Joint MESuSiE Runs Complete ===")
