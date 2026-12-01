source("config/config.R")
source("03_mesusie_finemapping/R/utils_ld.R")

library(MESuSiE)
library(data.table)
library(dplyr)
library(snpStats)

kessler_dt   <- readRDS(file.path(cache_dir, "kessler_dt.rds"))
loci_dt      <- readRDS(file.path(cache_dir, "loci_dt.rds"))
gwas_qc_list <- readRDS(file.path(cache_dir, "gwas_qc_list.rds"))
bim_qc_list  <- readRDS(file.path(cache_dir, "bim_qc_list.rds"))


# ==============================================================================
# 2. MODULAR RUNNER FOR ANY ANCESTRY SUBSET (5-WAY JOINT OR PAIRWISE EUR+X)
# ==============================================================================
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

run_mesusie_subset <- function(run_label, target_pops) {
  sub_dir <- file.path(work_dir, run_label)
  dir.create(sub_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(file.path(sub_dir, "locus_results"), showWarnings = FALSE, recursive = TRUE)
  dir.create(file.path(sub_dir, "kriging_plots"), showWarnings = FALSE, recursive = TRUE)

  message(sprintf("\n========================================================"))
  message(sprintf("RUNNING ANALYSIS: %s (%s)", run_label, paste(target_pops, collapse = " + ")))
  message(sprintf("========================================================"))

  # 2A. Harmonize GWAS alleles to EUR
  common_snp_list <- lapply(target_pops[-1], function(p) find_common_snps(gwas_qc_list[["EUR"]], gwas_qc_list[[p]]))
  common_SNP <- Reduce(intersect, common_snp_list)

  gwas_subset <- list()
  for (pop in target_pops) {
    df <- gwas_qc_list[[pop]] %>%
      filter(CHR_POS %in% common_SNP) %>%
      arrange(match(CHR_POS, common_SNP))

    if (pop != "EUR") {
      flipped <- df$ALT != gwas_subset[["EUR"]]$ALT
      df <- allele_flip(gwas_subset[["EUR"]], df)
      df$Z <- df$BETA / df$SE
      if ("EAF" %in% names(df)) {
        df$EAF <- ifelse(flipped & !is.na(df$EAF), 1 - df$EAF, df$EAF)
      }
    }
    gwas_subset[[pop]] <- df
  }

  # 2B. Harmonize BIM panels & standardize V2 IDs
  common_bim_list <- lapply(target_pops[-1], function(p) find_common_snps(bim_qc_list[["EUR"]], bim_qc_list[[p]]))
  common_SNP_bim  <- Reduce(intersect, common_bim_list)

  EUR_bim_subset  <- bim_qc_list[["EUR"]] %>% filter(CHR_POS %in% common_SNP_bim)
  common_SNP_GWAS <- find_common_snps(gwas_subset[["EUR"]], EUR_bim_subset)
  message(sprintf("[%s] Harmonized SNPs across GWAS + LD panels: %d", run_label, length(common_SNP_GWAS)))

  gwas_used <- lapply(gwas_subset, function(df) {
    df %>%
      filter(CHR_POS %in% common_SNP_GWAS) %>%
      arrange(match(CHR_POS, common_SNP_GWAS))
  })

  EUR_bim_final <- EUR_bim_subset %>%
    filter(CHR_POS %in% common_SNP_GWAS) %>%
    arrange(match(CHR_POS, common_SNP_GWAS))

  for (pop in target_pops) {
    pop_bim <- bim_qc_list[[pop]] %>%
      filter(CHR_POS %in% common_SNP_GWAS) %>%
      arrange(match(CHR_POS, common_SNP_GWAS))

    pop_ref_df <- data.frame(SNP = pop_bim$V2, REF = gwas_used[["EUR"]]$REF)
    ref_allele_file <- file.path(sub_dir, sprintf("REF_Allele_%s.txt", pop))
    snplist_file    <- file.path(sub_dir, sprintf("harmonized_snps_%s.txt", pop))
    write.table(pop_ref_df, ref_allele_file, col.names = FALSE, row.names = FALSE, quote = FALSE)
    write.table(pop_ref_df$SNP, snplist_file, col.names = FALSE, row.names = FALSE, quote = FALSE)

    bfile_in  <- file.path(panel_dir, sprintf("1000G.%s.GRCh38", pop))
    bfile_out <- file.path(sub_dir, sprintf("1000G.%s.GRCh38.used", pop))

    cmd <- sprintf("%s --bfile %s --extract %s --ref-allele %s 2 1 --make-bed --out %s",
                   plink2, bfile_in, snplist_file, ref_allele_file, bfile_out)
    st <- system(cmd)
    if (st != 0) stop("PLINK2 failed for ", run_label, " / ", pop)
  }

  v2_map <- setNames(EUR_bim_final$V2, EUR_bim_final$CHR_POS)
  for (pop in target_pops) {
    gwas_used[[pop]]$V2 <- unname(v2_map[gwas_used[[pop]]$CHR_POS])
    bim_file <- file.path(sub_dir, sprintf("1000G.%s.GRCh38.used.bim", pop))
    b <- fread(bim_file, header = FALSE)
    b[, CHR_POS := paste0(V1, "_", V4)]
    b[, V2 := unname(v2_map[CHR_POS])]
    if (any(is.na(b$V2))) stop("Unmapped variant IDs in ", bim_file)
    fwrite(b[, .(V1, V2, V3, V4, V5, V6)], bim_file, sep = "\t", col.names = FALSE)
  }
  saveRDS(list(gwas_used = gwas_used, bim_final = EUR_bim_final),
          file.path(sub_dir, "harmonized_data.rds"))

  # 2C. Fine-map every +/- 500 kb locus & record r2 vs Top PIP SNP and vs Lead SNP
  all_pips_list <- list()

  for (i in seq_len(nrow(loci_dt))) {
    loc <- loci_dt[i]
    region_snps <- EUR_bim_final %>%
      filter(CHR == loc$CHR, POS >= loc$START, POS <= loc$END) %>%
      arrange(POS)

    if (nrow(region_snps) < 10) next
    SNPs_in_region <- region_snps$V2

    R_list <- list()
    sumstat_list <- list()
    for (pop in target_pops) {
      bfile_used <- file.path(sub_dir, sprintf("1000G.%s.GRCh38.used", pop))
      R_list[[pop]] <- create_correlation_matrix(bfile_used, SNPs_in_region)
    }

    poly_snps <- Reduce(intersect, lapply(R_list, rownames))
    if (length(poly_snps) < 10) next

    for (pop in target_pops) {
      R_mat <- R_list[[pop]][poly_snps, poly_snps, drop = FALSE]
      R_list[[pop]] <- R_mat

      df_reg <- gwas_used[[pop]] %>%
        filter(V2 %in% poly_snps) %>%
        arrange(match(V2, poly_snps))

      ss <- data.frame(
        SNP  = poly_snps,
        Beta = df_reg$BETA,
        Se   = df_reg$SE,
        Z    = df_reg$Z,
        N    = df_reg$N,
        POS  = df_reg$POS,
        row.names = poly_snps
      )
      sumstat_list[[pop]] <- ss

      if (run_label == "5anc_joint") {
        diag_res <- tryCatch(kriging_rss(ss$Z, R_mat), error = function(e) NULL)
        if (!is.null(diag_res)) {
          pdf(file.path(sub_dir, "kriging_plots", sprintf("%s_%s_kriging.pdf", loc$locus_id, pop)))
          print(diag_res$plot)
          dev.off()
        }
      }
    }

    saveRDS(
      list(summ_stat_list = sumstat_list, LD_list = R_list),
      file.path(sub_dir, "locus_results", sprintf("%s_mesusie_inputs.rds", loc$locus_id))
    )

    fit <- tryCatch(
      meSuSie_core(R_list, sumstat_list, L = 10),
      error = function(e) {
        message(sprintf("[%s] meSuSie_core error at %s: %s", run_label, loc$locus_id, e$message))
        return(NULL)
      }
    )

    if (!is.null(fit)) {
      saveRDS(fit, file.path(sub_dir, "locus_results", sprintf("%s_mesusie_fit.rds", loc$locus_id)))

      pos_vec <- sumstat_list[["EUR"]]$POS
      z_eur   <- sumstat_list[["EUR"]]$Z
      R_eur   <- R_list[["EUR"]]

      # Top PIP SNP in this run
      top_idx <- which.max(fit$pip)
      top_snp <- poly_snps[top_idx]
      r2_top_eur <- as.numeric(R_eur[, top_idx]^2)
      r2_top_partner <- if (length(target_pops) == 2) as.numeric(R_list[[target_pops[2]]][, top_idx]^2) else r2_top_eur

      # Kessler Lead SNP(s) inside this locus window (pick sentinel with strongest EUR |Z| if >1)
      loc_leads <- kessler_dt[CHR_clean == loc$CHR & FINAL_POS >= loc$START & FINAL_POS <= loc$END]
      lead_pos_candidates <- unique(loc_leads$FINAL_POS)
      lead_indices <- which(pos_vec %in% lead_pos_candidates)

      if (length(lead_indices) > 0) {
        best_lead_idx <- lead_indices[which.max(abs(z_eur[lead_indices]))]
        r2_lead_eur <- as.numeric(R_eur[, best_lead_idx]^2)
        r2_lead_partner <- if (length(target_pops) == 2) as.numeric(R_list[[target_pops[2]]][, best_lead_idx]^2) else r2_lead_eur
        ref_lead_pos <- pos_vec[best_lead_idx]
      } else {
        r2_lead_eur <- rep(NA_real_, length(poly_snps))
        r2_lead_partner <- rep(NA_real_, length(poly_snps))
        ref_lead_pos <- NA_integer_
      }

      pip_dt <- data.table(
        analysis       = run_label,
        locus_id       = loc$locus_id,
        CHR            = loc$CHR,
        POS            = pos_vec,
        SNP            = poly_snps,
        PIP            = fit$pip,
        Z_EUR          = z_eur,
        r2_top_EUR     = r2_top_eur,
        r2_top_partner = r2_top_partner,
        r2_lead_EUR    = r2_lead_eur,
        r2_lead_partner= r2_lead_partner,
        ref_lead_pos   = ref_lead_pos,
        is_top_pip     = seq_along(poly_snps) == top_idx,
        is_kessler_lead= pos_vec %in% lead_pos_candidates
      )
      if (!is.null(fit$pip_config)) {
        pip_dt <- cbind(pip_dt, as.data.table(fit$pip_config))
      }
      all_pips_list[[loc$locus_id]] <- pip_dt
      message(sprintf("[%s] Completed %s | SNPs=%d | Max PIP=%.4f | CS=%d",
                      run_label, loc$locus_id, length(poly_snps), max(fit$pip), length(fit$cs$cs)))
    }
  }

  if (length(all_pips_list) > 0) {
    out_pips <- rbindlist(all_pips_list, fill = TRUE)
    setorder(out_pips, -PIP)
    fwrite(out_pips, file.path(sub_dir, sprintf("%s_mesusie_PIPs.tsv", run_label)), sep = "\t")
    return(out_pips)
  }
  return(NULL)
}

# Execute 5-way joint run + all 4 pairwise EUR+X runs
analyses <- list(
  "5anc_joint"       = c("EUR", "AFR", "EAS", "SAS", "AMR"),
  "pairwise_EUR_AFR" = c("EUR", "AFR"),
  "pairwise_EUR_EAS" = c("EUR", "EAS"),
  "pairwise_EUR_SAS" = c("EUR", "SAS"),
  "pairwise_EUR_AMR" = c("EUR", "AMR")
)

all_results <- list()
for (nm in names(analyses)) {
  all_results[[nm]] <- run_mesusie_subset(nm, analyses[[nm]])
}

master_pips <- rbindlist(Filter(Negate(is.null), all_results), fill = TRUE)
fwrite(master_pips, file.path(work_dir, "all_analyses_500kb_mesusie_PIPs.tsv"), sep = "\t")



