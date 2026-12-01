source("config/config.R")
source("03_mesusie_finemapping/R/utils_ld.R")

library(MESuSiE)
library(data.table)

# ==============================================================================
# 1. SINGLE-ANCESTRY GWAS_QC & BIM_QC (Cached once for both 5-way & Pairwise runs)
# ==============================================================================
format_for_gwas_qc <- function(filepath, n_eff) {
  hdr <- names(fread(filepath, nrows = 0))
  chr_col  <- intersect(c("hm_chrom", "chromosome", "CHR"), hdr)[1]
  pos_col  <- intersect(c("hm_pos", "base_pair_location", "POS"), hdr)[1]
  alt_col  <- intersect(c("hm_effect_allele", "effect_allele", "ALT"), hdr)[1]
  ref_col  <- intersect(c("hm_other_allele", "other_allele", "REF"), hdr)[1]
  beta_col <- intersect(c("hm_beta", "beta", "BETA"), hdr)[1]
  or_col   <- intersect(c("hm_odds_ratio", "odds_ratio", "OR"), hdr)[1]
  se_col   <- intersect(c("standard_error", "SE", "se"), hdr)[1]
  ciu_col  <- intersect(c("ci_upper"), hdr)[1]
  cil_col  <- intersect(c("ci_lower"), hdr)[1]
  info_col <- intersect(c("additional_info"), hdr)[1]
  af_col   <- intersect(c("hm_effect_allele_frequency", "effect_allele_frequency", "EAF", "MAF"), hdr)[1]
  rs_col   <- intersect(c("hm_rsid", "rsid", "variant_id", "SNP"), hdr)[1]
  p_col    <- intersect(c("p_value", "P", "pval"), hdr)[1]

  keep_cols <- na.omit(unique(c(chr_col, pos_col, alt_col, ref_col, beta_col, or_col, se_col, ciu_col, cil_col, info_col, af_col, rs_col, p_col)))
  dt <- fread(filepath, select = keep_cols)

  beta_vec <- if (!is.na(beta_col)) suppressWarnings(as.numeric(dt[[beta_col]])) else rep(NA_real_, nrow(dt))
  if (all(is.na(beta_vec)) && !is.na(or_col)) {
    or_val <- suppressWarnings(as.numeric(dt[[or_col]]))
    beta_vec <- ifelse(!is.na(or_val) & or_val > 0, log(or_val), NA_real_)
  }
  if (!is.na(info_col) && any(is.na(beta_vec))) {
    reg_b <- suppressWarnings(as.numeric(sub(".*REGENIE_BETA=([^;]+).*", "\\1", dt[[info_col]])))
    beta_vec <- ifelse(is.na(beta_vec), reg_b, beta_vec)
  }

  se_vec <- if (!is.na(se_col)) suppressWarnings(as.numeric(dt[[se_col]])) else rep(NA_real_, nrow(dt))
  if (!is.na(info_col) && any(is.na(se_vec))) {
    reg_se <- suppressWarnings(as.numeric(sub(".*REGENIE_SE=([^;]+).*", "\\1", dt[[info_col]])))
    se_vec <- ifelse(is.na(se_vec), reg_se, se_vec)
  }
  if (!is.na(ciu_col) && !is.na(cil_col) && any(is.na(se_vec))) {
    ciu <- suppressWarnings(as.numeric(dt[[ciu_col]]))
    cil <- suppressWarnings(as.numeric(dt[[cil_col]]))
    ci_se <- ifelse(!is.na(ciu) & !is.na(cil) & ciu > 0 & cil > 0, (log(ciu) - log(cil)) / (2 * 1.959964), NA_real_)
    se_vec <- ifelse(is.na(se_vec), ci_se, se_vec)
  }

  eaf_vec <- if (!is.na(af_col)) suppressWarnings(as.numeric(dt[[af_col]])) else rep(NA_real_, nrow(dt))

  out <- data.table(
    CHR  = suppressWarnings(as.integer(gsub("^chr", "", dt[[chr_col]], ignore.case = TRUE))),
    POS  = suppressWarnings(as.integer(dt[[pos_col]])),
    REF  = toupper(as.character(dt[[ref_col]])),
    ALT  = toupper(as.character(dt[[alt_col]])),
    BETA = beta_vec,
    SE   = se_vec,
    EAF  = eaf_vec,
    MAF  = ifelse(is.na(eaf_vec), 0.05, pmin(eaf_vec, 1 - eaf_vec)),
    SNP  = if (!is.na(rs_col)) as.character(dt[[rs_col]]) else NA_character_,
    P    = if (!is.na(p_col)) suppressWarnings(as.numeric(dt[[p_col]])) else NA_real_,
    N    = n_eff
  )
  rm(dt); gc()

  out <- out[!is.na(CHR) & !is.na(POS) & !is.na(BETA) & !is.na(SE) & SE > 0]
  out[, `:=`(s_pos = POS, e_pos = POS)]
  setkey(out, CHR, s_pos, e_pos)
  out <- foverlaps(out, win_dt, nomatch = 0L)[, `:=`(w_start = NULL, w_end = NULL, s_pos = NULL, e_pos = NULL)]
  out <- unique(out, by = c("CHR", "POS", "REF", "ALT"))

  out[, CHR_POS := paste0(CHR, "_", POS)]
  out[is.na(SNP) | !nzchar(SNP) | SNP == "NA", SNP := paste0(CHR, ":", POS, ":", REF, ":", ALT)]
  out[, Z := BETA / SE]
  if (all(is.na(out$P))) out[, P := 2 * pnorm(-abs(Z))]
  out <- out[!duplicated(CHR_POS)]
  return(as.data.frame(out))
}

message("\n=== Step 1: Running single-ancestry GWAS_QC & BIM_QC (+/- 500 kb) ===")
gwas_qc_list <- list()
bim_qc_list  <- list()

for (pop in pops) {
  message("Processing GWAS_QC & BIM_QC for: ", pop)
  raw_df <- format_for_gwas_qc(gwas_meta[[pop]]$file, gwas_meta[[pop]]$N_eff)
  gwas_qc_list[[pop]] <- GWAS_QC(raw_df, 0.001)
  rm(raw_df); gc()

  bim_path <- file.path(panel_dir, sprintf("1000G.%s.GRCh38.bim", pop))
  bdt <- fread(bim_path, col.names = c("CHR", "V2", "V3", "POS", "ALT", "REF"))
  bdt <- bdt[CHR %in% 1:22]
  bdt[, `:=`(s_pos = POS, e_pos = POS)]
  setkey(bdt, CHR, s_pos, e_pos)
  bdt <- foverlaps(bdt, win_dt, nomatch = 0L)[, `:=`(w_start = NULL, w_end = NULL, s_pos = NULL, e_pos = NULL)]
  bdt <- unique(bdt, by = c("CHR", "POS", "REF", "ALT"))
  bdt[, CHR_POS := paste0(CHR, "_", POS)]
  bim_qc_list[[pop]] <- GWAS_QC(as.data.frame(bdt), 0.001)
  rm(bdt); gc()
}


saveRDS(kessler_dt,   file.path(cache_dir, "kessler_dt.rds"))
saveRDS(loci_dt,      file.path(cache_dir, "loci_dt.rds"))
saveRDS(gwas_qc_list, file.path(cache_dir, "gwas_qc_list.rds"))
saveRDS(bim_qc_list,  file.path(cache_dir, "bim_qc_list.rds"))
