library(data.table)

# Unified GWAS QC:
# 1. Parses BETA (log OR or beta), SE (standard_error -> REGENIE_SE -> 95% CI), INFO, EAF, P
# 2. Filters INFO >= info_min (when available; skipped for AMR)
# 3. Filters MAF >= maf_min (0.001)
# 4. Retains biallelic non-palindromic SNPs for unambiguous cross-ancestry & 1000G LD alignment
unified_gwas_qc <- function(filepath, n_eff, win_dt = NULL, info_min = 0.3, maf_min = 0.001) {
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

  keep_cols <- na.omit(unique(c(
    chr_col, pos_col, alt_col, ref_col, beta_col, or_col,
    se_col, ciu_col, cil_col, info_col, af_col, rs_col, p_col
  )))
  dt <- fread(filepath, select = keep_cols)

  # Effect size (log-odds scale)
  beta_vec <- if (!is.na(beta_col)) suppressWarnings(as.numeric(dt[[beta_col]])) else rep(NA_real_, nrow(dt))
  if (all(is.na(beta_vec)) && !is.na(or_col)) {
    or_val <- suppressWarnings(as.numeric(dt[[or_col]]))
    beta_vec <- ifelse(!is.na(or_val) & or_val > 0, log(or_val), NA_real_)
  }
  if (!is.na(info_col) && any(is.na(beta_vec))) {
    reg_b <- suppressWarnings(as.numeric(sub(".*REGENIE_BETA=([^;]+).*", "\\1", dt[[info_col]])))
    beta_vec <- ifelse(is.na(beta_vec), reg_b, beta_vec)
  }

  # Standard error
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

  # INFO score (when present in additional_info)
  info_vec <- rep(NA_real_, nrow(dt))
  if (!is.na(info_col)) {
    has_info_tag <- grepl("INFO=", dt[[info_col]], fixed = TRUE)
    info_vec[has_info_tag] <- suppressWarnings(as.numeric(sub(".*INFO=([0-9.eE+-]+).*", "\\1", dt[[info_col]][has_info_tag])))
  }

  eaf_vec <- if (!is.na(af_col)) suppressWarnings(as.numeric(dt[[af_col]])) else rep(NA_real_, nrow(dt))
  p_vec   <- if (!is.na(p_col)) suppressWarnings(as.numeric(dt[[p_col]])) else rep(NA_real_, nrow(dt))

  out <- data.table(
    CHR  = suppressWarnings(as.integer(gsub("^chr", "", dt[[chr_col]], ignore.case = TRUE))),
    POS  = suppressWarnings(as.integer(dt[[pos_col]])),
    REF  = toupper(as.character(dt[[ref_col]])),
    ALT  = toupper(as.character(dt[[alt_col]])),
    BETA = beta_vec,
    SE   = se_vec,
    INFO = info_vec,
    EAF  = eaf_vec,
    MAF  = ifelse(is.na(eaf_vec), NA_real_, pmin(eaf_vec, 1 - eaf_vec)),
    SNP  = if (!is.na(rs_col)) as.character(dt[[rs_col]]) else NA_character_,
    P    = p_vec,
    N    = n_eff
  )
  rm(dt); gc()

  # Core validity filters
  out <- out[CHR %in% 1:22 & !is.na(POS) & !is.na(BETA) & !is.na(SE) & SE > 0]
  out <- out[is.na(P) | (P > 0 & P <= 1)]

  # INFO >= 0.3 (keep NA INFO for cohorts without INFO column such as AMR)
  out <- out[is.na(INFO) | INFO >= info_min]

  # MAF >= 0.001
  out <- out[!is.na(MAF) & MAF >= maf_min]

  # Biallelic non-palindromic SNPs
  valid_alleles <- c("A", "C", "G", "T")
  palindromes   <- c("AT", "TA", "CG", "GC")
  out <- out[REF %in% valid_alleles & ALT %in% valid_alleles & REF != ALT & !(paste0(REF, ALT) %in% palindromes)]

  # Optional spatial window restriction (e.g., +/- 500 kb loci)
  if (!is.null(win_dt)) {
    out[, `:=`(s_pos = POS, e_pos = POS)]
    setkey(out, CHR, s_pos, e_pos)
    out <- foverlaps(out, win_dt, nomatch = 0L)[, `:=`(w_start = NULL, w_end = NULL, s_pos = NULL, e_pos = NULL)]
  }

  out[, CHR_POS := paste0(CHR, "_", POS)]
  out[is.na(SNP) | !nzchar(SNP) | SNP == "NA", SNP := paste0(CHR, ":", POS, ":", REF, ":", ALT)]
  out[, Z := BETA / SE]
  if (all(is.na(out$P))) out[, P := 2 * pnorm(-abs(Z))]

  # Deduplicate by CHR_POS keeping highest INFO (or smallest P)
  setorder(out, CHR, POS, -INFO, P)
  out <- unique(out, by = "CHR_POS")
  return(as.data.frame(out))
}

# Unified 1000G .bim QC (matches unified_gwas_qc allele rules without MESuSiE::GWAS_QC)
unified_bim_qc <- function(bim_path, win_dt = NULL) {
  bdt <- fread(bim_path, col.names = c("CHR", "V2", "V3", "POS", "ALT", "REF"))
  bdt[, `:=`(
    CHR = suppressWarnings(as.integer(CHR)),
    POS = suppressWarnings(as.integer(POS)),
    REF = toupper(as.character(REF)),
    ALT = toupper(as.character(ALT))
  )]
  valid_alleles <- c("A", "C", "G", "T")
  palindromes   <- c("AT", "TA", "CG", "GC")
  bdt <- bdt[CHR %in% 1:22 & !is.na(POS) &
               REF %in% valid_alleles & ALT %in% valid_alleles &
               REF != ALT & !(paste0(REF, ALT) %in% palindromes)]

  if (!is.null(win_dt)) {
    bdt[, `:=`(s_pos = POS, e_pos = POS)]
    setkey(bdt, CHR, s_pos, e_pos)
    bdt <- foverlaps(bdt, win_dt, nomatch = 0L)[, `:=`(w_start = NULL, w_end = NULL, s_pos = NULL, e_pos = NULL)]
  }

  bdt[, CHR_POS := paste0(CHR, "_", POS)]
  bdt <- unique(bdt, by = "CHR_POS")
  return(as.data.frame(bdt))
}
