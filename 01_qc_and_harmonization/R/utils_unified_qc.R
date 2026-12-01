library(data.table)

# Unified single-ancestry GWAS QC used across BOTH transferability/PAT and MESuSiE fine-mapping:
#   - Parses BETA (log OR or beta), SE (standard_error -> REGENIE_SE -> 95% CI), INFO, EAF, P, and F_CTRL
#   - Retains autosomes 1..22 with valid physical coordinates, finite BETA/SE > 0, and 0 < P <= 1
#   - Filters INFO >= info_min (0.3; skipped when INFO is absent, e.g. AMR)
#   - Filters MAF >= maf_min (0.001)
#   - Retains biallelic non-palindromic SNPs (A/C/G/T, excluding A/T & C/G) for unambiguous harmonization
#   - Deduplicates by CHR_POS keeping highest INFO (then smallest P)
unified_gwas_qc <- function(pop, filepath, n_eff, info_min = 0.3, maf_min = 0.001) {
  hdr <- names(fread(filepath, nrows = 0))

  chr_col   <- intersect(c("hm_chrom", "chromosome", "CHR"), hdr)[1]
  pos_col   <- intersect(c("hm_pos", "base_pair_location", "POS"), hdr)[1]
  alt_col   <- intersect(c("hm_effect_allele", "effect_allele", "ALT"), hdr)[1]
  ref_col   <- intersect(c("hm_other_allele", "other_allele", "REF"), hdr)[1]
  beta_col  <- intersect(c("hm_beta", "beta", "BETA"), hdr)[1]
  or_col    <- intersect(c("hm_odds_ratio", "odds_ratio", "OR"), hdr)[1]
  se_col    <- intersect(c("standard_error", "SE", "se"), hdr)[1]
  ciu_col   <- intersect(c("ci_upper"), hdr)[1]
  cil_col   <- intersect(c("ci_lower"), hdr)[1]
  info_col  <- intersect(c("additional_info"), hdr)[1]
  af_col    <- intersect(c("hm_effect_allele_frequency", "effect_allele_frequency", "EAF", "MAF"), hdr)[1]
  rs_col    <- intersect(c("hm_rsid", "rsid", "variant_id", "SNP"), hdr)[1]
  p_col     <- intersect(c("p_value", "P", "pval"), hdr)[1]
  ncase_col <- intersect(c("num_cases"), hdr)[1]
  nctrl_col <- intersect(c("num_controls"), hdr)[1]
  cref_col  <- intersect(c("controls_ref"), hdr)[1]
  chet_col  <- intersect(c("controls_het"), hdr)[1]
  calt_col  <- intersect(c("controls_alt"), hdr)[1]

  keep_cols <- na.omit(unique(c(
    chr_col, pos_col, alt_col, ref_col, beta_col, or_col, se_col,
    ciu_col, cil_col, info_col, af_col, rs_col, p_col,
    ncase_col, nctrl_col, cref_col, chet_col, calt_col
  )))
  dt <- fread(filepath, select = keep_cols)
  n_init <- nrow(dt)

  # Effect size (log-odds scale)
  beta_vec <- if (!is.na(beta_col)) suppressWarnings(as.numeric(dt[[beta_col]])) else rep(NA_real_, n_init)
  if (all(is.na(beta_vec)) && !is.na(or_col)) {
    or_val <- suppressWarnings(as.numeric(dt[[or_col]]))
    beta_vec <- ifelse(!is.na(or_val) & or_val > 0, log(or_val), NA_real_)
  }
  if (!is.na(info_col) && any(is.na(beta_vec))) {
    reg_b <- suppressWarnings(as.numeric(sub(".*REGENIE_BETA=([^;]+).*", "\\1", dt[[info_col]])))
    beta_vec <- ifelse(is.na(beta_vec), reg_b, beta_vec)
  }

  # Standard error
  se_vec <- if (!is.na(se_col)) suppressWarnings(as.numeric(dt[[se_col]])) else rep(NA_real_, n_init)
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

  # INFO score
  info_vec <- rep(NA_real_, n_init)
  has_info <- FALSE
  if (!is.na(info_col)) {
    has_info_tag <- grepl("INFO=", dt[[info_col]], fixed = TRUE)
    if (any(has_info_tag)) {
      has_info <- TRUE
      info_vec[has_info_tag] <- suppressWarnings(as.numeric(sub(".*INFO=([0-9.eE+-]+).*", "\\1", dt[[info_col]][has_info_tag])))
    }
  }

  # Control allele frequency (for binary-trait replication power formula in Stage 2)
  fctrl_vec <- rep(NA_real_, n_init)
  if (!is.na(cref_col) && !is.na(chet_col) && !is.na(calt_col)) {
    cref <- suppressWarnings(as.numeric(dt[[cref_col]]))
    chet <- suppressWarnings(as.numeric(dt[[chet_col]]))
    calt <- suppressWarnings(as.numeric(dt[[calt_col]]))
    ntot <- cref + chet + calt
    fctrl_vec <- ifelse(!is.na(ntot) & ntot > 0, (chet + 2 * calt) / (2 * ntot), NA_real_)
  }

  n_cases <- if (!is.na(ncase_col)) suppressWarnings(as.integer(median(dt[[ncase_col]], na.rm = TRUE))) else NA_integer_
  n_ctrls <- if (!is.na(nctrl_col)) suppressWarnings(as.integer(median(dt[[nctrl_col]], na.rm = TRUE))) else NA_integer_

  eaf_vec <- if (!is.na(af_col)) suppressWarnings(as.numeric(dt[[af_col]])) else rep(NA_real_, n_init)
  p_vec   <- if (!is.na(p_col)) suppressWarnings(as.numeric(dt[[p_col]])) else rep(NA_real_, n_init)

  out <- data.table(
    CHR    = suppressWarnings(as.integer(gsub("^chr", "", dt[[chr_col]], ignore.case = TRUE))),
    POS    = suppressWarnings(as.integer(dt[[pos_col]])),
    REF    = toupper(as.character(dt[[ref_col]])),
    ALT    = toupper(as.character(dt[[alt_col]])),
    BETA   = beta_vec,
    OR     = exp(beta_vec),
    SE     = se_vec,
    INFO   = info_vec,
    EAF    = eaf_vec,
    MAF    = ifelse(is.na(eaf_vec), NA_real_, pmin(eaf_vec, 1 - eaf_vec)),
    F_CTRL = fctrl_vec,
    SNP    = if (!is.na(rs_col)) as.character(dt[[rs_col]]) else NA_character_,
    P      = p_vec,
    N      = n_eff
  )
  rm(dt); gc()

  # Step A: Basic physical & statistical validity
  n0 <- nrow(out)
  out <- out[CHR %in% 1:22 & !is.na(POS) & !is.na(BETA) & !is.na(SE) & SE > 0 & !is.na(P) & P > 0 & P <= 1]
  rem_basic <- n0 - nrow(out)

  # Step B: INFO >= 0.3
  n0 <- nrow(out)
  if (has_info) {
    out <- out[is.na(INFO) | INFO >= info_min]
    rem_info <- n0 - nrow(out)
  } else {
    rem_info <- NA_integer_
  }

  # Step C: MAF >= 0.001
  n0 <- nrow(out)
  out <- out[!is.na(MAF) & MAF >= maf_min]
  rem_maf <- n0 - nrow(out)

  # Step D: Biallelic non-palindromic SNPs + deduplication
  n0 <- nrow(out)
  valid_alleles <- c("A", "C", "G", "T")
  palindromes   <- c("AT", "TA", "CG", "GC")
  out <- out[REF %in% valid_alleles & ALT %in% valid_alleles & REF != ALT & !(paste0(REF, ALT) %in% palindromes)]

  out[, CHR_POS := paste0(CHR, "_", POS)]
  out[is.na(SNP) | !nzchar(SNP) | SNP == "NA", SNP := paste0(CHR, ":", POS, ":", REF, ":", ALT)]
  out[, Z := BETA / SE]

  setorder(out, CHR, POS, -INFO, P)
  out <- unique(out, by = "CHR_POS")
  rem_allele_dup <- n0 - nrow(out)

  attrition <- data.table(
    Population               = pop,
    Initial_SNPs             = n_init,
    Removed_Basic_Validity   = rem_basic,
    Removed_INFO_lt_0.3      = rem_info,
    Removed_MAF_lt_0.001     = rem_maf,
    Removed_Indel_Palin_Dup  = rem_allele_dup,
    Clean_SNPs_Retained      = nrow(out),
    Retention_Pct            = round(100 * nrow(out) / n_init, 2),
    N_cases                  = n_cases,
    N_controls               = n_ctrls,
    N_eff                    = n_eff
  )

  return(list(data = out, attrition = attrition))
}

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
