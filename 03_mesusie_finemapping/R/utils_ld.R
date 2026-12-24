library(snpStats)
library(data.table)

create_correlation_matrix <- function(geno_name, SNPs_in_region, chr_pos_vec = NULL, plink2_bin = "plink2") {
  if (!is.null(chr_pos_vec) && !grepl("\\.EUR\\.", basename(geno_name))) {
    parts   <- strsplit(chr_pos_vec, "_", fixed = TRUE)
    chr_val <- as.integer(parts[[1]][1])
    pos_vec <- as.integer(vapply(parts, `[`, character(1), 2))
    bp_min  <- min(pos_vec, na.rm = TRUE)
    bp_max  <- max(pos_vec, na.rm = TRUE)

    tmp_prefix <- tempfile(pattern = "ld_win_")
    on.exit(unlink(paste0(tmp_prefix, c(".bed", ".bim", ".fam", ".log"))), add = TRUE)

    cmd <- sprintf(
      "%s --bfile %s --chr %d --from-bp %d --to-bp %d --make-bed --out %s > /dev/null 2>&1",
      plink2_bin, geno_name, chr_val, bp_min, bp_max, tmp_prefix
    )
    if (system(cmd) != 0 || !file.exists(paste0(tmp_prefix, ".bim"))) return(NULL)

    bim <- fread(paste0(tmp_prefix, ".bim"), select = c(1, 2, 4), header = FALSE, col.names = c("CHR", "V2", "POS"))
    bim[, CHR_POS := paste0(CHR, "_", POS)]

    m <- match(chr_pos_vec, bim$CHR_POS)
    keep <- !is.na(m)
    if (sum(keep) < 5L) return(NULL)

    panel_snps <- bim$V2[m[keep]]
    out_names  <- SNPs_in_region[keep]

    dup <- duplicated(panel_snps)
    panel_snps <- panel_snps[!dup]
    out_names  <- out_names[!dup]
    if (length(panel_snps) < 5L) return(NULL)

    geno_data <- read.plink(paste0(tmp_prefix, ".bed"), select.snps = panel_snps)
  } else {
    geno_data  <- read.plink(paste0(geno_name, ".bed"), select.snps = SNPs_in_region)
    panel_snps <- SNPs_in_region
    out_names  <- SNPs_in_region
  }

  plink_geno <- as(geno_data$genotypes, "numeric")
  plink_geno <- plink_geno[, match(panel_snps, geno_data$map$snp.name), drop = FALSE]

  plink_geno <- apply(plink_geno, 2, function(x) {
    x[is.na(x)] <- mean(x, na.rm = TRUE)
    return(x)
  })

  sds <- apply(plink_geno, 2, sd)
  valid_cols <- which(!is.na(sds) & sds > 0)
  if (length(valid_cols) < 5L) return(NULL)

  cov_mat <- cov2cor(crossprod(scale(plink_geno[, valid_cols, drop = FALSE])))
  rownames(cov_mat) <- colnames(cov_mat) <- out_names[valid_cols]
  return(cov_mat)
}
