library(snpStats)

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
