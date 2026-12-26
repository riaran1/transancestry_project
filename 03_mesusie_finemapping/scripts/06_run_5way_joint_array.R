source("config/config.R")
source("03_mesusie_finemapping/R/utils_ld.R")
library(MESuSiE)

# ---- 1. Parse Slurm array index ----
task_id <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "1"))
if (is.na(task_id) || task_id < 1L) stop("Invalid SLURM_ARRAY_TASK_ID")

target_pops <- c("EUR", "AFR", "EAS", "SAS", "AMR")
target_pops <- target_pops[target_pops %in% pops]

out_dir <- file.path(work_dir, "joint_5way_kessler_500kb", "locus_results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- 2. Load loci list (adjust if your paper loci are stored in a separate RDS) ----
loci_dt <- readRDS(file.path(cache_dir, "loci_dt.rds"))
loci_df <- as.data.frame(loci_dt)

if (task_id > nrow(loci_df)) {
  message(sprintf("Task ID %d > total loci (%d); exiting cleanly.", task_id, nrow(loci_df)))
  quit(save = "no", status = 0)
}

loc <- loci_df[task_id, ]
out_file <- file.path(out_dir, sprintf("%s_5way_mesusie.rds", loc$locus_id))

if (file.exists(out_file)) {
  message(sprintf("[%d/%d] Already done: %s -> skipping.", task_id, nrow(loci_df), out_file))
  quit(save = "no", status = 0)
}

# ---- 3. Load harmonized data & slice locus ----
hd <- readRDS(file.path(work_dir, "joint_5way_kessler_500kb", "harmonized_data.rds"))
idx <- which(
  hd$bim_final$CHR == loc$CHR &
  hd$bim_final$POS >= loc$START &
  hd$bim_final$POS <= loc$END
)

if (length(idx) < 10L) {
  message(sprintf("[%d/%d] Skipping %s (fewer than 10 SNPs).", task_id, nrow(loci_df), loc$locus_id))
  quit(save = "no", status = 0)
}

snps_in_reg <- hd$bim_final$V2[idx]
cpos_in_reg <- hd$bim_final$CHR_POS[idx]

R_list <- list()
z_list <- list()

for (pop in target_pops) {
  geno_prefix <- file.path(panel_dir, sprintf("1000G.%s.GRCh38", pop))
  R_mat <- create_correlation_matrix(geno_prefix, snps_in_reg, cpos_in_reg, plink2_bin = plink2)
  if (is.null(R_mat) || nrow(R_mat) < 5L) {
    stop(sprintf("LD matrix failed for %s at %s", pop, loc$locus_id))
  }
  R_list[[pop]] <- R_mat

  df_sub <- hd$gwas_used[[pop]][idx, , drop = FALSE]
  z_list[[pop]] <- data.frame(
    SNP       = snps_in_reg,
    Beta      = df_sub$BETA,
    Se        = df_sub$SE,
    Z         = df_sub$Z,
    N         = df_sub$N,
    POS       = df_sub$POS,
    row.names = snps_in_reg,
    stringsAsFactors = FALSE
  )
}

valid_snps <- Reduce(intersect, lapply(R_list, rownames))
if (length(valid_snps) < 10L) {
  message(sprintf("[%d/%d] Skipping %s (%d shared SNPs < 10).", task_id, nrow(loci_df), loc$locus_id, length(valid_snps)))
  quit(save = "no", status = 0)
}

R_list <- lapply(R_list, function(m) m[valid_snps, valid_snps, drop = FALSE])
z_list <- lapply(z_list, function(df) df[valid_snps, , drop = FALSE])

# ---- 4. Run MESuSiE ----
message(sprintf("[%d/%d] Running meSuSie_core on %s (%d shared SNPs, %d pops)...",
                task_id, nrow(loci_df), loc$locus_id, length(valid_snps), length(target_pops)))

t_fit <- system.time({
  fit <- meSuSie_core(R_list, z_list, L = 10)
})

if (is.null(fit)) stop(sprintf("meSuSie_core returned NULL at %s", loc$locus_id))

saveRDS(
  list(
    locus_id   = loc$locus_id,
    chr        = loc$CHR,
    start      = loc$START,
    end        = loc$END,
    n_snps     = length(valid_snps),
    elapsed_min = t_fit[["elapsed"]] / 60,
    fit        = fit
  ),
  out_file
)

message(sprintf("[%d/%d] DONE %s in %.1f min -> %s",
                task_id, nrow(loci_df), loc$locus_id, t_fit[["elapsed"]] / 60, out_file))
