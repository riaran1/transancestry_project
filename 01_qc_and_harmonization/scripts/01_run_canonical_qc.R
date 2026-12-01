source("config/config.R")
source("01_qc_and_harmonization/R/utils_unified_qc.R")

library(data.table)

canonical_dir <- file.path(work_dir, "canonical_qc")
dir.create(canonical_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)

attrition_list <- list()
gwas_qc_list   <- list()
bim_qc_list    <- list()

for (pop in pops) {
  message("\n=== Running Canonical Unified QC for: ", pop, " ===")
  gwas_fpath <- if (file.exists(gwas_meta[[pop]]$file)) gwas_meta[[pop]]$file else file.path(gwas_dir, gwas_meta[[pop]]$file)

  res <- unified_gwas_qc(
    pop      = pop,
    filepath = gwas_fpath,
    n_eff    = gwas_meta[[pop]]$N_eff,
    info_min = 0.3,
    maf_min  = 0.001
  )

  dt <- res$data
  attrition_list[[pop]] <- res$attrition
  print(res$attrition)

  # 1. Export genome-wide canonical QC table for Python transferability / PAT / VEP
  out_tsv <- file.path(canonical_dir, sprintf("%s.canonical_qc.tsv.gz", pop))
  fwrite(
    dt[, .(SNP, CHR, POS, REF, ALT, EAF, OR, BETA, SE, Z, F_CTRL, INFO, P, N)],
    out_tsv,
    sep = "\t"
  )
  message("  Wrote genome-wide canonical QC: ", out_tsv)

  # 2. Slice +/- 500 kb windows for R pairwise MESuSiE fine-mapping
  dt[, `:=`(s_pos = POS, e_pos = POS)]
  setkey(dt, CHR, s_pos, e_pos)
  dt_win <- foverlaps(dt, win_dt, nomatch = 0L)[, `:=`(w_start = NULL, w_end = NULL, s_pos = NULL, e_pos = NULL)]
  dt_win <- unique(dt_win, by = "CHR_POS")
  gwas_qc_list[[pop]] <- as.data.frame(dt_win)

  bim_path <- file.path(panel_dir, sprintf("1000G.%s.GRCh38.bim", pop))
  bim_qc_list[[pop]] <- unified_bim_qc(bim_path = bim_path, win_dt = win_dt)

  rm(res, dt, dt_win); gc()
}

attrition_dt <- rbindlist(attrition_list)
fwrite(attrition_dt, file.path(canonical_dir, "qc_attrition_summary.tsv"), sep = "\t")

saveRDS(kessler_dt,   file.path(cache_dir, "kessler_dt.rds"))
saveRDS(loci_dt,      file.path(cache_dir, "loci_dt.rds"))
saveRDS(gwas_qc_list, file.path(cache_dir, "gwas_qc_list.rds"))
saveRDS(bim_qc_list,  file.path(cache_dir, "bim_qc_list.rds"))

message("\n=== Stage 1 Canonical QC Complete ===")
