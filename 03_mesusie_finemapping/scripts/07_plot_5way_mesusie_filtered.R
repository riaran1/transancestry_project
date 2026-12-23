source("config/config.R")

library(MESuSiE)
library(data.table)

run_labels <- c("joint_5way_kessler_500kb", "joint_5way_mesusie_paper")

# Thresholds matching the 3-tier filter
t1_pip_min   <- 0.50
t2_pip_min   <- 0.20
max_cs_size  <- 50L   # Flag giant diffuse credible sets (> 50 SNPs) as Tier 3

count_active_ancestries <- function(fit, pip_thresh = 0.05) {
  # MESuSiE stores per-configuration PIPs in pip_config (columns like EUR, AFR, EUR_AFR, etc.)
  if (!is.null(fit$pip_config) && is.matrix(fit$pip_config)) {
    # Check if any shared multi-ancestry configuration column has non-trivial PIP
    col_nms <- colnames(fit$pip_config)
    if (!is.null(col_nms)) {
      shared_cols <- grepl("_|\\+|,", col_nms)
      if (any(shared_cols) && max(fit$pip_config[, shared_cols, drop = FALSE], na.rm = TRUE) >= pip_thresh) {
        return(2L)
      }
    }
    # Fallback: count how many columns have max PIP >= pip_thresh
    n_active <- sum(apply(fit$pip_config, 2, function(x) max(x, na.rm = TRUE) >= pip_thresh))
    return(as.integer(n_active))
  }
  return(1L)
}

plot_filtered_run <- function(run_label) {
  sub_dir  <- file.path(work_dir, run_label)
  res_dir  <- file.path(sub_dir, "locus_results")
  plot_dir <- file.path(sub_dir, "mesusie_plots")
  t1_dir   <- file.path(plot_dir, "tier1_high_conf")
  t2_dir   <- file.path(plot_dir, "tier2_suggestive")

  dir.create(t1_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(t2_dir, showWarnings = FALSE, recursive = TRUE)

  if (!dir.exists(res_dir)) {
    message("Directory not found, skipping: ", res_dir)
    return(invisible(NULL))
  }

  rds_files <- sort(list.files(res_dir, pattern = "_mesusie_fit\\.rds$", full.names = TRUE))
  if (length(rds_files) == 0L) {
    message("No *_mesusie_fit.rds files found in: ", res_dir)
    return(invisible(NULL))
  }

  message(sprintf("\n=== Filtering & Plotting %s (%d loci) ===", run_label, length(rds_files)))
  log_rows <- list()

  for (f in rds_files) {
    locus_id <- sub("_mesusie_fit\\.rds$", "", basename(f))
    fit <- readRDS(f)

    cs_list  <- fit$cs$CS
    n_cs     <- if (is.null(cs_list)) 0L else length(cs_list)
    min_cs_n <- if (n_cs > 0L) min(vapply(cs_list, length, integer(1))) else NA_integer_

    max_pip <- if (!is.null(fit$pip_config)) {
      max(fit$pip_config, na.rm = TRUE)
    } else if (!is.null(fit$pip)) {
      max(fit$pip, na.rm = TRUE)
    } else {
      0
    }

    n_anc_sig <- count_active_ancestries(fit, pip_thresh = 0.05)

    # Classify into Tier 1 / Tier 2 / Tier 3 (Skip)
    tier   <- "Tier3_Skip"
    reason <- "Unknown"

    if (n_cs == 0L) {
      reason <- "No credible set returned"
    } else if (is.na(min_cs_n) || min_cs_n > max_cs_size) {
      reason <- sprintf("Diffuse CS (min CS size = %s > %d)", min_cs_n, max_cs_size)
    } else if (max_pip < t2_pip_min) {
      reason <- sprintf("Low max PIP (%.3f < %.2f)", max_pip, t2_pip_min)
    } else if (max_pip >= t1_pip_min) {
      tier   <- "Tier1_HighConf"
      reason <- sprintf("CS >= 1, min CS size %d, max PIP %.3f >= %.2f", min_cs_n, max_pip, t1_pip_min)
    } else if (max_pip >= t2_pip_min && n_anc_sig >= 2L) {
      tier   <- "Tier2_Suggestive"
      reason <- sprintf("CS >= 1, max PIP %.3f >= %.2f, multi-ancestry signal", max_pip, t2_pip_min)
    } else {
      reason <- sprintf("max PIP %.3f in [0.2, 0.5) but single-ancestry only", max_pip)
    }

    plotted <- FALSE
    out_png <- NA_character_

    if (tier %in% c("Tier1_HighConf", "Tier2_Suggestive")) {
      target_dir <- if (tier == "Tier1_HighConf") t1_dir else t2_dir
      out_png <- file.path(target_dir, sprintf("%s_mesusie_plot.png", locus_id))

      ok <- tryCatch({
        png(out_png, width = 10, height = 7, units = "in", res = 250)
        MESuSiE_Plot(fit)
        dev.off()
        TRUE
      }, error = function(e) {
        if (dev.cur() > 1L) dev.off()
        message(sprintf("  [Plot error] %s: %s", locus_id, e$message))
        FALSE
      })
      plotted <- ok
      if (!ok) reason <- paste(reason, "| MESuSiE_Plot error")
    }

    log_rows[[length(log_rows) + 1L]] <- data.table(
      locus_id  = locus_id,
      tier      = tier,
      n_cs      = n_cs,
      min_cs_n  = min_cs_n,
      max_pip   = round(max_pip, 4),
      n_anc_sig = n_anc_sig,
      plotted   = plotted,
      reason    = reason
    )
  }

  log_dt <- rbindlist(log_rows)
  log_path <- file.path(plot_dir, "mesusie_plot_filter_log.tsv")
  fwrite(log_dt, log_path, sep = "\t")

  message("  Summary:")
  print(log_dt[, .N, by = tier][order(tier)])
  message("  Saved filter/skip log -> ", log_path)
}

for (lbl in run_labels) {
  plot_filtered_run(lbl)
}
message("\n=== Filtered MESuSiE Plotting Complete ===")
