source("config/config.R")

library(data.table)
library(ggplot2)
library(patchwork)
library(scales)

mama_dir <- file.path(work_dir, "mama_meta_analysis")
qc_dir   <- file.path(work_dir, "canonical_qc")
out_dir  <- file.path(work_dir, "summary_plots", "pairwise_mama_plots")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

partner_pops <- c("AFR", "EAS", "SAS", "AMR")
k_snp_col <- names(kessler_dt)[grep("^(snp|rsid|variant_id|variant|markername|id)$", names(kessler_dt), ignore.case = TRUE)][1]
if (is.na(k_snp_col)) {
  kessler_dt[, Kessler_SNP := sprintf("chr%d:%d", CHR_clean, FINAL_POS)]
} else {
  kessler_dt[, Kessler_SNP := as.character(get(k_snp_col))]
}

pop_colors   <- c("AFR" = "#E41A1C", "EAS" = "#377EB8", "SAS" = "#4DAF4A", "AMR" = "#984EA3")

# Load pre-MAMA partner summary stats at Kessler lead positions & genome-wide quantiles
pre_kessler_list <- list()
pre_qq_list      <- list()
set.seed(123)

for (pop in partner_pops) {
  f_qc <- file.path(qc_dir, sprintf("%s.canonical_qc.tsv.gz", pop))
  dt <- fread(f_qc, select = c("SNP", "CHR", "POS", "EAF", "BETA", "SE", "Z", "P", "N"))
  dt[, `:=`(CHR = as.integer(CHR), POS = as.integer(POS))]

  # Match to Kessler lead positions
  k_sub <- merge(
    kessler_dt[, .(CHR = CHR_clean, POS = FINAL_POS, nearestGene, Kessler_SNP)],
    dt,
    by = c("CHR", "POS"),
    all.x = FALSE
  )
  k_sub[, Ancestry := pop]
  pre_kessler_list[[pop]] <- k_sub

  # Pre-MAMA QQ points
  p_valid <- pmax(as.numeric(dt$P[!is.na(dt$P)]), 1e-300)
  n_p <- length(p_valid)
  lambda_pre <- median(qchisq(p_valid, df = 1, lower.tail = FALSE)) / qchisq(0.5, df = 1)
  idx_q <- unique(round(seq(1, n_p, length.out = min(25000L, n_p))))
  p_sort <- sort(p_valid)[idx_q]
  pre_qq_list[[pop]] <- data.table(
    Ancestry = pop,
    Stage    = "Pre-MAMA (Single-Ancestry)",
    exp_logp = -log10(idx_q / (n_p + 1)),
    obs_logp = -log10(p_sort),
    lambda   = lambda_pre
  )
  rm(dt); gc(verbose = FALSE)
}
pre_kessler_dt <- rbindlist(pre_kessler_list, fill = TRUE)

# Read pairwise MAMA results (partner-ancestry .res files + .cf regression coefficients)
post_kessler_list <- list()
post_qq_list      <- list()
manh_list         <- list()
gain_summary_list <- list()
cf_list           <- list()

# Cumulative chromosome offsets for genome-wide Manhattan plots
chr_lengths <- c(
  248956422, 242193529, 198295559, 190214555, 181538259, 170805979,
  159345973, 145138636, 138394717, 133797422, 135086622, 133275309,
  114364328, 107043718, 101991189, 90338345,  83257441,  80373285,
  58617616,  64444167,  46709983,  50818468
)
chr_offsets <- c(0, cumsum(as.numeric(chr_lengths[-22])))
chr_centers <- chr_offsets + chr_lengths / 2

for (pop in partner_pops) {
  pair_dir <- file.path(mama_dir, sprintf("pairwise_EUR_%s", pop))
  res_file <- file.path(pair_dir, sprintf("CHIP_EUR_%s_%s_CHIP.res", pop, pop))
  ld_cf_f  <- file.path(pair_dir, sprintf("CHIP_EUR_%s_ld_reg.cf", pop))
  int_cf_f <- file.path(pair_dir, sprintf("CHIP_EUR_%s_int_reg.cf", pop))

  cat("Reading pairwise MAMA output:", res_file, "\n")
  res <- fread(res_file)
  res[, `:=`(
    CHR = as.integer(CHR),
    BP  = as.integer(BP),
    P_num = pmax(as.numeric(P), 1e-300),
    neg_log10P = -log10(pmax(as.numeric(P), 1e-300))
  )]

  # Parse 2x2 LD-score & intercept regression coefficients (EUR, Partner)
  if (file.exists(ld_cf_f) && file.exists(int_cf_f)) {
    ld_v  <- as.numeric(scan(ld_cf_f, quiet = TRUE))
    int_v <- as.numeric(scan(int_cf_f, quiet = TRUE))
    rg_est <- if (ld_v[1] > 0 && ld_v[4] > 0) ld_v[2] / sqrt(ld_v[1] * ld_v[4]) else NA_real_
    cf_list[[pop]] <- data.table(
      Pair            = sprintf("EUR + %s", pop),
      Partner         = pop,
      Omega_EUR_EUR   = ld_v[1],
      Omega_EUR_Part  = ld_v[2],
      Omega_Part_Part = ld_v[4],
      Genetic_Corr_rg = rg_est,
      Int_EUR_EUR     = int_v[1],
      Int_EUR_Part    = int_v[2],
      Int_Part_Part   = int_v[4]
    )
  }

  # Effective sample size gain summary
  gain_summary_list[[pop]] <- data.table(
    Ancestry        = pop,
    N_SNPs          = nrow(res),
    N_Orig          = median(res$N_ORIG, na.rm = TRUE),
    Median_Neff     = median(res$N_EFF, na.rm = TRUE),
    Median_Gain_X   = median(res$N_EFF / res$N_ORIG, na.rm = TRUE),
    GW_Sig_SNPs     = sum(res$P_num < 5e-8, na.rm = TRUE),
    Suggestive_SNPs = sum(res$P_num < 1e-5, na.rm = TRUE)
  )

  # Post-MAMA QQ points
  n_m <- nrow(res)
  lambda_post <- median(qchisq(res$P_num, df = 1, lower.tail = FALSE)) / qchisq(0.5, df = 1)
  idx_q <- unique(round(seq(1, n_m, length.out = min(25000L, n_m))))
  p_sort <- sort(res$P_num)[idx_q]
  post_qq_list[[pop]] <- data.table(
    Ancestry = pop,
    Stage    = "Post-MAMA (EUR + Partner)",
    exp_logp = -log10(idx_q / (n_m + 1)),
    obs_logp = -log10(p_sort),
    lambda   = lambda_post
  )

  # Downsample non-significant background SNPs (P > 0.01) for crisp, fast Manhattan plotting
  sig_snps <- res[P_num <= 0.01]
  bg_snps  <- res[P_num > 0.01]
  if (nrow(bg_snps) > 80000L) {
    bg_snps <- bg_snps[sample.int(.N, 80000L)]
  }
  m_sub <- rbind(sig_snps, bg_snps)
  m_sub[, `:=`(
    Ancestry = pop,
    cum_bp   = chr_offsets[CHR] + BP,
    chr_col  = ifelse(CHR %% 2 == 1, "odd", "even")
  )]
  manh_list[[pop]] <- m_sub[, .(Ancestry, CHR, BP, cum_bp, neg_log10P, chr_col)]

  # Match Kessler lead SNPs in MAMA output
  k_post <- merge(
    kessler_dt[, .(CHR = CHR_clean, BP = FINAL_POS, nearestGene, Kessler_SNP)],
    res[, .(CHR, BP, MAMA_SNP = SNP, MAMA_FREQ = FREQ, MAMA_BETA = BETA, MAMA_SE = SE, MAMA_Z = Z, MAMA_P = P_num, N_EFF, N_ORIG)],
    by = c("CHR", "BP"),
    all.x = FALSE
  )
  k_post[, Ancestry := pop]
  post_kessler_list[[pop]] <- k_post
  rm(res); gc(verbose = FALSE)
}

gain_dt <- rbindlist(gain_summary_list)
cf_dt   <- rbindlist(cf_list)
fwrite(gain_dt, file.path(out_dir, "pairwise_mama_neff_gain_summary.tsv"), sep = "\t")
if (nrow(cf_dt) > 0) fwrite(cf_dt, file.path(out_dir, "pairwise_mama_ldsc_coefficients.tsv"), sep = "\t")

# ==============================================================================
# FIGURE 1: 4x2 MANHATTAN & QQ GRID (PRE- vs POST-PAIRWISE MAMA)
# ==============================================================================
manh_dt <- rbindlist(manh_list)
qq_dt   <- rbind(rbindlist(pre_qq_list), rbindlist(post_qq_list))
kessler_cum_bp <- chr_offsets[kessler_dt$CHR_clean] + kessler_dt$FINAL_POS

manh_plots <- list()
qq_plots   <- list()

for (i in seq_along(partner_pops)) {
  pop <- partner_pops[i]
  sub_m <- manh_dt[Ancestry == pop]
  sub_q <- qq_dt[Ancestry == pop]
  l_pre  <- unique(sub_q[Stage == "Pre-MAMA (Single-Ancestry)", lambda])[1]
  l_post <- unique(sub_q[Stage == "Post-MAMA (EUR + Partner)", lambda])[1]

  y_top <- max(10, max(sub_m$neg_log10P, na.rm = TRUE) * 1.08)

  manh_plots[[i]] <- ggplot(sub_m, aes(x = cum_bp, y = neg_log10P, color = chr_col)) +
    geom_vline(xintercept = kessler_cum_bp, color = "#FDB863", alpha = 0.35, linewidth = 0.35) +
    geom_point(size = 0.65, alpha = 0.85, show.legend = FALSE) +
    geom_hline(yintercept = -log10(5e-8), linetype = "dashed", color = "#B2182B", linewidth = 0.45) +
    scale_color_manual(values = c("odd" = pop_colors[[pop]], "even" = "grey45")) +
    scale_x_continuous(
      breaks = chr_centers[c(1:12, 14, 16, 18, 20, 22)],
      labels = as.character(c(1:12, 14, 16, 18, 20, 22)),
      expand = c(0.01, 0.01)
    ) +
    scale_y_continuous(limits = c(0, y_top), expand = c(0.01, 0.01)) +
    labs(
      title = sprintf("Pairwise MAMA: %s (EUR + %s)", pop, pop),
      x = if (i == 4) "Chromosome (GRCh38)" else NULL,
      y = expression(-log[10](italic(P)))
    ) +
    theme_bw(base_size = 10) +
    theme(
      plot.title = element_text(face = "bold"),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank()
    )

  qq_lbl <- sprintf("Pre-MAMA \u03bb = %.3f\nPost-MAMA \u03bb = %.3f", l_pre, l_post)
  qq_plots[[i]] <- ggplot(sub_q, aes(x = exp_logp, y = obs_logp, color = Stage)) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey40") +
    geom_line(linewidth = 0.85) +
    annotate("label", x = 0.2, y = Inf, label = qq_lbl, hjust = 0, vjust = 1.15, size = 2.6, fill = "white", alpha = 0.9) +
    scale_color_manual(
      values = c("Pre-MAMA (Single-Ancestry)" = "grey55", "Post-MAMA (EUR + Partner)" = pop_colors[[pop]]),
      name = NULL
    ) +
    labs(
      title = sprintf("%s QQ Calibration", pop),
      x = if (i == 4) expression("Expected " -log[10](italic(P))) else NULL,
      y = expression("Observed " -log[10](italic(P)))
    ) +
    theme_bw(base_size = 10) +
    theme(
      plot.title = element_text(face = "bold"),
      panel.grid.minor = element_blank()
    )
}

fig1 <- ((manh_plots[[1]] | qq_plots[[1]]) + plot_layout(widths = c(3.2, 1))) /
        ((manh_plots[[2]] | qq_plots[[2]]) + plot_layout(widths = c(3.2, 1))) /
        ((manh_plots[[3]] | qq_plots[[3]]) + plot_layout(widths = c(3.2, 1))) /
        ((manh_plots[[4]] | qq_plots[[4]]) + plot_layout(widths = c(3.2, 1))) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title = "Pairwise MAMA Multi-Ancestry Meta-Analysis: Genome-Wide Signal & QQ Calibration",
    subtitle = "Vertical orange lines mark Kessler et al. CHIP sentinel loci; red dashed line marks P = 5e-8"
  ) &
  theme(legend.position = "bottom")

png(file.path(out_dir, "01_pairwise_mama_manhattan_qq_grid.png"),
    width = 16, height = 13.5, units = "in", res = 300, type = "cairo")
print(fig1)
dev.off()

# ==============================================================================
# FIGURE 2: KESSLER SENTINEL LOCI SIGNAL BOOST & SE REDUCTION (PRE vs POST MAMA)
# ==============================================================================
pre_kessler_dt  <- rbindlist(pre_kessler_list, fill = TRUE)
post_kessler_dt <- rbindlist(post_kessler_list, fill = TRUE)

comp_dt <- merge(
  pre_kessler_dt[, .(Ancestry, CHR, POS, nearestGene, Kessler_SNP, Pre_BETA = BETA, Pre_SE = SE, Pre_P = P, N_Orig = N)],
  post_kessler_dt[, .(Ancestry, CHR, BP, MAMA_BETA, MAMA_SE, MAMA_P, N_EFF)],
  by.x = c("Ancestry", "CHR", "POS"),
  by.y = c("Ancestry", "CHR", "BP")
)
comp_dt[, `:=`(
  Pre_logP  = -log10(pmax(as.numeric(Pre_P), 1e-300)),
  Post_logP = -log10(pmax(as.numeric(MAMA_P), 1e-300)),
  SE_Ratio  = Pre_SE / MAMA_SE,
  Locus_Lbl = sprintf("%s (chr%d:%d)", nearestGene, CHR, POS)
)]
fwrite(comp_dt, file.path(out_dir, "pairwise_mama_kessler_loci_comparison.tsv"), sep = "\t")

comp_dt[, Ancestry := factor(Ancestry, levels = partner_pops)]

p_scatter_p <- ggplot(comp_dt, aes(x = Pre_logP, y = Post_logP, color = Ancestry)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey45") +
  geom_hline(yintercept = -log10(5e-8), linetype = "dotted", color = "#B2182B") +
  geom_vline(xintercept = -log10(0.05), linetype = "dotted", color = "grey55") +
  geom_point(size = 2.8, alpha = 0.88) +
  geom_text(
    data = comp_dt[Post_logP > 8 & Pre_logP < 3],
    aes(label = nearestGene),
    size = 2.5, vjust = -0.7, show.legend = FALSE
  ) +
  scale_color_manual(values = pop_colors) +
  labs(
    title = "A. Kessler Sentinel Loci: Pre-MAMA vs. Pairwise MAMA Significance",
    subtitle = "Points above diagonal gain statistical power via cross-ancestry LD-aware borrowing from EUR",
    x = expression("Single-Ancestry Input " -log[10](italic(P))),
    y = expression("Pairwise MAMA " -log[10](italic(P)))
  ) +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(face = "bold"), panel.grid.minor = element_blank())

p_se_gain <- ggplot(comp_dt, aes(x = Ancestry, y = SE_Ratio, fill = Ancestry)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey40") +
  geom_boxplot(alpha = 0.85, outlier.shape = 21) +
  scale_fill_manual(values = pop_colors, guide = "none") +
  labs(
    title = expression(bold("B. Precision Gain (" * SE[orig] / SE[MAMA] * ") at Kessler Loci")),
    subtitle = "Ratio > 1 indicates tighter effect-size standard error after MAMA",
    x = NULL,
    y = expression(SE[orig] / SE[MAMA])
  ) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank())

fig2 <- (p_scatter_p | p_se_gain) +
  plot_layout(widths = c(1.35, 1.0), guides = "collect") &
  theme(legend.position = "bottom")

png(file.path(out_dir, "02_pairwise_mama_kessler_loci_boost.png"),
    width = 14.5, height = 6.5, units = "in", res = 300, type = "cairo")
print(fig2)
dev.off()

cat("Saved Pairwise MAMA plots and summary tables to:", out_dir, "\n")
