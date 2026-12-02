source("config/config.R")
source("03_mesusie_finemapping/R/utils_plot.R")

library(data.table)
library(ggplot2)
library(patchwork)

if (file.exists(file.path(cache_dir, "kessler_dt.rds"))) {
  kessler_dt <- readRDS(file.path(cache_dir, "kessler_dt.rds"))
} else {
  kessler_dt <- fread(kessler_csv)
  if (!"CHR_clean" %in% names(kessler_dt)) {
    chr_col <- names(kessler_dt)[grep("^(chr|chromosome|chr_hg38)$", names(kessler_dt), ignore.case = TRUE)][1]
    kessler_dt[, CHR_clean := as.integer(gsub("^chr", "", as.character(get(chr_col)), ignore.case = TRUE))]
  }
  if (!"FINAL_POS" %in% names(kessler_dt)) {
    pos_col <- names(kessler_dt)[grep("^(pos_hg38|bp_hg38|pos|bp|position|base_pair_location)$", names(kessler_dt), ignore.case = TRUE)][1]
    kessler_dt[, FINAL_POS := as.integer(get(pos_col))]
  }
}

loci_dt <- if (file.exists(file.path(cache_dir, "loci_dt.rds"))) {
  readRDS(file.path(cache_dir, "loci_dt.rds"))
} else {
  fread(file.path(work_dir, "kessler_500kb_loci.tsv"))
}
master_pips <- fread(file.path(work_dir, "all_analyses_500kb_mesusie_PIPs.tsv"))

genes_file <- file.path(cache_dir, "hg38_protein_coding_genes.tsv")
if (!file.exists(genes_file)) {
  stop("Missing ", genes_file)
}
genes_dt <- fread(genes_file)

partner_pops <- c("AFR", "EAS", "SAS", "AMR")
pair_labels  <- paste0("pairwise_EUR_", partner_pops)

# Helper to standardize any harmonized gwas_used data.frame
extract_gwas_dt <- function(df) {
  dt <- as.data.table(df)
  chr_c <- intersect(c("CHR", "chr", "V1"), names(dt))[1]
  pos_c <- intersect(c("POS", "pos", "BP", "bp", "V4"), names(dt))[1]
  snp_c <- intersect(c("SNP", "snp", "RSID", "rsid", "V2"), names(dt))[1]
  z_c   <- intersect(c("Z", "z"), names(dt))[1]
  p_c   <- intersect(c("P", "p", "PVAL", "pval"), names(dt))[1]

  dt[, `:=`(
    CHR = as.integer(gsub("^chr", "", as.character(get(chr_c)), ignore.case = TRUE)),
    POS = as.integer(get(pos_c)),
    SNP = if (!is.na(snp_c)) as.character(get(snp_c)) else NA_character_
  )]

  if (!is.na(z_c)) {
    dt[, neg_log10P := -log10(pmax(2 * pnorm(-abs(as.numeric(get(z_c)))), 1e-300))]
  } else if (!is.na(p_c)) {
    dt[, neg_log10P := -log10(pmax(as.numeric(get(p_c)), 1e-300))]
  } else {
    stop("Neither Z nor P column found in gwas_used.")
  }
  dt[, .(CHR, POS, SNP, neg_log10P)]
}

marginal_list <- list()
eur_list      <- list()
for (i in seq_along(partner_pops)) {
  pop <- partner_pops[i]
  an  <- pair_labels[i]
  harm <- readRDS(file.path(work_dir, an, "harmonized_data.rds"))

  eur_list[[an]] <- extract_gwas_dt(harm$gwas_used[["EUR"]])

  df_p <- extract_gwas_dt(harm$gwas_used[[pop]])
  df_p[, `:=`(analysis = an, partner = pop)]
  marginal_list[[an]] <- df_p
}
eur_marginal_dt <- unique(rbindlist(eur_list), by = c("CHR", "POS"))
marginal_dt     <- rbindlist(marginal_list)

pair_pips <- master_pips[analysis %in% pair_labels]
pair_pips[, `:=`(CHR = as.integer(CHR), POS = as.integer(POS))]
pair_pips <- merge(
  pair_pips,
  marginal_dt[, .(analysis, CHR, POS, neg_log10P)],
  by = c("analysis", "CHR", "POS"),
  all.x = TRUE
)

# Identify joint analysis name if present in master_pips
joint_name <- grep("joint|5anc|all", unique(master_pips$analysis), value = TRUE, ignore.case = TRUE)[1]
joint_pips <- if (!is.na(joint_name)) master_pips[analysis == joint_name] else master_pips[0]

sig_shapes <- c(
  "EUR-specific"      = 24,
  "Ancestry-specific" = 25,
  "Shared"            = 23,
  "None"              = 16
)

out_grid_dir <- file.path(work_dir, "locuszoom_3x4_grids")
dir.create(out_grid_dir, showWarnings = FALSE, recursive = TRUE)

for (loc_id in unique(pair_pips$locus_id)) {
  loc_snps <- master_pips[locus_id == loc_id]
  loc_info <- loci_dt[locus_id == loc_id]
  if (nrow(loc_info) == 0) {
    c_val   <- as.integer(loc_snps$CHR[1])
    mid_pos <- as.integer(median(loc_snps$POS, na.rm = TRUE))
    loc_info <- loci_dt[CHR == c_val & START <= mid_pos & END >= mid_pos]
  }
  if (nrow(loc_info) > 0) {
    chr_num <- as.integer(loc_info$CHR[1])
    start_bp <- loc_info$START[1]
    end_bp   <- loc_info$END[1]
  } else {
    chr_num  <- as.integer(loc_snps$CHR[1])
    start_bp <- min(loc_snps$POS, na.rm = TRUE)
    end_bp   <- max(loc_snps$POS, na.rm = TRUE)
  }
  x_min <- start_bp / 1e6
  x_max <- end_bp / 1e6

  loc_kessler  <- kessler_dt[CHR_clean == chr_num & FINAL_POS >= start_bp & FINAL_POS <= end_bp]
  target_genes <- unique(na.omit(loc_kessler$nearestGene))
  lead_mb      <- unique(loc_kessler$FINAL_POS / 1e6)

  row1_plots <- list()
  row2_plots <- list()
  row3_plots <- list()

  # --- COLUMN 1: EUR ---
  # Row 1: Plot all EUR marginal GWAS variants in window directly (joined with r2_lead_EUR by POS)
  eur_r2_map <- unique(pair_pips[locus_id == loc_id, .(POS, r2_lead_EUR, is_kessler_lead)], by = "POS")
  eur_gwas_loc <- copy(eur_marginal_dt[CHR == chr_num & POS >= start_bp & POS <= end_bp])
  eur_gwas_loc <- merge(eur_gwas_loc, eur_r2_map, by = "POS", all.x = TRUE)
  eur_gwas_loc[, `:=`(
    POS_Mb      = POS / 1e6,
    r2_gwas_bin = factor(assign_r2_bin(r2_lead_EUR), levels = bin_levels)
  )]

  if (nrow(eur_gwas_loc) == 0) {
    row1_plots[[1]] <- ggplot() + theme_void() + ggtitle("EUR")
  } else {
    row1_plots[[1]] <- ggplot(eur_gwas_loc, aes(x = POS_Mb, y = neg_log10P)) +
      geom_hline(yintercept = -log10(5e-8), linetype = "dashed", color = "grey40", linewidth = 0.4) +
      geom_vline(xintercept = lead_mb, linetype = "dotted", color = "#B2182B", linewidth = 0.4) +
      geom_point(aes(color = r2_gwas_bin), size = 1.6, alpha = 0.85) +
      geom_point(data = eur_gwas_loc[is_kessler_lead == TRUE], shape = 23, size = 3.0, fill = "#D7191C", color = "black") +
      scale_color_manual(values = lz_palette, drop = FALSE, name = expression(r^2)) +
      scale_x_continuous(limits = c(x_min, x_max), expand = c(0.01, 0.01)) +
      labs(
        title = "EUR",
        x = NULL,
        y = expression(-log[10](italic(P)))
      ) +
      theme_bw(base_size = 10) +
      theme(
        plot.title = element_text(face = "bold", hjust = 0.5),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        panel.grid.minor = element_blank()
      )
  }

  # Row 2 of Column 1: Joint MESuSiE PIPs (or fallback to first pairwise run)
  sub_eur <- copy(joint_pips[locus_id == loc_id])
  if (nrow(sub_eur) == 0) {
    first_an <- pair_pips[locus_id == loc_id, analysis][1]
    sub_eur  <- copy(pair_pips[locus_id == loc_id & analysis == first_an])
  }

  if (nrow(sub_eur) == 0) {
    row2_plots[[1]] <- ggplot() + theme_void()
  } else {
    sub_eur[, `:=`(
      POS_Mb     = POS / 1e6,
      r2_pip_bin = factor(assign_r2_bin(r2_lead_EUR), levels = bin_levels),
      sig_class  = classify_mesusie_signal(sub_eur, "EUR", pip_thresh = 0.5)
    )]

    row2_plots[[1]] <- ggplot(sub_eur, aes(x = POS_Mb, y = PIP)) +
      geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey50", linewidth = 0.35) +
      geom_point(
        data = sub_eur[sig_class == "None"],
        aes(color = r2_pip_bin, shape = sig_class),
        size = 1.5, alpha = 0.75
      ) +
      geom_point(
        data = sub_eur[sig_class != "None"],
        aes(fill = r2_pip_bin, shape = sig_class),
        color = "black", size = 3.2, stroke = 0.6
      ) +
      geom_text(
        data = sub_eur[sig_class != "None"],
        aes(label = SNP),
        vjust = -0.7, size = 2.4, fontface = "bold", check_overlap = TRUE
      ) +
      scale_color_manual(values = lz_palette, drop = FALSE, guide = "none") +
      scale_fill_manual(values = lz_palette, drop = FALSE, guide = "none") +
      scale_shape_manual(
        values = sig_shapes,
        drop = FALSE,
        name = "Signal (PIP > 0.5)",
        labels = c("EUR-specific", "Partner-specific", "Shared", "None")
      ) +
      scale_x_continuous(limits = c(x_min, x_max), expand = c(0.01, 0.01)) +
      scale_y_continuous(limits = c(0, 1.12), breaks = c(0, 0.25, 0.5, 0.75, 1.0)) +
      labs(
        x = NULL,
        y = "MESuSiE PIP"
      ) +
      theme_bw(base_size = 10) +
      theme(
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        panel.grid.minor = element_blank()
      )
  }

  row3_plots[[1]] <- build_gene_track(genes_dt, chr_num, x_min, x_max, highlight_genes = target_genes)

  # --- COLUMNS 2-5: AFR, EAS, SAS, AMR ---
  for (idx in seq_along(partner_pops)) {
    col_i <- idx + 1
    pop   <- partner_pops[idx]
    an    <- pair_labels[idx]
    sub   <- copy(pair_pips[locus_id == loc_id & analysis == an])

    if (nrow(sub) == 0) {
      row1_plots[[col_i]] <- ggplot() + theme_void() + ggtitle(pop)
      row2_plots[[col_i]] <- ggplot() + theme_void()
      row3_plots[[col_i]] <- build_gene_track(genes_dt, chr_num, x_min, x_max, target_genes) + labs(y = NULL)
      next
    }

    sub[, `:=`(
      POS_Mb      = POS / 1e6,
      r2_gwas_bin = factor(assign_r2_bin(r2_lead_partner), levels = bin_levels),
      r2_pip_bin  = factor(assign_r2_bin(r2_lead_EUR),     levels = bin_levels),
      sig_class   = classify_mesusie_signal(sub, pop, pip_thresh = 0.5)
    )]

    p_gwas <- ggplot(sub, aes(x = POS_Mb, y = neg_log10P)) +
      geom_hline(yintercept = -log10(5e-8), linetype = "dashed", color = "grey40", linewidth = 0.4) +
      geom_vline(xintercept = lead_mb, linetype = "dotted", color = "#B2182B", linewidth = 0.4) +
      geom_point(aes(color = r2_gwas_bin), size = 1.6, alpha = 0.85) +
      geom_point(data = sub[is_kessler_lead == TRUE], shape = 23, size = 3.0, fill = "#D7191C", color = "black") +
      scale_color_manual(values = lz_palette, drop = FALSE, guide = "none") +
      scale_x_continuous(limits = c(x_min, x_max), expand = c(0.01, 0.01)) +
      labs(
        title = sprintf("%s (EUR + %s)", pop, pop),
        x = NULL,
        y = NULL
      ) +
      theme_bw(base_size = 10) +
      theme(
        plot.title = element_text(face = "bold", hjust = 0.5),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        panel.grid.minor = element_blank()
      )

    p_pip <- ggplot(sub, aes(x = POS_Mb, y = PIP)) +
      geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey50", linewidth = 0.35) +
      geom_point(
        data = sub[sig_class == "None"],
        aes(color = r2_pip_bin, shape = sig_class),
        size = 1.5, alpha = 0.75
      ) +
      geom_point(
        data = sub[sig_class != "None"],
        aes(fill = r2_pip_bin, shape = sig_class),
        color = "black", size = 3.2, stroke = 0.6
      ) +
      geom_text(
        data = sub[sig_class != "None"],
        aes(label = SNP),
        vjust = -0.7, size = 2.4, fontface = "bold", check_overlap = TRUE
      ) +
      scale_color_manual(values = lz_palette, drop = FALSE, guide = "none") +
      scale_fill_manual(values = lz_palette, drop = FALSE, guide = "none") +
      scale_shape_manual(
        values = sig_shapes,
        drop = FALSE,
        name = "Signal (PIP > 0.5)",
        labels = c("EUR-specific", "Partner-specific", "Shared", "None"),
        guide = "none"
      ) +
      scale_x_continuous(limits = c(x_min, x_max), expand = c(0.01, 0.01)) +
      scale_y_continuous(limits = c(0, 1.12), breaks = c(0, 0.25, 0.5, 0.75, 1.0)) +
      labs(
        x = NULL,
        y = NULL
      ) +
      theme_bw(base_size = 10) +
      theme(
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        panel.grid.minor = element_blank()
      )

    p_gene <- build_gene_track(genes_dt, chr_num, x_min, x_max, highlight_genes = target_genes) + labs(y = NULL)

    row1_plots[[col_i]] <- p_gwas
    row2_plots[[col_i]] <- p_pip
    row3_plots[[col_i]] <- p_gene
  }

  full_grid <- (wrap_plots(row1_plots, nrow = 1) /
                wrap_plots(row2_plots, nrow = 1) /
                wrap_plots(row3_plots, nrow = 1)) +
    plot_layout(heights = c(1.1, 1.1, 0.95), guides = "collect") +
    plot_annotation(
      title = paste0("Multi-Ancestry Fine-Mapping: ", loc_id),
      subtitle = sprintf("Candidate locus gene(s) highlighted in orange: %s", paste(target_genes, collapse = ", "))
    ) &
    theme(legend.position = "bottom", legend.box = "horizontal")

  png(file.path(out_grid_dir, sprintf("%s_pairwise_3x4_grid.png", loc_id)),
      width = 19, height = 9.5, units = "in", res = 300, type = "cairo")
  print(full_grid)
  dev.off()
}
