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
    if (is.na(chr_col)) stop("No CHR column found in kessler_csv: ", paste(names(kessler_dt), collapse=", "))
    kessler_dt[, CHR_clean := as.integer(gsub("^chr", "", as.character(get(chr_col)), ignore.case = TRUE))]
  }
  if (!"FINAL_POS" %in% names(kessler_dt)) {
    pos_col <- names(kessler_dt)[grep("^(pos_hg38|bp_hg38|pos|bp|position|base_pair_location)$", names(kessler_dt), ignore.case = TRUE)][1]
    if (is.na(pos_col)) stop("No POS column found in kessler_csv: ", paste(names(kessler_dt), collapse=", "))
    kessler_dt[, FINAL_POS := as.integer(get(pos_col))]
  }
}

if (file.exists(file.path(cache_dir, "loci_dt.rds"))) {
  loci_dt <- readRDS(file.path(cache_dir, "loci_dt.rds"))
} else {
  loci_dt <- fread(file.path(work_dir, "kessler_500kb_loci.tsv"))
}
master_pips <- fread(file.path(work_dir, "all_analyses_500kb_mesusie_PIPs.tsv"))

# Load pre-cached GRCh38 protein-coding gene coordinates (CHR, start_mb, end_mb, gene_name)
genes_file <- file.path(cache_dir, "hg38_protein_coding_genes.tsv")
if (!file.exists(genes_file)) {
  stop("Missing ", genes_file, " — generate this 4-column TSV (CHR, start_mb, end_mb, gene_name) from your GENCODE/Ensembl GRCh38 annotation first.")
}
genes_dt <- fread(genes_file)

partner_pops <- c("AFR", "EAS", "SAS", "AMR")
pair_labels  <- paste0("pairwise_EUR_", partner_pops)

# Extract marginal GWAS -log10(P) for each partner ancestry from its pairwise harmonized_data.rds
marginal_list <- list()
for (i in seq_along(partner_pops)) {
  pop <- partner_pops[i]
  an  <- pair_labels[i]
  harm <- readRDS(file.path(work_dir, an, "harmonized_data.rds"))
  df_p <- as.data.table(harm$gwas_used[[pop]])
  df_p[, `:=`(
    analysis  = an,
    partner   = pop,
    SNP       = V2,
    neg_log10P = -log10(pmax(2 * pnorm(-abs(Z)), 1e-300))
  )]
  marginal_list[[an]] <- df_p[, .(analysis, partner, CHR, POS, SNP, neg_log10P)]
}
marginal_dt <- rbindlist(marginal_list)

# Merge marginal -log10(P) with PIPs and r2 values
pair_pips <- master_pips[analysis %in% pair_labels]
pair_pips <- merge(
  pair_pips,
  marginal_dt,
  by = c("analysis", "CHR", "POS", "SNP"),
  all.x = TRUE
)

# Shape mapping matching Gao et al. Fig. 6:
# 24 = upward triangle (EUR-specific), 25 = downward triangle (Ancestry-specific),
# 23 = diamond (Shared), 16 = circle (None)
sig_shapes <- c(
  "EUR-specific"      = 24,
  "Ancestry-specific" = 25,
  "Shared"            = 23,
  "None"              = 16
)

out_grid_dir <- file.path(work_dir, "locuszoom_3x4_grids")
dir.create(out_grid_dir, showWarnings = FALSE, recursive = TRUE)

for (loc_id in unique(pair_pips$locus_id)) {
  loc_info <- loci_dt[locus_id == loc_id]
  chr_num  <- loc_info$CHR[1]
  x_min    <- loc_info$START[1] / 1e6
  x_max    <- loc_info$END[1] / 1e6

  loc_kessler <- kessler_dt[CHR_clean == chr_num & FINAL_POS >= loc_info$START[1] & FINAL_POS <= loc_info$END[1]]
  target_genes <- unique(na.omit(loc_kessler$nearestGene))
  lead_mb      <- unique(loc_kessler$FINAL_POS / 1e6)

  row1_plots <- list()
  row2_plots <- list()
  row3_plots <- list()

  for (idx in seq_along(partner_pops)) {
    pop <- partner_pops[idx]
    an  <- pair_labels[idx]
    sub <- copy(pair_pips[locus_id == loc_id & analysis == an])

    if (nrow(sub) == 0) {
      row1_plots[[idx]] <- ggplot() + theme_void() + ggtitle(pop)
      row2_plots[[idx]] <- ggplot() + theme_void()
      row3_plots[[idx]] <- build_gene_track(genes_dt, chr_num, x_min, x_max, target_genes)
      next
    }

    sub[, POS_Mb := POS / 1e6]
    # Color Row 1 by partner-ancestry r2 with lead SNP, Row 2 by EUR r2 (or partner r2)
    sub[, r2_gwas_bin := factor(assign_r2_bin(r2_lead_partner), levels = bin_levels)]
    sub[, r2_pip_bin  := factor(assign_r2_bin(r2_lead_EUR),     levels = bin_levels)]
    sub[, sig_class   := classify_mesusie_signal(sub, pop, pip_thresh = 0.5)]

    # --- ROW 1: Marginal GWAS -log10(P) ---
    p_gwas <- ggplot(sub, aes(x = POS_Mb, y = neg_log10P)) +
      geom_hline(yintercept = -log10(5e-8), linetype = "dashed", color = "grey40", linewidth = 0.4) +
      geom_vline(xintercept = lead_mb, linetype = "dotted", color = "#B2182B", linewidth = 0.4) +
      geom_point(aes(color = r2_gwas_bin), size = 1.6, alpha = 0.85) +
      geom_point(data = sub[is_kessler_lead == TRUE], shape = 23, size = 3.0, fill = "#D7191C", color = "black") +
      scale_color_manual(values = lz_palette, drop = FALSE, name = expression(r^2)) +
      scale_x_continuous(limits = c(x_min, x_max), expand = c(0.01, 0.01)) +
      labs(
        title = sprintf("%s (EUR + %s)", pop, pop),
        x = NULL,
        y = if (idx == 1) expression(-log[10](italic(P))) else NULL
      ) +
      theme_bw(base_size = 10) +
      theme(
        plot.title = element_text(face = "bold", hjust = 0.5),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        panel.grid.minor = element_blank()
      )

    # --- ROW 2: MESuSiE PIPs with Ancestry-Specific / Shared Shapes ---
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
      scale_color_manual(values = lz_palette, drop = FALSE, name = expression(r^2)) +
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
        y = if (idx == 1) "MESuSiE PIP" else NULL
      ) +
      theme_bw(base_size = 10) +
      theme(
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        panel.grid.minor = element_blank()
      )

    # --- ROW 3: Gene Annotation Track ---
    p_gene <- build_gene_track(genes_dt, chr_num, x_min, x_max, highlight_genes = target_genes)
    if (idx > 1) p_gene <- p_gene + labs(y = NULL)

    row1_plots[[idx]] <- p_gwas
    row2_plots[[idx]] <- p_pip
    row3_plots[[idx]] <- p_gene
  }

  full_grid <- (wrap_plots(row1_plots, nrow = 1) /
                wrap_plots(row2_plots, nrow = 1) /
                wrap_plots(row3_plots, nrow = 1)) +
    plot_layout(heights = c(1.1, 1.1, 0.55), guides = "collect") +
    plot_annotation(
      title = paste0("Pairwise Multi-Ancestry Fine-Mapping: ", loc_id),
      subtitle = sprintf("Candidate locus gene(s) highlighted in orange: %s", paste(target_genes, collapse = ", "))
    ) &
    theme(legend.position = "bottom")

  png(file.path(out_grid_dir, sprintf("%s_pairwise_3x4_grid.png", loc_id)),
      width = 16, height = 8.5, units = "in", res = 300, type = "cairo")
  print(full_grid)
  dev.off()
}
