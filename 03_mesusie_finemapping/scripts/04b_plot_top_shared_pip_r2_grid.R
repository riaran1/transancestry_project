source("config/config.R")
source("03_mesusie_finemapping/R/utils_plot.R")

library(data.table)
library(ggplot2)
library(patchwork)

# Threshold defining "in r^2 with Top PIP_shared SNP" for the top-right PIP sum box
r2_sum_thresh <- 0.2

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
if (!file.exists(genes_file)) stop("Missing ", genes_file)
genes_dt <- fread(genes_file)

partner_pops <- c("AFR", "EAS", "SAS", "AMR")
pair_labels  <- paste0("pairwise_EUR_", partner_pops)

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

# Helper: extract r^2 vector against anchor_snp from harmonized_data.rds LD matrix
get_r2_to_anchor <- function(harm, pop, sub_dt, anchor_snp, anchor_pos) {
  ld_list <- harm$ld_matrices
  if (is.null(ld_list)) ld_list <- harm$ld
  R_mat <- if (!is.null(ld_list[[pop]])) ld_list[[pop]] else ld_list[["EUR"]]
  if (is.null(R_mat)) return(rep(NA_real_, nrow(sub_dt)))

  # Handle list-of-loci LD structures if present
  if (is.list(R_mat) && !is.matrix(R_mat)) {
    matched_mat <- NULL
    for (m in R_mat) {
      if (!is.null(rownames(m)) && anchor_snp %in% rownames(m)) {
        matched_mat <- m
        break
      }
    }
    R_mat <- matched_mat
  }
  if (is.null(R_mat) || is.null(rownames(R_mat))) return(rep(NA_real_, nrow(sub_dt)))

  rn <- rownames(R_mat)
  anchor_idx <- match(anchor_snp, rn)
  if (is.na(anchor_idx)) {
    # Fallback match by chr:pos prefix if rownames are chr:pos:ref:alt
    pos_pat <- paste0("(^|:|_)", anchor_pos, "(:|_|$)")
    anchor_idx <- grep(pos_pat, rn)[1]
  }
  if (is.na(anchor_idx)) return(rep(NA_real_, nrow(sub_dt)))

  r_vec <- as.numeric(R_mat[, anchor_idx])^2
  names(r_vec) <- rn

  out_r2 <- r_vec[sub_dt$SNP]
  # Fill any unmatched SNPs by position if rownames encode coordinates
  na_i <- which(is.na(out_r2))
  if (length(na_i) > 0) {
    rn_pos <- suppressWarnings(as.integer(sub("^[^:]+:([0-9]+).*", "\\1", rn)))
    if (any(!is.na(rn_pos))) {
      pos_map <- tapply(r_vec[!is.na(rn_pos)], rn_pos[!is.na(rn_pos)], max, na.rm = TRUE)
      out_r2[na_i] <- pos_map[as.character(sub_dt$POS[na_i])]
    }
  }
  out_r2[sub_dt$SNP == anchor_snp | sub_dt$POS == anchor_pos] <- 1.0
  as.numeric(out_r2)
}

# Load harmonized objects and marginal GWAS across all pairs
harm_cache    <- list()
marginal_list <- list()
eur_list      <- list()

for (i in seq_along(partner_pops)) {
  pop <- partner_pops[i]
  an  <- pair_labels[i]
  harm <- readRDS(file.path(work_dir, an, "harmonized_data.rds"))
  harm_cache[[an]] <- harm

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

joint_name <- grep("joint|5anc|all", unique(master_pips$analysis), value = TRUE, ignore.case = TRUE)[1]
joint_pips <- if (!is.na(joint_name)) master_pips[analysis == joint_name] else master_pips[0]
if (nrow(joint_pips) > 0) joint_pips[, `:=`(CHR = as.integer(CHR), POS = as.integer(POS))]

out_grid_dir <- file.path(work_dir, "locuszoom_top_shared_pip_r2_grids")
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
    chr_num  <- as.integer(loc_info$CHR[1])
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

  row1_plots <- list()
  row2_plots <- list()
  row3_plots <- list()

  # --- COLUMN 1: EUR ---
  sub_eur <- copy(joint_pips[locus_id == loc_id])
  if (nrow(sub_eur) == 0) {
    first_an <- pair_pips[locus_id == loc_id, analysis][1]
    sub_eur  <- copy(pair_pips[locus_id == loc_id & analysis == first_an])
  }

  if (nrow(sub_eur) == 0) {
    row1_plots[[1]] <- ggplot() + theme_void() + ggtitle("EUR")
    row2_plots[[1]] <- ggplot() + theme_void()
  } else {
    # Identify top shared (or top overall) PIP SNP in joint analysis
    shared_cols_eur <- grep("^EUR_|_EUR$", names(sub_eur), value = TRUE)
    if (length(shared_cols_eur) > 0) {
      sub_eur[, shared_score := do.call(pmax, c(.SD, na.rm = TRUE)), .SDcols = shared_cols_eur]
    } else {
      sub_eur[, shared_score := PIP]
    }
    setorder(sub_eur, -shared_score, -PIP)
    top_eur_snp <- sub_eur$SNP[1]
    top_eur_pos <- sub_eur$POS[1]

    # Compute EUR r^2 with top_eur_snp using the first available harmonized LD matrix
    first_an_eur <- intersect(pair_labels, unique(pair_pips[locus_id == loc_id, analysis]))[1]
    sub_eur[, r2_top := get_r2_to_anchor(harm_cache[[first_an_eur]], "EUR", sub_eur, top_eur_snp, top_eur_pos)]
    sub_eur[, `:=`(
      POS_Mb = POS / 1e6,
      r2_bin = factor(assign_r2_bin(r2_top), levels = bin_levels),
      is_top = (SNP == top_eur_snp & POS == top_eur_pos)
    )]

    # Sum of PIPs in r^2 >= r2_sum_thresh with top SNP
    in_ld_eur   <- sub_eur[!is.na(r2_top) & r2_top >= r2_sum_thresh]
    pip_sum_eur <- sum(in_ld_eur$PIP, na.rm = TRUE)
    n_ld_eur    <- nrow(in_ld_eur)
    sum_lbl_eur <- sprintf("Sum PIP (r\u00b2 \u2265 %.1f): %.3f\n(n = %d SNPs)", r2_sum_thresh, pip_sum_eur, n_ld_eur)

    # Row 1: EUR marginal GWAS -log10(P), all circles colored identically to Row 2
    eur_gwas_loc <- copy(eur_marginal_dt[CHR == chr_num & POS >= start_bp & POS <= end_bp])
    eur_gwas_loc <- merge(eur_gwas_loc, unique(sub_eur[, .(POS, r2_bin)], by = "POS"), by = "POS", all.x = TRUE)
    eur_gwas_loc[is.na(r2_bin), r2_bin := factor("No LD", levels = bin_levels)]
    eur_gwas_loc[, POS_Mb := POS / 1e6]

    row1_plots[[1]] <- ggplot(eur_gwas_loc, aes(x = POS_Mb, y = neg_log10P)) +
      geom_hline(yintercept = -log10(5e-8), linetype = "dashed", color = "grey40", linewidth = 0.4) +
      geom_point(aes(color = r2_bin), shape = 16, size = 1.7, alpha = 0.85) +
      scale_color_manual(values = lz_palette, drop = FALSE, name = expression(r^2)) +
      scale_x_continuous(limits = c(x_min, x_max), expand = c(0.01, 0.01)) +
      labs(title = "EUR", x = NULL, y = expression(-log[10](italic(P)))) +
      theme_bw(base_size = 10) +
      theme(
        plot.title = element_text(face = "bold", hjust = 0.5),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        panel.grid.minor = element_blank()
      )

    # Row 2: MESuSiE PIPs anchored to top shared SNP + top-right sum box
    row2_plots[[1]] <- ggplot(sub_eur, aes(x = POS_Mb, y = PIP)) +
      geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey40", linewidth = 0.4) +
      geom_point(data = sub_eur[is_top == FALSE], aes(color = r2_bin), shape = 16, size = 1.7, alpha = 0.85) +
      geom_point(data = sub_eur[is_top == TRUE], aes(fill = r2_bin), shape = 23, size = 3.4, color = "black", stroke = 0.7) +
      geom_text(data = sub_eur[is_top == TRUE], aes(label = SNP), vjust = -0.8, size = 2.6, fontface = "bold") +
      annotate(
        "label", x = Inf, y = Inf, label = sum_lbl_eur,
        hjust = 1.04, vjust = 1.12, size = 2.5, fill = "white", alpha = 0.88, label.size = 0.3
      ) +
      scale_color_manual(values = lz_palette, drop = FALSE, guide = "none") +
      scale_fill_manual(values = lz_palette, drop = FALSE, guide = "none") +
      scale_x_continuous(limits = c(x_min, x_max), expand = c(0.01, 0.01)) +
      scale_y_continuous(limits = c(0, 1.15), breaks = c(0, 0.25, 0.5, 0.75, 1.0)) +
      labs(x = NULL, y = "MESuSiE PIP") +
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
      row1_plots[[col_i]] <- ggplot() + theme_void() + ggtitle(sprintf("%s (EUR + %s)", pop, pop))
      row2_plots[[col_i]] <- ggplot() + theme_void()
      row3_plots[[col_i]] <- build_gene_track(genes_dt, chr_num, x_min, x_max, target_genes) + labs(y = NULL)
      next
    }

    # Identify top shared EUR_POP SNP
    shared_col <- intersect(c(paste0("EUR_", pop), paste0(pop, "_EUR")), names(sub))[1]
    if (!is.na(shared_col)) {
      sub[, shared_pip := as.numeric(get(shared_col))]
    } else {
      sub[, shared_pip := PIP]
    }
    setorder(sub, -shared_pip, -PIP)
    top_snp <- sub$SNP[1]
    top_pos <- sub$POS[1]

    # Compute partner-ancestry r^2 with top shared EUR_POP SNP
    sub[, r2_top := get_r2_to_anchor(harm_cache[[an]], pop, sub, top_snp, top_pos)]
    sub[, `:=`(
      POS_Mb = POS / 1e6,
      r2_bin = factor(assign_r2_bin(r2_top), levels = bin_levels),
      is_top = (SNP == top_snp & POS == top_pos)
    )]

    # Sum of PIPs in r^2 >= r2_sum_thresh with Top PIP_shared SNP
    in_ld   <- sub[!is.na(r2_top) & r2_top >= r2_sum_thresh]
    pip_sum <- sum(in_ld$PIP, na.rm = TRUE)
    n_ld    <- nrow(in_ld)
    sum_lbl <- sprintf("Sum PIP (r\u00b2 \u2265 %.1f): %.3f\n(n = %d SNPs)", r2_sum_thresh, pip_sum, n_ld)

    # Row 1: Partner marginal GWAS -log10(P), nominal P < 0.05 dashed line, all circles colored identically to Row 2
    p_gwas <- ggplot(sub, aes(x = POS_Mb, y = neg_log10P)) +
      geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "#B2182B", linewidth = 0.45) +
      geom_hline(yintercept = -log10(5e-8), linetype = "dotted", color = "grey45", linewidth = 0.35) +
      geom_point(aes(color = r2_bin), shape = 16, size = 1.7, alpha = 0.85) +
      scale_color_manual(values = lz_palette, drop = FALSE, guide = "none") +
      scale_x_continuous(limits = c(x_min, x_max), expand = c(0.01, 0.01)) +
      labs(title = sprintf("%s (EUR + %s)", pop, pop), x = NULL, y = NULL) +
      theme_bw(base_size = 10) +
      theme(
        plot.title = element_text(face = "bold", hjust = 0.5),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        panel.grid.minor = element_blank()
      )

    # Row 2: MESuSiE PIPs anchored to Top shared EUR_POP SNP + PIP >= 0.5 line + top-right sum box
    p_pip <- ggplot(sub, aes(x = POS_Mb, y = PIP)) +
      geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey40", linewidth = 0.4) +
      geom_point(data = sub[is_top == FALSE], aes(color = r2_bin), shape = 16, size = 1.7, alpha = 0.85) +
      geom_point(data = sub[is_top == TRUE], aes(fill = r2_bin), shape = 23, size = 3.4, color = "black", stroke = 0.7) +
      geom_text(data = sub[is_top == TRUE], aes(label = SNP), vjust = -0.8, size = 2.6, fontface = "bold") +
      annotate(
        "label", x = Inf, y = Inf, label = sum_lbl,
        hjust = 1.04, vjust = 1.12, size = 2.5, fill = "white", alpha = 0.88, label.size = 0.3
      ) +
      scale_color_manual(values = lz_palette, drop = FALSE, guide = "none") +
      scale_fill_manual(values = lz_palette, drop = FALSE, guide = "none") +
      scale_x_continuous(limits = c(x_min, x_max), expand = c(0.01, 0.01)) +
      scale_y_continuous(limits = c(0, 1.15), breaks = c(0, 0.25, 0.5, 0.75, 1.0)) +
      labs(x = NULL, y = NULL) +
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
      title = paste0("Multi-Ancestry Fine-Mapping (Anchored to Top Shared EUR_POP PIP): ", loc_id),
      subtitle = sprintf(
        "Dashed lines: non-EUR P < 0.05 (Row 1), PIP >= 0.5 (Row 2) | Candidate gene(s) in orange: %s",
        paste(target_genes, collapse = ", ")
      )
    ) &
    theme(legend.position = "bottom", legend.box = "horizontal")

  png(file.path(out_grid_dir, sprintf("%s_top_shared_pip_r2_grid.png", loc_id)),
      width = 19, height = 9.5, units = "in", res = 300, type = "cairo")
  print(full_grid)
  dev.off()
}
