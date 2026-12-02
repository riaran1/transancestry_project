source("config/config.R")
source("03_mesusie_finemapping/R/utils_plot.R")

library(data.table)
library(ggplot2)
library(patchwork)
library(snpStats)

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

# Cache PLINK reference panels (1000G.<POP>.GRCh38.used) per analysis + ancestry
plink_cache <- list()
get_plink_obj <- function(an, pop) {
  key <- paste0(an, "::", pop)
  if (!is.null(plink_cache[[key]])) return(plink_cache[[key]])
  prefix <- file.path(work_dir, an, sprintf("1000G.%s.GRCh38.used", pop))
  if (!file.exists(paste0(prefix, ".bed"))) {
    warning("Missing PLINK bed file: ", prefix, ".bed")
    return(NULL)
  }
  pl <- read.plink(
    bed = paste0(prefix, ".bed"),
    bim = paste0(prefix, ".bim"),
    fam = paste0(prefix, ".fam")
  )
  bim_dt <- as.data.table(pl$map)
  setnames(bim_dt, c("CHR", "SNP", "cM", "POS", "A1", "A2"))
  bim_dt[, `:=`(
    CHR = as.integer(gsub("^chr", "", as.character(CHR), ignore.case = TRUE)),
    POS = as.integer(POS),
    idx = .I
  )]
  res <- list(genotypes = pl$genotypes, bim = bim_dt)
  plink_cache[[key]] <<- res
  res
}

# Compute exact r^2 between all target variants in window and anchor_snp / anchor_pos
compute_plink_r2 <- function(an, pop, chr_num, start_bp, end_bp, target_dt, anchor_snp, anchor_pos) {
  pl <- get_plink_obj(an, pop)
  if (is.null(pl)) return(rep(NA_real_, nrow(target_dt)))

  win_bim <- pl$bim[CHR == chr_num & POS >= start_bp & POS <= end_bp]
  if (nrow(win_bim) == 0) return(rep(NA_real_, nrow(target_dt)))

  anc_row <- win_bim[SNP == anchor_snp]
  if (nrow(anc_row) == 0) anc_row <- win_bim[POS == anchor_pos]
  if (nrow(anc_row) == 0) return(rep(NA_real_, nrow(target_dt)))
  anc_bim_idx <- anc_row$idx[1]

  geno_win <- as(pl$genotypes[, win_bim$idx, drop = FALSE], "numeric")
  geno_anc <- as.numeric(as(pl$genotypes[, anc_bim_idx, drop = FALSE], "numeric"))

  r_vals <- suppressWarnings(as.numeric(cor(geno_win, geno_anc, use = "pairwise.complete.obs"))^2)
  win_bim[, r2 := r_vals]
  win_bim[idx == anc_bim_idx, r2 := 1.0]

  # Map back to target_dt by SNP ID first, then by POS fallback
  snp_map <- setNames(win_bim$r2, win_bim$SNP)
  out_r2  <- as.numeric(snp_map[target_dt$SNP])

  na_i <- which(is.na(out_r2))
  if (length(na_i) > 0) {
    pos_map <- win_bim[!is.na(r2), .(r2 = max(r2)), by = POS]
    pos_vec <- setNames(pos_map$r2, as.character(pos_map$POS))
    out_r2[na_i] <- as.numeric(pos_vec[as.character(target_dt$POS[na_i])])
  }
  out_r2[target_dt$SNP == anchor_snp | target_dt$POS == anchor_pos] <- 1.0
  out_r2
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
  lead_mb      <- unique(loc_kessler$FINAL_POS / 1e6)

  eur_window_dt <- copy(eur_marginal_dt[CHR == chr_num & POS >= start_bp & POS <= end_bp])
  eur_window_dt[, POS_Mb := POS / 1e6]

  row1_plots <- list() # Row 1: EUR marginal GWAS (-log10 P) colored by EUR r^2 to top shared EUR_POP SNP
  row2_plots <- list() # Row 2: Partner marginal GWAS (-log10 P) colored by partner r^2 to top shared EUR_POP SNP
  row3_plots <- list() # Row 3: Pairwise MESuSiE PIPs + top-right sum box
  row4_plots <- list() # Row 4: GRCh38 Gene track

  for (idx in seq_along(partner_pops)) {
    pop <- partner_pops[idx]
    an  <- pair_labels[idx]
    sub <- copy(pair_pips[locus_id == loc_id & analysis == an])

    if (nrow(sub) == 0) {
      row1_plots[[idx]] <- ggplot() + theme_void() + ggtitle(sprintf("%s (EUR + %s)", pop, pop))
      row2_plots[[idx]] <- ggplot() + theme_void()
      row3_plots[[idx]] <- ggplot() + theme_void()
      row4_plots[[idx]] <- build_gene_track(genes_dt, chr_num, x_min, x_max, target_genes) +
        (if (idx > 1) labs(y = NULL) else NULL)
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

    # Compute partner-ancestry r^2 with top shared EUR_POP SNP (for Rows 2 & 3)
    sub[, r2_top := compute_plink_r2(an, pop, chr_num, start_bp, end_bp, sub, top_snp, top_pos)]
    sub[, `:=`(
      POS_Mb = POS / 1e6,
      r2_bin = factor(assign_r2_bin(r2_top), levels = bin_levels),
      is_top = (SNP == top_snp & POS == top_pos)
    )]

    # Compute EUR r^2 with top shared EUR_POP SNP across all EUR SNPs in the locus window (for Row 1)
    eur_col_dt <- copy(eur_window_dt)
    if (nrow(eur_col_dt) > 0) {
      eur_col_dt[, r2_eur_top := compute_plink_r2(an, "EUR", chr_num, start_bp, end_bp, eur_col_dt, top_snp, top_pos)]
      eur_col_dt[, `:=`(
        r2_bin = factor(assign_r2_bin(r2_eur_top), levels = bin_levels),
        is_top = (SNP == top_snp | POS == top_pos)
      )]
    }

    # Sum of PIPs in r^2 >= r2_sum_thresh with Top PIP_shared SNP
    in_ld   <- sub[!is.na(r2_top) & r2_top >= r2_sum_thresh]
    pip_sum <- sum(in_ld$PIP, na.rm = TRUE)
    n_ld    <- nrow(in_ld)
    sum_lbl <- sprintf("Sum PIP (r\u00b2 \u2265 %.1f): %.3f\n(n = %d SNPs)", r2_sum_thresh, pip_sum, n_ld)

    # --- ROW 1: EUR marginal GWAS (-log10 P) with all EUR SNPs ---
    if (nrow(eur_col_dt) == 0) {
      p_eur_gwas <- ggplot() + theme_void() + ggtitle(sprintf("%s (EUR + %s)", pop, pop))
    } else {
      p_eur_gwas <- ggplot(eur_col_dt, aes(x = POS_Mb, y = neg_log10P)) +
        geom_hline(yintercept = -log10(5e-8), linetype = "dashed", color = "grey40", linewidth = 0.4) +
        geom_vline(xintercept = lead_mb, linetype = "dotted", color = "#B2182B", linewidth = 0.45) +
        geom_point(data = eur_col_dt[is_top == FALSE], aes(color = r2_bin), shape = 16, size = 1.7, alpha = 0.85) +
        geom_point(data = eur_col_dt[is_top == TRUE], aes(fill = r2_bin), shape = 23, size = 3.2, color = "black", stroke = 0.6) +
        scale_color_manual(
          values = lz_palette, drop = FALSE, name = expression(r^2),
          guide = if (idx == 1) "legend" else "none"
        ) +
        scale_fill_manual(values = lz_palette, drop = FALSE, guide = "none") +
        scale_x_continuous(limits = c(x_min, x_max), expand = c(0.01, 0.01)) +
        labs(
          title = sprintf("%s (EUR + %s)", pop, pop),
          x = NULL,
          y = if (idx == 1) expression("EUR " -log[10](italic(P))) else NULL
        ) +
        theme_bw(base_size = 10) +
        theme(
          plot.title = element_text(face = "bold", hjust = 0.5),
          axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          panel.grid.minor = element_blank()
        )
    }

    # --- ROW 2: Partner marginal GWAS (-log10 P) with nominal P < 0.05 line ---
    p_partner_gwas <- ggplot(sub, aes(x = POS_Mb, y = neg_log10P)) +
      geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "#B2182B", linewidth = 0.45) +
      geom_hline(yintercept = -log10(5e-8), linetype = "dotted", color = "grey45", linewidth = 0.35) +
      geom_vline(xintercept = lead_mb, linetype = "dotted", color = "#B2182B", linewidth = 0.45) +
      geom_point(aes(color = r2_bin), shape = 16, size = 1.7, alpha = 0.85) +
      scale_color_manual(values = lz_palette, drop = FALSE, guide = "none") +
      scale_x_continuous(limits = c(x_min, x_max), expand = c(0.01, 0.01)) +
      labs(
        x = NULL,
        y = if (idx == 1) expression("Partner " -log[10](italic(P))) else NULL
      ) +
      theme_bw(base_size = 10) +
      theme(
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        panel.grid.minor = element_blank()
      )

    # --- ROW 3: MESuSiE PIPs anchored to Top shared EUR_POP SNP + PIP >= 0.5 line + sum box ---
    p_pip <- ggplot(sub, aes(x = POS_Mb, y = PIP)) +
      geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey40", linewidth = 0.4) +
      geom_vline(xintercept = lead_mb, linetype = "dotted", color = "#B2182B", linewidth = 0.45) +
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

    # --- ROW 4: GRCh38 Gene Track ---
    p_gene <- build_gene_track(genes_dt, chr_num, x_min, x_max, highlight_genes = target_genes)
    if (idx > 1) p_gene <- p_gene + labs(y = NULL)

    row1_plots[[idx]] <- p_eur_gwas
    row2_plots[[idx]] <- p_partner_gwas
    row3_plots[[idx]] <- p_pip
    row4_plots[[idx]] <- p_gene
  }

  full_grid <- (wrap_plots(row1_plots, nrow = 1) /
                wrap_plots(row2_plots, nrow = 1) /
                wrap_plots(row3_plots, nrow = 1) /
                wrap_plots(row4_plots, nrow = 1)) +
    plot_layout(heights = c(1.0, 1.0, 1.0, 0.95), guides = "collect") +
    plot_annotation(
      title = paste0("Multi-Ancestry Fine-Mapping (Anchored to Top Shared EUR_POP PIP): ", loc_id),
      subtitle = sprintf(
        "Vertical red dotted lines: Kessler lead SNP(s) | Horizontal dashed: EUR 5e-8 (Row 1), Partner P < 0.05 (Row 2), PIP >= 0.5 (Row 3) | Target gene(s) in orange: %s",
        paste(target_genes, collapse = ", ")
      )
    ) &
    theme(legend.position = "bottom", legend.box = "horizontal")

  png(file.path(out_grid_dir, sprintf("%s_top_shared_pip_r2_grid.png", loc_id)),
      width = 16.5, height = 11.5, units = "in", res = 300, type = "cairo")
  print(full_grid)
  dev.off()
}
