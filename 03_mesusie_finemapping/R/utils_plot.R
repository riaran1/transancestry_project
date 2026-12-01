library(data.table)
library(ggplot2)

lz_palette <- c(
  "0.8 - 1.0" = "#D7191C",
  "0.6 - 0.8" = "#FDAE61",
  "0.4 - 0.6" = "#66BD63",
  "0.2 - 0.4" = "#74ADD1",
  "0.0 - 0.2" = "#313695",
  "No LD"     = "grey75"
)
bin_levels <- c("0.8 - 1.0", "0.6 - 0.8", "0.4 - 0.6", "0.2 - 0.4", "0.0 - 0.2", "No LD")

assign_r2_bin <- function(r2) {
  fcase(
    is.na(r2), "No LD",
    r2 >= 0.8, "0.8 - 1.0",
    r2 >= 0.6, "0.6 - 0.8",
    r2 >= 0.4, "0.4 - 0.6",
    r2 >= 0.2, "0.2 - 0.4",
    default    = "0.0 - 0.2"
  )
}

# Classify MESuSiE pip_config columns into Gao et al. Fig. 6 signal categories
classify_mesusie_signal <- function(dt, partner_pop, pip_thresh = 0.5) {
  eur_col    <- "EUR"
  pop_col    <- partner_pop
  shared_col <- intersect(c(paste0("EUR_", partner_pop), paste0(partner_pop, "_EUR")), names(dt))[1]

  p_eur    <- if (eur_col %in% names(dt)) dt[[eur_col]] else rep(0, nrow(dt))
  p_pop    <- if (pop_col %in% names(dt)) dt[[pop_col]] else rep(0, nrow(dt))
  p_shared <- if (!is.na(shared_col)) dt[[shared_col]] else rep(0, nrow(dt))

  sig_type <- fcase(
    dt$PIP <= pip_thresh, "None",
    p_shared >= p_eur & p_shared >= p_pop, "Shared",
    p_eur > p_pop & p_eur > p_shared, "EUR-specific",
    default = "Ancestry-specific"
  )
  factor(sig_type, levels = c("EUR-specific", "Ancestry-specific", "Shared", "None"))
}

# Build Row 3: GRCh38 gene annotation track with target gene highlighted in orange
build_gene_track <- function(genes_dt, chr_num, start_mb, end_mb, highlight_genes = character()) {
  sub_g <- genes_dt[CHR == chr_num & end_mb >= start_mb & start_mb <= end_mb]
  sub_g <- copy(sub_g)

  if (nrow(sub_g) == 0) {
    return(
      ggplot() +
        xlim(start_mb, end_mb) +
        labs(x = sprintf("Chromosome %d Position (Mb, GRCh38)", chr_num), y = "Genes") +
        theme_bw(base_size = 10) +
        theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.grid = element_blank())
    )
  }

  # Simple greedy lane packing so overlapping gene labels do not collide
  setorder(sub_g, start_mb, end_mb)
  lane_ends <- numeric(0)
  lanes <- integer(nrow(sub_g))
  for (i in seq_len(nrow(sub_g))) {
    placed <- FALSE
    for (l in seq_along(lane_ends)) {
      if (sub_g$start_mb[i] > lane_ends[l] + (end_mb - start_mb) * 0.04) {
        lanes[i] <- l
        lane_ends[l] <- sub_g$end_mb[i]
        placed <- TRUE
        break
      }
    }
    if (!placed) {
      lane_ends <- c(lane_ends, sub_g$end_mb[i])
      lanes[i] <- length(lane_ends)
    }
  }
  sub_g[, lane := lanes]
  sub_g[, is_target := toupper(gene_name) %in% toupper(highlight_genes)]
  sub_g[, mid_mb := (pmax(start_mb, start_mb) + pmin(end_mb, end_mb)) / 2]

  ggplot(sub_g) +
    geom_segment(
      aes(x = pmax(start_mb, start_mb), xend = pmin(end_mb, end_mb), y = lane, yend = lane, color = is_target),
      linewidth = 2.2
    ) +
    geom_text(
      aes(x = mid_mb, y = lane + 0.35, label = gene_name, color = is_target, fontface = ifelse(is_target, "bold", "italic")),
      size = 2.6, check_overlap = TRUE
    ) +
    scale_color_manual(values = c("FALSE" = "#2B5C8F", "TRUE" = "#E66101"), guide = "none") +
    scale_x_continuous(limits = c(start_mb, end_mb), expand = c(0.01, 0.01)) +
    scale_y_continuous(limits = c(0.5, max(sub_g$lane) + 0.9)) +
    labs(x = sprintf("Chr %d (Mb)", chr_num), y = "Genes") +
    theme_bw(base_size = 10) +
    theme(
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      panel.grid = element_blank()
    )
}
