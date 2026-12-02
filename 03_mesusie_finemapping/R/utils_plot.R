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

build_gene_track <- function(genes_dt, chr_num, win_start_mb, win_end_mb, highlight_genes = character()) {
  g_dt <- copy(genes_dt)

  # Normalize chromosome, start, end, and gene name columns regardless of schema
  chr_c   <- names(g_dt)[grep("^(chr|chromosome|seqnames)$", names(g_dt), ignore.case = TRUE)][1]
  start_c <- names(g_dt)[grep("^(start_mb|start|txStart|chromStart)$", names(g_dt), ignore.case = TRUE)][1]
  end_c   <- names(g_dt)[grep("^(end_mb|end|txEnd|chromEnd)$", names(g_dt), ignore.case = TRUE)][1]
  name_c  <- names(g_dt)[grep("^(gene_name|symbol|gene|name|hgnc_symbol)$", names(g_dt), ignore.case = TRUE)][1]

  g_dt[, `:=`(
    CHR_int = as.integer(gsub("^chr", "", as.character(get(chr_c)), ignore.case = TRUE)),
    g_start = as.numeric(get(start_c)),
    g_end   = as.numeric(get(end_c)),
    g_label = as.character(get(name_c))
  )]

  # Auto-convert base pairs to Mb if coordinates exceed 1000
  if (max(g_dt$g_end, na.rm = TRUE) > 1000) {
    g_dt[, `:=`(g_start = g_start / 1e6, g_end = g_end / 1e6)]
  }

  sub_g <- g_dt[!is.na(CHR_int) & CHR_int == as.integer(chr_num) & g_end >= win_start_mb & g_start <= win_end_mb]

  if (nrow(sub_g) == 0) {
    return(
      ggplot() +
        xlim(win_start_mb, win_end_mb) +
        labs(x = sprintf("Chr %d (Mb)", chr_num), y = "Genes") +
        theme_bw(base_size = 10) +
        theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.grid = element_blank())
    )
  }

  setorder(sub_g, g_start, g_end)
  lane_ends <- numeric(0)
  lanes <- integer(nrow(sub_g))
  for (i in seq_len(nrow(sub_g))) {
    placed <- FALSE
    for (l in seq_along(lane_ends)) {
      if (sub_g$g_start[i] > lane_ends[l] + (win_end_mb - win_start_mb) * 0.06) {
        lanes[i] <- l
        lane_ends[l] <- sub_g$g_end[i]
        placed <- TRUE
        break
      }
    }
    if (!placed) {
      lane_ends <- c(lane_ends, sub_g$g_end[i])
      lanes[i] <- length(lane_ends)
    }
  }
  sub_g[, lane := lanes]
  sub_g[, is_target := toupper(g_label) %in% toupper(highlight_genes)]
  sub_g[, seg_start := pmax(g_start, win_start_mb)]
  sub_g[, seg_end   := pmin(g_end, win_end_mb)]
  sub_g[, mid_mb    := (seg_start + seg_end) / 2]

  ggplot(sub_g) +
    geom_segment(
      aes(x = seg_start, xend = seg_end, y = lane, yend = lane, color = is_target),
      linewidth = 2.2
    ) +
    geom_text(
      aes(x = mid_mb, y = lane + 0.48, label = g_label, color = is_target, fontface = ifelse(is_target, "bold", "italic")),
      size = 2.6, check_overlap = TRUE
    ) +
    scale_color_manual(values = c("FALSE" = "#2B5C8F", "TRUE" = "#E66101"), guide = "none") +
    scale_x_continuous(limits = c(win_start_mb, win_end_mb), expand = c(0.01, 0.01)) +
    scale_y_continuous(limits = c(0.4, max(sub_g$lane) + 1.1)) +
    labs(x = sprintf("Chr %d (Mb)", chr_num), y = "Genes") +
    theme_bw(base_size = 10) +
    theme(
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      panel.grid = element_blank()
    )
}
