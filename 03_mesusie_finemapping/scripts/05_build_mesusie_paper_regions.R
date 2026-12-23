source("config/config.R")

library(data.table)
library(ggplot2)

qc_dir  <- file.path(work_dir, "canonical_qc")
out_dir <- file.path(work_dir, "joint_5way_mesusie_paper")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Thresholds (edit here if you want a different lenient cutoff)
p_eur_thresh     <- 5e-8   # Genome-wide threshold for EUR
p_non_eur_thresh <- 5e-6   # Relaxed threshold for AFR, AMR, EAS, SAS
flank_bp         <- 500000L
mhc_chr          <- 6L
mhc_start        <- 25000000L
mhc_end          <- 34000000L

sig_list <- list()

for (pop in pops) {
  fpath  <- file.path(qc_dir, sprintf("%s.canonical_qc.tsv.gz", pop))
  thresh <- if (pop == "EUR") p_eur_thresh else p_non_eur_thresh
  message(sprintf("Scanning %s (%s) at P <= %.1e ...", pop, basename(fpath), thresh))

  dt <- fread(fpath, select = c("CHR", "POS", "SNP", "P"))
  dt <- dt[!(CHR == mhc_chr & POS >= mhc_start & POS <= mhc_end)]
  dt_sig <- dt[!is.na(P) & P <= thresh]
  dt_sig[, `:=`(pop = pop, thresh_used = thresh)]
  message(sprintf("  -> %d significant SNPs (MHC excluded)", nrow(dt_sig)))
  sig_list[[pop]] <- dt_sig
  rm(dt); gc(verbose = FALSE)
}

sig_all <- rbindlist(sig_list, use.names = TRUE)
sig_all[, `:=`(w_start = pmax(1L, POS - flank_bp), w_end = POS + flank_bp)]
setorder(sig_all, CHR, w_start, w_end)

# Merge overlapping +/-500 kb windows per chromosome
merged_list <- list()
for (ch in sort(unique(sig_all$CHR))) {
  sub <- sig_all[CHR == ch]
  cur_s <- sub$w_start[1]
  cur_e <- sub$w_end[1]
  cur_pops <- sub$pop[1]
  cur_minp <- sub$P[1]
  cur_lead <- sub$SNP[1]
  cur_n_sig <- 1L

  rows <- list()
  if (nrow(sub) > 1L) {
    for (i in 2:nrow(sub)) {
      if (sub$w_start[i] <= cur_e) {
        cur_e <- max(cur_e, sub$w_end[i])
        cur_pops <- c(cur_pops, sub$pop[i])
        cur_n_sig <- cur_n_sig + 1L
        if (sub$P[i] < cur_minp) {
          cur_minp <- sub$P[i]
          cur_lead <- sub$SNP[i]
        }
      } else {
        rows[[length(rows) + 1L]] <- data.table(
          CHR = ch, w_start = cur_s, w_end = cur_e,
          length_bp = cur_e - cur_s,
          lead_snp = cur_lead, min_P = cur_minp,
          n_sig_snps = cur_n_sig,
          triggering_pops = paste(sort(unique(cur_pops)), collapse = ",")
        )
        cur_s <- sub$w_start[i]; cur_e <- sub$w_end[i]
        cur_pops <- sub$pop[i]; cur_minp <- sub$P[i]
        cur_lead <- sub$SNP[i]; cur_n_sig <- 1L
      }
    }
  }
  rows[[length(rows) + 1L]] <- data.table(
    CHR = ch, w_start = cur_s, w_end = cur_e,
    length_bp = cur_e - cur_s,
    lead_snp = cur_lead, min_P = cur_minp,
    n_sig_snps = cur_n_sig,
    triggering_pops = paste(sort(unique(cur_pops)), collapse = ",")
  )
  merged_list[[as.character(ch)]] <- rbindlist(rows)
}

loci_paper <- rbindlist(merged_list)
loci_paper[, `:=`(
  locus_id  = sprintf("chr%d_%d_%d", CHR, w_start, w_end),
  length_mb = length_bp / 1e6,
  length_kb = length_bp / 1e3
)]
setcolorder(loci_paper, c("locus_id", "CHR", "w_start", "w_end", "length_kb", "length_mb",
                          "lead_snp", "min_P", "n_sig_snps", "triggering_pops"))

# Save summary table + RDS
fwrite(loci_paper, file.path(out_dir, "mesusie_paper_regions_summary.tsv"), sep = "\t")
saveRDS(loci_paper, file.path(cache_dir, "loci_dt_mesusie_paper.rds"))

# Print concise summary table to console
summary_stats <- data.table(
  Metric = c("Total merged regions", "Min length (kb)", "Median length (Mb)", "Mean length (Mb)", "Max length (Mb)"),
  Value  = c(
    nrow(loci_paper),
    round(min(loci_paper$length_kb), 1),
    round(median(loci_paper$length_mb), 3),
    round(mean(loci_paper$length_mb), 3),
    round(max(loci_paper$length_mb), 3)
  )
)
cat("\n=== MESuSiE-Paper Merged Region Summary (MHC chr6:25-34 Mb excluded) ===\n")
print(summary_stats)
cat("\n=== Breakdown by Triggering Ancestries ===\n")
print(loci_paper[, .N, by = triggering_pops][order(-N)])

# Histogram of merged region lengths
p_hist <- ggplot(loci_paper, aes(x = length_mb)) +
  geom_histogram(bins = 30, fill = "#2166AC", color = "white", alpha = 0.88) +
  geom_vline(xintercept = mean(loci_paper$length_mb), linetype = "dashed", color = "#B2182B", linewidth = 0.8) +
  geom_vline(xintercept = median(loci_paper$length_mb), linetype = "dotted", color = "#1B7837", linewidth = 0.8) +
  annotate("text", x = mean(loci_paper$length_mb), y = Inf,
           label = sprintf("Mean: %.2f Mb", mean(loci_paper$length_mb)),
           vjust = 1.6, hjust = -0.1, color = "#B2182B", fontface = "bold", size = 3.3) +
  annotate("text", x = median(loci_paper$length_mb), y = Inf,
           label = sprintf("Median: %.2f Mb", median(loci_paper$length_mb)),
           vjust = 3.2, hjust = -0.1, color = "#1B7837", fontface = "bold", size = 3.3) +
  labs(
    title = sprintf("Merged 5-Ancestry MESuSiE Genomic Regions (n = %d)", nrow(loci_paper)),
    subtitle = sprintf("EUR P <= %.0e | non-EUR P <= %.0e | ±500 kb merged | MHC (chr6:25–34 Mb) excluded",
                       p_eur_thresh, p_non_eur_thresh),
    x = "Region Length (Mb)",
    y = "Number of Regions"
  ) +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(face = "bold"), panel.grid.minor = element_blank())

hist_path <- file.path(out_dir, "mesusie_paper_region_lengths_hist.png")
ggsave(hist_path, p_hist, width = 8.5, height = 5.2, dpi = 300)
cat("\nSaved summary table to:", file.path(out_dir, "mesusie_paper_regions_summary.tsv"), "\n")
cat("Saved histogram to:    ", hist_path, "\n")
