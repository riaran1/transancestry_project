source("config/config.R")

library(data.table)
library(ggplot2)
library(patchwork)
library(scales)

qc_dir <- file.path(work_dir, "canonical_qc")
out_dir <- file.path(work_dir, "summary_plots", "qc_plots")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

attr_dt <- fread(file.path(qc_dir, "qc_attrition_summary.tsv"))
pop_order <- c("EUR", "AMR", "SAS", "AFR", "EAS")
attr_dt[, Population := factor(Population, levels = rev(pop_order))]

# Reshape attrition steps for stacked bar chart
long_attr <- melt(
  attr_dt,
  id.vars = c("Population", "Initial_SNPs", "Clean_SNPs_Retained", "Retention_Pct", "N_eff"),
  measure.vars = c(
    "Clean_SNPs_Retained",
    "Removed_Indel_Palin_Dup",
    "Removed_MAF_lt_0.001",
    "Removed_INFO_lt_0.3",
    "Removed_Basic_Validity"
  ),
  variable.name = "Category",
  value.name = "SNP_Count"
)
long_attr[is.na(SNP_Count), SNP_Count := 0]

cat_labels <- c(
  "Clean_SNPs_Retained"     = "Retained Clean Biallelic SNPs",
  "Removed_Indel_Palin_Dup" = "Removed: Indel / Palindromic / Dup",
  "Removed_MAF_lt_0.001"    = "Removed: MAF < 0.001 (or missing EAF)",
  "Removed_INFO_lt_0.3"     = "Removed: INFO < 0.3",
  "Removed_Basic_Validity"  = "Removed: Basic Validity"
)
long_attr[, Category := factor(cat_labels[as.character(Category)], levels = rev(unname(cat_labels)))]

cat_colors <- c(
  "Retained Clean Biallelic SNPs"      = "#2166AC",
  "Removed: Indel / Palindromic / Dup" = "#F4A582",
  "Removed: MAF < 0.001 (or missing EAF)" = "#D6604D",
  "Removed: INFO < 0.3"                = "#B2182B",
  "Removed: Basic Validity"            = "#67001F"
)

p_attr <- ggplot(long_attr, aes(x = Population, y = SNP_Count / 1e6, fill = Category)) +
  geom_col(width = 0.68, color = "white", linewidth = 0.25) +
  geom_text(
    data = attr_dt,
    aes(
      x = Population,
      y = Initial_SNPs / 1e6,
      label = sprintf("Retained: %.2fM (%.1f%%)", Clean_SNPs_Retained / 1e6, Retention_Pct)
    ),
    inherit.aes = FALSE,
    hjust = -0.05, size = 3.1, fontface = "bold", color = "grey15"
  ) +
  coord_flip(clip = "off") +
  scale_fill_manual(values = cat_colors, name = NULL) +
  scale_y_continuous(limits = c(0, 72), breaks = seq(0, 60, 15), expand = c(0, 0)) +
  labs(
    title = "A. Canonical GWAS QC Variant Attrition Across Ancestries",
    x = NULL,
    y = "Number of Variants (Millions)"
  ) +
  theme_bw(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    plot.margin = margin(10, 45, 10, 10)
  )

# Panel B: Effective Sample Size (N_eff) vs Retained Variants
attr_dt[, Pop_f := factor(Population, levels = pop_order)]
p_neff <- ggplot(attr_dt, aes(x = Pop_f, y = N_eff, fill = Pop_f)) +
  geom_col(width = 0.6, show.legend = FALSE) +
  geom_text(aes(label = comma(N_eff)), vjust = -0.4, size = 3.2, fontface = "bold") +
  scale_fill_brewer(palette = "Set2") +
  scale_y_log10(limits = c(100, 250000), labels = comma, oob = scales::squish) +
  labs(
    title = "B. Effective Sample Size (N_eff, log10 scale)",
    x = NULL,
    y = expression(N[eff])
  ) +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(face = "bold"), panel.grid.minor = element_blank())

# Sample post-QC distributions (MAF, INFO, lambda_GC) from each .canonical_qc.tsv.gz
set.seed(42)
qc_metrics_list <- list()
dist_sample_list <- list()

for (pop in pop_order) {
  f_qc <- file.path(qc_dir, sprintf("%s.canonical_qc.tsv.gz", pop))
  if (!file.exists(f_qc)) next
  cat("Reading post-QC summary stats for:", pop, "\n")
  dt <- fread(f_qc, select = c("EAF", "INFO", "P", "Z"))
  dt[, MAF := pmin(EAF, 1 - EAF)]

  chisq_vals <- if ("Z" %in% names(dt) && any(!is.na(dt$Z))) {
    as.numeric(dt$Z)^2
  } else {
    qchisq(pmax(as.numeric(dt$P), 1e-300), df = 1, lower.tail = FALSE)
  }
  lambda_gc <- median(chisq_vals, na.rm = TRUE) / qchisq(0.5, df = 1)

  qc_metrics_list[[pop]] <- data.table(
    Population  = pop,
    Clean_SNPs  = nrow(dt),
    Lambda_GC   = lambda_gc,
    Median_MAF  = median(dt$MAF, na.rm = TRUE),
    Median_INFO = median(dt$INFO, na.rm = TRUE)
  )

  sub_idx <- sample.int(nrow(dt), min(150000L, nrow(dt)))
  dist_sample_list[[pop]] <- data.table(
    Population = pop,
    MAF        = dt$MAF[sub_idx],
    INFO       = dt$INFO[sub_idx]
  )
  rm(dt, chisq_vals); gc(verbose = FALSE)
}

qc_metrics_dt <- rbindlist(qc_metrics_list)
fwrite(qc_metrics_dt, file.path(out_dir, "post_qc_lambda_gc_summary.tsv"), sep = "\t")
dist_dt <- rbindlist(dist_sample_list)
dist_dt[, Population := factor(Population, levels = pop_order)]
qc_metrics_dt[, Population := factor(Population, levels = pop_order)]

p_lambda <- ggplot(qc_metrics_dt, aes(x = Population, y = Lambda_GC, fill = Population)) +
  geom_hline(yintercept = 1.0, linetype = "dashed", color = "grey40") +
  geom_col(width = 0.6, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.3f", Lambda_GC)), vjust = -0.4, size = 3.2, fontface = "bold") +
  scale_fill_brewer(palette = "Set2") +
  scale_y_continuous(limits = c(0, max(1.25, max(qc_metrics_dt$Lambda_GC) * 1.12))) +
  labs(
    title = expression(bold("C. Post-QC Genomic Control (" * lambda[GC] * ")")),
    x = NULL,
    y = expression(lambda[GC])
  ) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank())

p_maf <- ggplot(dist_dt, aes(x = Population, y = MAF, fill = Population)) +
  geom_violin(trim = TRUE, alpha = 0.8, show.legend = FALSE) +
  geom_boxplot(width = 0.14, outlier.shape = NA, fill = "white", alpha = 0.85) +
  geom_hline(yintercept = 0.001, linetype = "dashed", color = "#B2182B", linewidth = 0.7) +
  annotate(
    "text",
    x = 0.55, y = 0.001,
    label = "QC filter: MAF >= 0.001",
    color = "#B2182B", hjust = 0, vjust = 1.4,
    size = 3.0, fontface = "bold"
  ) +
  scale_fill_brewer(palette = "Set2") +
  scale_y_log10(
    limits = c(0.0005, 0.55),
    labels = c("0.001", "0.01", "0.05", "0.2", "0.5"),
    breaks = c(0.001, 0.01, 0.05, 0.2, 0.5)
  ) +
  labs(
    title = "D. Post-QC Minor Allele Frequency (MAF)",
    x = NULL,
    y = "MAF (log10 scale)"
  ) +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(face = "bold"), panel.grid.minor = element_blank())

qc_fig <- p_attr / (p_neff | p_lambda | p_maf) +
  plot_layout(heights = c(1.15, 1.0)) +
  plot_annotation(
    title = "Stage 1 Canonical GWAS Quality Control Summary Across Five Ancestries",
    subtitle = "Filters: biallelic autosomal SNPs, INFO >= 0.3, MAF >= 0.001, non-palindromic, deduplicated"
  )

png(file.path(out_dir, "01_canonical_qc_overview_dashboard.png"),
    width = 14.5, height = 9.5, units = "in", res = 300, type = "cairo")
print(qc_fig)
dev.off()
cat("Saved QC overview plot to:", file.path(out_dir, "01_canonical_qc_overview_dashboard.png"), "\n")
