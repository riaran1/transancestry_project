source("config/config.R")
source("03_mesusie_finemapping/R/utils_qc.R")

library(data.table)
library(ggplot2)

# 1. Load Kessler lead SNPs directly from kessler_csv (defined in config.R)
kessler_raw <- fread(kessler_csv)
# Standardize coordinate & chromosome columns to match your pipeline
if (!"CHR_clean" %in% names(kessler_raw)) {
  kessler_raw[, CHR_clean := as.integer(gsub("^chr", "", as.character(CHR), ignore.case = TRUE))]
}
if (!"FINAL_POS" %in% names(kessler_raw)) {
  pos_col <- intersect(c("POS_hg38", "BP_hg38", "POS", "BP"), names(kessler_raw))[1]
  kessler_raw[, FINAL_POS := as.integer(get(pos_col))]
}

lead_targets <- unique(kessler_raw[, .(
  locus       = if ("locus" %in% names(kessler_raw)) locus else seq_len(.N),
  CHR         = CHR_clean,
  POS         = FINAL_POS,
  CHR_POS     = paste0(CHR_clean, "_", FINAL_POS),
  rsid        = if ("Name" %in% names(kessler_raw)) Name else SNP,
  nearestGene = if ("nearestGene" %in% names(kessler_raw)) nearestGene else ""
)], by = "CHR_POS")
lead_targets[, label := paste0("L", locus, " ", nearestGene, " (", rsid, ")")]

# 2. Load QC'd GWAS summary stats (from cache if available, else format from gwas_dir)
qc_cache <- file.path(cache_dir, "gwas_qc_list.rds")
if (file.exists(qc_cache)) {
  gwas_qc_list <- readRDS(qc_cache)
} else {
  message("gwas_qc_list.rds not in cache yet — loading and QC-formatting GWAS files for lead SNPs...")
  gwas_qc_list <- list()
  for (pop in pops) {
    raw_dt <- fread(file.path(gwas_dir, gwas_meta[[pop]]$file))
    qc_dt  <- as.data.table(format_for_gwas_qc(raw_dt, pop))
    gwas_qc_list[[pop]] <- qc_dt[CHR_POS %in% lead_targets$CHR_POS]
  }
}

# 3. Anchor on EUR alleles: EUR_REF = non-effect allele, EUR_ALT = effect allele (EAF_EUR)
eur_dt <- as.data.table(gwas_qc_list[["EUR"]])[CHR_POS %in% lead_targets$CHR_POS, .(
  CHR_POS,
  SNP_EUR = V2,
  EUR_REF = toupper(REF),
  EUR_ALT = toupper(ALT),
  EAF_EUR = as.numeric(EAF)
)]
eur_dt <- unique(eur_dt, by = "CHR_POS")

audit_dt <- merge(lead_targets, eur_dt, by = "CHR_POS", all.x = TRUE)

# 4. Harmonize each non-EUR ancestry to EUR_ALT and record flip status + original alleles
for (pop in pops[pops != "EUR"]) {
  p_dt <- as.data.table(gwas_qc_list[[pop]])[CHR_POS %in% lead_targets$CHR_POS, .(
    CHR_POS,
    orig_REF = toupper(REF),
    orig_ALT = toupper(ALT),
    orig_EAF = as.numeric(EAF)
  )]
  p_dt <- unique(p_dt, by = "CHR_POS")

  m <- merge(audit_dt[, .(CHR_POS, EUR_REF, EUR_ALT)], p_dt, by = "CHR_POS", all.x = TRUE)

  # Determine exact alignment vs allele flip relative to EUR_REF / EUR_ALT
  same_dir <- !is.na(m$orig_ALT) & (m$orig_REF == m$EUR_REF) & (m$orig_ALT == m$EUR_ALT)
  flip_dir <- !is.na(m$orig_ALT) & (m$orig_REF == m$EUR_ALT) & (m$orig_ALT == m$EUR_REF)

  m[, flipped := fcase(
    same_dir, FALSE,
    flip_dir, TRUE,
    default = NA
  )]

  m[, harm_EAF := fcase(
    same_dir, orig_EAF,
    flip_dir, 1 - orig_EAF,
    default = NA_real_
  )]

  setnames(m,
           c("orig_REF", "orig_ALT", "flipped", "harm_EAF"),
           paste0(pop, c("_orig_REF", "_orig_ALT", "_flipped", "_EAF")))

  audit_dt <- merge(
    audit_dt,
    m[, c("CHR_POS", paste0(pop, c("_orig_REF", "_orig_ALT", "_flipped", "_EAF"))), with = FALSE],
    by = "CHR_POS",
    all.x = TRUE
  )
}

# 5. Annotate mutation class (EUR_REF > EUR_ALT) and save full allele-flip audit table
audit_dt[, Mutation := ifelse(is.na(EUR_REF), NA_character_, paste0(EUR_REF, ">", EUR_ALT))]
audit_dt[, Mut_Class := fcase(
  is.na(EUR_REF), "Missing in EUR",
  nchar(EUR_REF) != 1 | nchar(EUR_ALT) != 1, "Indel",
  Mutation %in% c("A>G", "G>A", "C>T", "T>C"), "Transition (Ti)",
  default = "Transversion (Tv)"
)]
setorder(audit_dt, CHR, POS)

audit_out_file <- file.path(work_dir, "kessler_lead_snps_harmonization_and_EAFs_500kb.tsv")
fwrite(audit_dt, audit_out_file, sep = "\t")
message("Saved allele harmonization & EAF audit table to: ", audit_out_file)

# Print quick flip summary to console
for (pop in pops[pops != "EUR"]) {
  flips <- sum(audit_dt[[paste0(pop, "_flipped")]] == TRUE, na.rm = TRUE)
  same  <- sum(audit_dt[[paste0(pop, "_flipped")]] == FALSE, na.rm = TRUE)
  miss  <- sum(is.na(audit_dt[[paste0(pop, "_flipped")]]))
  message(sprintf("[%s] Aligned: %d | Flipped (1 - EAF): %d | Missing/Unmatched: %d", pop, same, flips, miss))
}

# 6. Build EAF Heatmap (Harmonized to EUR Effect Allele)
eaf_cols <- c("EAF_EUR", paste0(pops[pops != "EUR"], "_EAF"))
plot_dt <- melt(
  audit_dt[!is.na(EUR_REF)],
  id.vars       = c("CHR_POS", "label", "CHR", "POS", "EUR_REF", "EUR_ALT", "Mutation", "Mut_Class"),
  measure.vars  = eaf_cols,
  variable.name = "Ancestry",
  value.name    = "EAF"
)
plot_dt[, Ancestry := factor(
  gsub("^EAF_|_EAF$", "", as.character(Ancestry)),
  levels = c("EUR", "AFR", "EAS", "SAS", "AMR")
)]
plot_dt[, y_lab := paste0(label, "  [Ref:", EUR_REF, " / Eff:", EUR_ALT, "]")]
plot_dt[, y_lab := factor(y_lab, levels = rev(unique(y_lab)))]

dir.create(file.path(work_dir, "summary_plots"), showWarnings = FALSE, recursive = TRUE)

p_heatmap <- ggplot(plot_dt, aes(x = Ancestry, y = y_lab, fill = EAF)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(
    aes(
      label = ifelse(is.na(EAF), "NA", sprintf("%.2f", EAF)),
      color = ifelse(!is.na(EAF) & EAF > 0.55, "white", "black")
    ),
    size = 3.0, show.legend = FALSE
  ) +
  scale_color_identity() +
  scale_fill_viridis_c(
    option    = "mako",
    direction = -1,
    limits    = c(0, 1),
    na.value  = "grey90",
    name      = "Harmonized\nEffect Allele\nFrequency"
  ) +
  facet_grid(Mut_Class ~ ., scales = "free_y", space = "free_y") +
  labs(
    title    = "Kessler Lead Variants: EUR-Harmonized Effect Allele Frequencies",
    subtitle = "Y-axis shows [Ref allele / Effect allele] anchored to EUR; non-EUR alleles flipped where needed",
    x        = "Ancestry",
    y        = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    strip.text.y    = element_text(angle = 0, face = "bold"),
    panel.grid      = element_blank(),
    axis.text.y     = element_text(size = 8.5)
  )

h_in <- max(7, nrow(audit_dt[!is.na(EUR_REF)]) * 0.28 + 2)
out_png <- file.path(work_dir, "summary_plots", "kessler_lead_snps_EAF_heatmap_500kb.png")

png(out_png, width = 11.5, height = h_in, units = "in", res = 300, type = "cairo")
print(p_heatmap)
dev.off()
message("Saved heatmap to: ", out_png)
