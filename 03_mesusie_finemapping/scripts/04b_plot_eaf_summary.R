source("config/config.R")

library(data.table)
library(ggplot2)

# 1. Load Kessler lead SNPs with case-insensitive column detection
kessler_raw <- fread(kessler_csv)
if ("Trait" %in% names(kessler_raw)) kessler_raw <- kessler_raw[Trait == "CHIP_inclusive"]
if ("Model" %in% names(kessler_raw)) kessler_raw <- kessler_raw[Model == "ADD-WGR-FIRTH"]

chr_col  <- names(kessler_raw)[grep("^(chr|chromosome|chr_hg38)$", names(kessler_raw), ignore.case = TRUE)][1]
pos_col  <- names(kessler_raw)[grep("^(pos_hg38|bp_hg38|pos|bp|position|base_pair_location)$", names(kessler_raw), ignore.case = TRUE)][1]
rs_col   <- names(kessler_raw)[grep("^(name|snp|rsid|variant|id)$", names(kessler_raw), ignore.case = TRUE)][1]
gene_col <- names(kessler_raw)[grep("^(nearestgene|gene|symbol|locus_name)$", names(kessler_raw), ignore.case = TRUE)][1]
loc_col  <- names(kessler_raw)[grep("^(locus|locus_id)$", names(kessler_raw), ignore.case = TRUE)][1]
p_col    <- names(kessler_raw)[grep("^(p|pval|p_value|p\\.value)$", names(kessler_raw), ignore.case = TRUE)][1]

kessler_raw[, CHR_clean := as.integer(gsub("^chr", "", as.character(get(chr_col)), ignore.case = TRUE))]
kessler_raw[, FINAL_POS := as.integer(get(pos_col))]
kessler_raw <- kessler_raw[CHR_clean %in% 1:22 & !is.na(FINAL_POS)]

if (!is.na(loc_col) && !is.na(p_col)) {
  kessler_raw[, P_num := as.numeric(get(p_col))]
  setorder(kessler_raw, P_num)
  kessler_raw <- unique(kessler_raw, by = loc_col)
}

lead_targets <- unique(kessler_raw[, .(
  locus       = if (!is.na(loc_col)) get(loc_col) else seq_len(.N),
  CHR         = CHR_clean,
  POS         = FINAL_POS,
  CHR_POS     = paste0(CHR_clean, "_", FINAL_POS),
  rsid        = if (!is.na(rs_col)) as.character(get(rs_col)) else paste0(CHR_clean, ":", FINAL_POS),
  nearestGene = if (!is.na(gene_col)) as.character(get(gene_col)) else ""
)], by = "CHR_POS")
lead_targets[, label := paste0("L", locus, " ", nearestGene, " (", rsid, ")")]

# 2. Extract lead-SNP alleles & EAF from Stage 1 canonical QC tables
canonical_dir <- file.path(work_dir, "canonical_qc")
extract_lead_qc <- function(pop) {
  fpath <- file.path(canonical_dir, sprintf("%s.canonical_qc.tsv.gz", pop))
  dt <- fread(fpath, select = c("CHR", "POS", "REF", "ALT", "EAF"))
  dt[, CHR_POS := paste0(CHR, "_", POS)]
  dt <- dt[CHR_POS %in% lead_targets$CHR_POS]
  unique(dt[, .(CHR_POS, REF, ALT, EAF)], by = "CHR_POS")
}

eur_dt <- extract_lead_qc("EUR")
setnames(eur_dt, c("REF", "ALT", "EAF"), c("EUR_REF", "EUR_ALT", "EAF_EUR"))
audit_dt <- merge(lead_targets, eur_dt, by = "CHR_POS", all.x = TRUE)

# 3. Harmonize each non-EUR ancestry to EUR_ALT
for (pop in pops[pops != "EUR"]) {
  p_dt <- extract_lead_qc(pop)
  setnames(p_dt, c("REF", "ALT", "EAF"), c("orig_REF", "orig_ALT", "orig_EAF"))
  m <- merge(audit_dt[, .(CHR_POS, EUR_REF, EUR_ALT)], p_dt, by = "CHR_POS", all.x = TRUE)

  same_dir <- !is.na(m$orig_ALT) & (m$orig_REF == m$EUR_REF) & (m$orig_ALT == m$EUR_ALT)
  flip_dir <- !is.na(m$orig_ALT) & (m$orig_REF == m$EUR_ALT) & (m$orig_ALT == m$EUR_REF)

  m[, flipped  := fcase(same_dir, FALSE, flip_dir, TRUE, default = NA)]
  m[, harm_EAF := fcase(same_dir, orig_EAF, flip_dir, 1 - orig_EAF, default = NA_real_)]

  setnames(m, c("orig_REF", "orig_ALT", "flipped", "harm_EAF"),
           paste0(pop, c("_orig_REF", "_orig_ALT", "_flipped", "_EAF")))
  audit_dt <- merge(audit_dt, m[, c("CHR_POS", paste0(pop, c("_orig_REF", "_orig_ALT", "_flipped", "_EAF"))), with = FALSE],
                    by = "CHR_POS", all.x = TRUE)
}

audit_dt[, Mutation := ifelse(is.na(EUR_REF), NA_character_, paste0(EUR_REF, ">", EUR_ALT))]
audit_dt[, Mut_Class := fcase(
  is.na(EUR_REF), "Missing in EUR",
  Mutation %in% c("A>G", "G>A", "C>T", "T>C"), "Transition (Ti)",
  default = "Transversion (Tv)"
)]
setorder(audit_dt, CHR, POS)

audit_out_file <- file.path(work_dir, "kessler_lead_snps_harmonization_and_EAFs_500kb.tsv")
fwrite(audit_dt, audit_out_file, sep = "\t")
message("Saved allele harmonization & EAF audit table to: ", audit_out_file)

# 4. Build EAF Heatmap
eaf_cols <- c("EAF_EUR", paste0(pops[pops != "EUR"], "_EAF"))
plot_dt <- melt(
  audit_dt[!is.na(EUR_REF)],
  id.vars       = c("CHR_POS", "label", "CHR", "POS", "EUR_REF", "EUR_ALT", "Mutation", "Mut_Class"),
  measure.vars  = eaf_cols,
  variable.name = "Ancestry",
  value.name    = "EAF"
)
plot_dt[, Ancestry := factor(gsub("^EAF_|_EAF$", "", as.character(Ancestry)), levels = c("EUR", "AFR", "EAS", "SAS", "AMR"))]
plot_dt[, y_lab := paste0(label, "  [Ref:", EUR_REF, " / Eff:", EUR_ALT, "]")]
plot_dt[, y_lab := factor(y_lab, levels = rev(unique(y_lab)))]

dir.create(file.path(work_dir, "summary_plots"), showWarnings = FALSE, recursive = TRUE)

p_heatmap <- ggplot(plot_dt, aes(x = Ancestry, y = y_lab, fill = EAF)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = ifelse(is.na(EAF), "NA", sprintf("%.2f", EAF)),
                color = ifelse(!is.na(EAF) & EAF > 0.55, "white", "black")),
            size = 3.0, show.legend = FALSE) +
  scale_color_identity() +
  scale_fill_viridis_c(option = "mako", direction = -1, limits = c(0, 1), na.value = "grey90",
                       name = "Harmonized\nEffect Allele\nFrequency") +
  facet_grid(Mut_Class ~ ., scales = "free_y", space = "free_y") +
  labs(title = "Kessler Lead Variants: EUR-Harmonized Effect Allele Frequencies",
       subtitle = "Anchored to EUR canonical QC alleles; non-EUR alleles flipped where needed",
       x = "Ancestry", y = NULL) +
  theme_minimal(base_size = 11) +
  theme(plot.background = element_rect(fill = "white", color = NA),
        strip.text.y = element_text(angle = 0, face = "bold"),
        panel.grid = element_blank(),
        axis.text.y = element_text(size = 8.5))

h_in <- max(7, nrow(audit_dt[!is.na(EUR_REF)]) * 0.28 + 2)
out_png <- file.path(work_dir, "summary_plots", "kessler_lead_snps_EAF_heatmap_500kb.png")
png(out_png, width = 11.5, height = h_in, units = "in", res = 300, type = "cairo")
print(p_heatmap)
dev.off()
message("Saved heatmap to: ", out_png)
