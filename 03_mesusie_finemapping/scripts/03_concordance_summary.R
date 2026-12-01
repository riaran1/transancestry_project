source("config/config.R")
library(data.table)

kessler_dt  <- readRDS(file.path(cache_dir, "kessler_dt.rds"))
loci_dt     <- readRDS(file.path(cache_dir, "loci_dt.rds"))
master_pips <- fread(file.path(work_dir, "all_analyses_500kb_mesusie_PIPs.tsv"))

# ==============================================================================
# 3. CROSS-ANALYSIS CONCORDANCE SUMMARY (LEAD SNP == TOP PIP SNP)
# ==============================================================================
message("\n=== Step 3: Generating Lead SNP vs. Top PIP Summary Across All Analyses ===")
sentinels <- kessler_dt[
  loci_dt,
  on = .(CHR_clean == CHR, FINAL_POS >= START, FINAL_POS <= END),
  .(locus_id, kessler_locus = locus, gene = nearestGene, lead_snp = Name, lead_pos = x.FINAL_POS),
  nomatch = 0L
]
sent_grouped <- sentinels[, .(
  lead_positions = list(unique(lead_pos)),
  lead_snps_str  = paste(unique(paste0(lead_snp, " (", gene, ")")), collapse = "; ")
), by = locus_id]

top_per_analysis <- master_pips[order(-PIP), .SD[1], by = .(analysis, locus_id)]
comp <- merge(top_per_analysis[, .(analysis, locus_id, CHR, top_pip_snp = SNP, top_pip_pos = POS, PIP)],
              sent_grouped, by = "locus_id")
comp[, is_lead_match := mapply(function(p, vec) p %in% vec, top_pip_pos, lead_positions)]
comp[, min_dist_bp   := mapply(function(p, vec) min(abs(p - vec)), top_pip_pos, lead_positions)]
setorder(comp, analysis, -PIP)

comp_out <- comp[, .(analysis, locus_id, CHR, top_pip_snp, top_pip_pos, PIP, is_lead_match, min_dist_bp, lead_snps_str)]
fwrite(comp_out, file.path(work_dir, "all_analyses_lead_vs_top_pip_500kb.tsv"), sep = "\t")

summary_rates <- comp_out[, .(
  fine_mapped_loci = .N,
  exact_lead_matches = sum(is_lead_match),
  match_pct = round(100 * mean(is_lead_match), 1)
), by = analysis]
print(summary_rates)
fwrite(summary_rates, file.path(work_dir, "concordance_rates_by_analysis_500kb.tsv"), sep = "\t")
