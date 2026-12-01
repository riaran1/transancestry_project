# ==============================================================================

# 4. LOCUSZOOM-STYLE MULTI-PANEL PLOTS PER LOCUS ACROSS ALL ANALYSES

# Plot A: Colored by r2 with Top PIP SNP

# Plot B: Colored by r2 with Kessler Lead SNP

# ==============================================================================

message("\n=== Step 4: Generating LocusZoom-Style Multi-Panel Plots per Locus ===")



assign_r2_bin <- function(r2) {

fcase(

is.na(r2), "No LD",

r2 >= 0.8, "0.8 - 1.0",

r2 >= 0.6, "0.6 - 0.8",

r2 >= 0.4, "0.4 - 0.6",

r2 >= 0.2, "0.2 - 0.4",

default = "0.0 - 0.2"

)

}



lz_palette <- c(

"0.8 - 1.0" = "#D7191C",

"0.6 - 0.8" = "#FDAE61",

"0.4 - 0.6" = "#66BD63",

"0.2 - 0.4" = "#74ADD1",

"0.0 - 0.2" = "#313695",

"No LD" = "grey75"

)

bin_levels <- c("0.8 - 1.0", "0.6 - 0.8", "0.4 - 0.6", "0.2 - 0.4", "0.0 - 0.2", "No LD")

analysis_levels <- c("5anc_joint", "pairwise_EUR_AFR", "pairwise_EUR_EAS", "pairwise_EUR_SAS", "pairwise_EUR_AMR")



master_pips[, `:=`(

analysis_fac = factor(analysis, levels = analysis_levels),

POS_Mb = POS / 1e6,

r2_top_bin = factor(assign_r2_bin(r2_top_EUR), levels = bin_levels),

r2_lead_bin = factor(assign_r2_bin(r2_lead_EUR), levels = bin_levels)

)]



for (loc_id in unique(master_pips$locus_id)) {

sub_df <- master_pips[locus_id == loc_id]

chr_num <- sub_df$CHR[1]

lead_positions_mb <- unique(kessler_dt[CHR_clean == chr_num &

FINAL_POS >= min(sub_df$POS) &

FINAL_POS <= max(sub_df$POS), FINAL_POS / 1e6])



# Plot A: Colored by r2 with Top PIP SNP

p_top <- ggplot(sub_df, aes(x = POS_Mb, y = PIP)) +

geom_vline(xintercept = lead_positions_mb, linetype = "dashed", color = "grey45", linewidth = 0.4) +

geom_point(aes(color = r2_top_bin), size = 1.8, alpha = 0.85) +

geom_point(data = sub_df[is_top_pip == TRUE], shape = 23, size = 3.5, fill = "#7B3294", color = "black") +

geom_text(

data = sub_df[is_top_pip == TRUE],

aes(label = sprintf("%s\n(PIP=%.2f)", SNP, PIP)),

vjust = -0.5, size = 2.8, fontface = "bold", color = "#4A1486"

) +

scale_color_manual(values = lz_palette, drop = FALSE, name = expression(r^2 ~ "with Top PIP SNP")) +

scale_y_continuous(limits = c(0, 1.12), breaks = seq(0, 1, 0.25)) +

facet_wrap(~ analysis_fac, ncol = 1, scales = "free_x") +

labs(

title = paste0("LocusZoom PIP Profile: ", loc_id),

subtitle = "SNPs colored by LD (r2) with each panel's Top-PIP variant (purple diamond); dashed lines = Kessler sentinel(s)",

x = sprintf("Chromosome %d Position (Mb, GRCh38)", chr_num),

y = "Posterior Inclusion Probability (PIP)"

) +

theme_bw(base_size = 11) +

theme(

plot.background = element_rect(fill = "white", color = NA),

strip.background = element_rect(fill = "#F0F2F5"),

strip.text = element_text(face = "bold"),

panel.grid.minor = element_blank()

)



# Plot B: Colored by r2 with Kessler Lead SNP

p_lead <- ggplot(sub_df, aes(x = POS_Mb, y = PIP)) +

geom_vline(xintercept = lead_positions_mb, linetype = "dashed", color = "#B2182B", linewidth = 0.45) +

geom_point(aes(color = r2_lead_bin), size = 1.8, alpha = 0.85) +

geom_point(data = sub_df[is_kessler_lead == TRUE], shape = 23, size = 3.5, fill = "#D7191C", color = "black") +

geom_text(

data = sub_df[is_top_pip == TRUE],

aes(label = sprintf("%s\n(PIP=%.2f)", SNP, PIP)),

vjust = -0.5, size = 2.8, fontface = "bold", color = "black"

) +

scale_color_manual(values = lz_palette, drop = FALSE, name = expression(r^2 ~ "with Kessler Lead SNP")) +

scale_y_continuous(limits = c(0, 1.12), breaks = seq(0, 1, 0.25)) +

facet_wrap(~ analysis_fac, ncol = 1, scales = "free_x") +

labs(

title = paste0("LocusZoom PIP Profile (Lead SNP LD): ", loc_id),

subtitle = "SNPs colored by LD (r2) with Kessler sentinel SNP (red diamond / dashed line)",

x = sprintf("Chromosome %d Position (Mb, GRCh38)", chr_num),

y = "Posterior Inclusion Probability (PIP)"

) +

theme_bw(base_size = 11) +

theme(

plot.background = element_rect(fill = "white", color = NA),

strip.background = element_rect(fill = "#F0F2F5"),

strip.text = element_text(face = "bold"),

panel.grid.minor = element_blank()

)



n_panels <- length(unique(sub_df$analysis_fac))

h_lz <- max(6, n_panels * 2.4 + 1.5)



png(file.path(work_dir, "locuszoom_plots", sprintf("%s_LZ_colored_by_TopPIP_r2.png", loc_id)),

width = 11, height = h_lz, units = "in", res = 300, type = "cairo")

print(p_top)

dev.off()



png(file.path(work_dir, "locuszoom_plots", sprintf("%s_LZ_colored_by_LeadSNP_r2.png", loc_id)),

width = 11, height = h_lz, units = "in", res = 300, type = "cairo")

print(p_lead)

dev.off()

}



# ==============================================================================

# 5. MUTATIONS & HARMONIZED EFFECT ALLELE FREQUENCY PNG PLOTS (FROM 5-WAY RUN)

# ==============================================================================

message("\n=== Step 5: Generating Mutation Class & Harmonized EAF Plots ===")

harm5 <- readRDS(file.path(work_dir, "5anc_joint", "harmonized_data.rds"))

gwas_used5 <- harm5$gwas_used



lead_targets <- unique(kessler_dt[, .(

CHR = CHR_clean,

POS = FINAL_POS,

label = paste0("L", locus, " ", nearestGene, " (", Name, ")")

)], by = c("CHR", "POS"))



pip_targets <- comp_out[analysis == "5anc_joint" &

!paste0(CHR, "_", top_pip_pos) %in% paste0(lead_targets$CHR, "_", lead_targets$POS), .(

CHR,

POS = top_pip_pos,

label = paste0("TopPIP: ", top_pip_snp, " (", sub("_chr.*", "", locus_id), ")")

)]



targets <- rbind(lead_targets, pip_targets, fill = TRUE)

targets[, CHR_POS := paste0(CHR, "_", POS)]



eur_dt <- as.data.table(gwas_used5[["EUR"]])[, .(CHR_POS, SNP = V2, EUR_REF = REF, EUR_ALT = ALT, EAF_EUR = EAF)]

eaf_res <- merge(targets, eur_dt, by = "CHR_POS")



for (pop in pops[-1]) {

p_dt <- as.data.table(gwas_used5[[pop]])[, .(CHR_POS, tmp_eaf = EAF)]

setnames(p_dt, "tmp_eaf", paste0("EAF_", pop))

eaf_res <- merge(eaf_res, p_dt, by = "CHR_POS", all.x = TRUE)

}



eaf_res[, Mutation := paste0(EUR_REF, ">", EUR_ALT)]

eaf_res[, Mut_Class := fcase(

nchar(EUR_REF) != 1 | nchar(EUR_ALT) != 1, "Indel",

Mutation %in% c("A>G", "G>A", "C>T", "T>C"), "Transition (Ti)",

default = "Transversion (Tv)"

)]

setorder(eaf_res, CHR, POS)

fwrite(eaf_res, file.path(work_dir, "kessler_snps_mutations_and_EAFs_500kb.tsv"), sep = "\t")



if (nrow(eaf_res) > 0) {

plot_dt <- melt(

eaf_res,

id.vars = c("SNP", "label", "CHR", "POS", "Mutation", "Mut_Class"),

measure.vars = patterns("^EAF_"),

variable.name = "Ancestry",

value.name = "EAF"

)

plot_dt[, Ancestry := factor(gsub("^EAF_", "", Ancestry), levels = c("EUR", "AFR", "EAS", "SAS", "AMR"))]

plot_dt[, y_lab := paste0(label, " [", Mutation, "]")]

plot_dt[, y_lab := factor(y_lab, levels = rev(unique(y_lab)))]



p1 <- ggplot(plot_dt, aes(x = Ancestry, y = y_lab, fill = EAF)) +

geom_tile(color = "white", linewidth = 0.6) +

geom_text(aes(label = ifelse(is.na(EAF), "NA", sprintf("%.2f", EAF)),

color = ifelse(!is.na(EAF) & EAF > 0.55, "white", "black")),

size = 3.0, show.legend = FALSE) +

scale_color_identity() +

scale_fill_viridis_c(option = "mako", direction = -1, limits = c(0, 1), na.value = "grey90",

name = "Effect Allele\nFrequency (EAF)") +

facet_grid(Mut_Class ~ ., scales = "free_y", space = "free_y") +

labs(

title = "Kessler Sentinel & Lead PIP Variants (+/- 500 kb): Alleles & EAF",

subtitle = "Harmonized to EUR Effect Allele (REF > ALT) and stratified by mutation class",

x = "Ancestry", y = NULL

) +

theme_minimal(base_size = 11) +

theme(

plot.background = element_rect(fill = "white", color = NA),

strip.text.y = element_text(angle = 0, face = "bold"),

panel.grid = element_blank(),

axis.text.y = element_text(size = 8.5)

)



p2 <- ggplot(plot_dt[!is.na(EAF)], aes(x = EAF, y = y_lab, color = Ancestry, shape = Mut_Class)) +

geom_line(aes(group = y_lab), color = "grey75", linewidth = 0.5) +

geom_point(size = 2.8, alpha = 0.9) +

scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +

labs(

title = "Cross-Ancestry EAF Divergence per Variant (+/- 500 kb Run)",

subtitle = "Horizontal lines show frequency spread across populations for the same ALT allele",

x = "Harmonized Effect Allele Frequency (EAF)", y = NULL

) +

theme_bw(base_size = 11) +

theme(

plot.background = element_rect(fill = "white", color = NA),

axis.text.y = element_text(size = 8.5)

)



h_in <- max(7, nrow(eaf_res) * 0.28 + 2)



png(file.path(work_dir, "summary_plots", "kessler_snps_EAF_heatmap_500kb.png"),

width = 12, height = h_in, units = "in", res = 300, type = "cairo")

print(p1)

dev.off()



png(file.path(work_dir, "summary_plots", "kessler_snps_EAF_divergence_500kb.png"),

width = 12, height = h_in, units = "in", res = 300, type = "cairo")

print(p2)

dev.off()

}




