# ==============================================================================

# 0B. PRE-COMPUTE KESSLER +/- 500 KB WINDOWS & MERGED LOCI

# ==============================================================================

message("\n=== Step 0B: Pre-computing +/- 500 kb Kessler windows ===")

kessler_dt <- fread(kessler_csv)

kessler_dt[, CHR_clean := suppressWarnings(as.integer(gsub("^chr", "", Chr, ignore.case = TRUE)))]

kessler_dt <- kessler_dt[!is.na(CHR_clean) & CHR_clean >= 1 & CHR_clean <= 22]



eur_bim_leads <- fread(

file.path(panel_dir, "1000G.EUR.GRCh38.bim"),

select = c(1L, 2L, 4L),

col.names = c("BIM_CHR", "V2", "BIM_POS")

)[V2 %in% kessler_dt$Name]



kessler_dt <- merge(kessler_dt, eur_bim_leads, by.x = "Name", by.y = "V2", all.x = TRUE)

kessler_dt[, FINAL_POS := ifelse(!is.na(BIM_POS), as.integer(BIM_POS), as.integer(Pos))]

kessler_dt[, `:=`(

win_start = pmax(1L, FINAL_POS - HALF_WIN),

win_end = FINAL_POS + HALF_WIN,

tag = ifelse(!is.na(nearestGene) & nzchar(nearestGene),

paste0("L", locus, "_", nearestGene),

paste0("L", locus))

)]

setorder(kessler_dt, CHR_clean, win_start, win_end)



win_dt <- unique(kessler_dt[, .(CHR = CHR_clean, w_start = win_start, w_end = win_end)])

setkey(win_dt, CHR, w_start, w_end)



# Merge overlapping +/- 500 kb intervals into contiguous loci

loci_list <- list()

for (chr_i in unique(kessler_dt$CHR_clean)) {

sub_chr <- kessler_dt[CHR_clean == chr_i]

curr_start <- sub_chr$win_start[1]

curr_end <- sub_chr$win_end[1]

curr_tags <- unique(sub_chr$tag[1])



if (nrow(sub_chr) > 1) {

for (r in 2:nrow(sub_chr)) {

if (sub_chr$win_start[r] <= curr_end) {

curr_end <- max(curr_end, sub_chr$win_end[r])

curr_tags <- unique(c(curr_tags, sub_chr$tag[r]))

} else {

loci_list[[length(loci_list) + 1]] <- data.table(

CHR = chr_i, START = curr_start, END = curr_end,

LABEL = paste(curr_tags, collapse = "_")

)

curr_start <- sub_chr$win_start[r]

curr_end <- sub_chr$win_end[r]

curr_tags <- unique(sub_chr$tag[r])

}

}

}

loci_list[[length(loci_list) + 1]] <- data.table(

CHR = chr_i, START = curr_start, END = curr_end,

LABEL = paste(curr_tags, collapse = "_")

)

}

loci_dt <- rbindlist(loci_list)

loci_dt[, locus_id := sprintf("%s_chr%d_%d_%d",

gsub("[^A-Za-z0-9_-]", "_", LABEL), CHR, START, END)]

fwrite(loci_dt, file.path(work_dir, "kessler_500kb_loci.tsv"), sep = "\t")

message("Constructed ", nrow(loci_dt), " merged +/- 500 kb Kessler loci.")


