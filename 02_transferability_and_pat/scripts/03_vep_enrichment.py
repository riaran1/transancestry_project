import os
import shutil
import subprocess
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

from config import (
    OUTPUT_DIR, NON_EUR, NOMINAL_P, VEP_BIN, VEP_CMD_PREFIX, VEP_CACHE_DIR,
    VEP_ASSEMBLY, VEP_FORK, VEP_DISTANCE, VEP_MODE, VEP_RUN_COMPARISON
)

SEVERITY = [
    "transcript_ablation", "splice_acceptor_variant", "splice_donor_variant", "stop_gained", "frameshift_variant",
    "stop_lost", "start_lost", "transcript_amplification", "feature_elongation", "feature_truncation",
    "inframe_insertion", "inframe_deletion", "missense_variant", "protein_altering_variant",
    "splice_donor_5th_base_variant", "splice_region_variant", "splice_donor_region_variant",
    "splice_polypyrimidine_tract_variant", "incomplete_terminal_codon_variant", "start_retained_variant",
    "stop_retained_variant", "synonymous_variant", "coding_sequence_variant", "mature_miRNA_variant",
    "5_prime_UTR_variant", "3_prime_UTR_variant", "non_coding_transcript_exon_variant", "intron_variant",
    "NMD_transcript_variant", "non_coding_transcript_variant", "coding_transcript_variant",
    "upstream_gene_variant", "downstream_gene_variant", "TFBS_ablation", "TFBS_amplification",
    "TF_binding_site_variant", "regulatory_region_ablation", "regulatory_region_amplification",
    "regulatory_region_variant", "intergenic_variant"
]
RANK = {c: i for i, c in enumerate(SEVERITY)}
CODING_MAX_RANK = RANK["synonymous_variant"]
GENIC_MAX_RANK = RANK["non_coding_transcript_variant"]

def rank_of(field):
    return min((RANK.get(c, 999) for c in str(field).split(",")), default=999)

def top_consequence(field):
    return min(str(field).split(","), key=lambda c: RANK.get(c, 999))

def select_loci(Ls, pops, mode, kind):
    flags = pd.concat([Ls[p].set_index("Sentinel_SNP")[kind].fillna(False).astype(bool).rename(p) for p in pops], axis=1)
    sel = flags.any(axis=1) if mode == "any" else flags.all(axis=1)
    return flags.assign(selected=sel), list(flags.index[sel])

def write_vep_input(tier_a, loci, pops, vcf_path):
    t = tier_a[tier_a["in_credible_set"] & tier_a["Sentinel_SNP"].isin(loci)].copy()
    ok = t["EA"].astype(str).str.fullmatch("[ACGTacgt]+") & t["NEA"].astype(str).str.fullmatch("[ACGTacgt]+")
    t = t[ok].copy()
    t["REF"], t["ALT"] = t["NEA"].str.upper(), t["EA"].str.upper()
    t["VCF_CHR"] = t["CHR"].astype(str).replace({"23": "X"})
    t["VEP_ID"] = t["VCF_CHR"] + "_" + t["POS"].astype(str) + "_" + t["REF"] + "_" + t["ALT"]
    for pop in pops:
        t[f"hit_{pop}"] = (t[f"P_{pop}"] < NOMINAL_P) & (t[f"Concordant_{pop}"] == True)
    t = t.drop_duplicates("VEP_ID").sort_values(["CHR", "POS"])
    with open(vcf_path, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for r in t.itertuples():
            fh.write(f"{r.VCF_CHR}\t{r.POS}\t{r.VEP_ID}\t{r.REF}\t{r.ALT}\t.\t.\t.\n")
    keep = ["VEP_ID", "Sentinel_SNP", "is_sentinel", "Variant_group", "R2_to_sentinel_EUR", "P_EUR"] + \
           [f"hit_{p}" for p in pops] + [f"P_{p}" for p in pops]
    return t[keep]

def find_vep_cache(vep_dir):
    cands = [os.environ.get("VEP_CACHE_DIR"), str(VEP_CACHE_DIR), str(Path.home() / ".vep"),
             str(vep_dir.parent / ".vep"), str(vep_dir / ".vep"), "/rds/user/rr759/hpc-work/.vep",
             "/rds/user/rr759/hpc-work/vep_cache", "/rds/user/rr759/hpc-work/vep_data"]
    for c in cands:
        if c and Path(c, "homo_sapiens").is_dir() and any(Path(c, "homo_sapiens").glob(f"*_{VEP_ASSEMBLY}")):
            return Path(c)
    return None

def run_vep(vcf, out):
    vep = VEP_BIN if Path(VEP_BIN).exists() else shutil.which("vep")
    if not vep:
        print(f"WARNING: VEP not found (VEP_BIN={VEP_BIN})")
        return False
    vep_dir = Path(vep).resolve().parent
    cache = find_vep_cache(vep_dir)
    if cache is None:
        print("WARNING: No GRCh38 VEP cache found.")
        return False
    env = os.environ.copy()
    env["PERL5LIB"] = os.pathsep.join(p for p in (str(vep_dir), env.get("PERL5LIB", "")) if p)
    perl = os.environ.get("VEP_PERL")
    cmd = VEP_CMD_PREFIX + ([perl] if perl else []) + [
        vep, "-i", str(vcf), "--format", "vcf", "-o", str(out), "--tab", "--force_overwrite",
        "--offline", "--cache", "--dir_cache", str(cache), "--assembly", VEP_ASSEMBLY,
        "--fork", str(VEP_FORK), "--symbol", "--canonical", "--mane", "--biotype", "--numbers",
        "--sift", "b", "--polyphen", "b", "--distance", str(VEP_DISTANCE), "--no_stats"
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, env=env)
    return res.returncode == 0 and Path(out).exists() and Path(out).stat().st_size > 0

def read_vep_tab(path):
    with open(path) as fh:
        skip = sum(1 for line in fh if line.startswith("##"))
    return pd.read_csv(path, sep="\t", skiprows=skip, na_values=["-"], low_memory=False).rename(
        columns={"#Uploaded_variation": "VEP_ID"})

def summarise_vep(vep, meta, pops, prefix):
    for c in ("SYMBOL", "CANONICAL", "MANE_SELECT", "BIOTYPE", "DISTANCE", "SIFT", "PolyPhen"):
        if c not in vep.columns:
            vep[c] = np.nan
    vep["rank"] = vep["Consequence"].map(rank_of)
    vep["is_canonical"] = (vep["CANONICAL"] == "YES") | vep["MANE_SELECT"].notna()
    vep["DISTANCE"] = pd.to_numeric(vep["DISTANCE"], errors="coerce")

    top = vep.sort_values(["VEP_ID", "rank", "is_canonical"], ascending=[True, True, False]).drop_duplicates("VEP_ID")
    var = meta.merge(top[["VEP_ID", "Location", "Allele", "Consequence", "SYMBOL", "Gene", "Feature", "BIOTYPE",
                          "DISTANCE", "SIFT", "PolyPhen", "rank"]], on="VEP_ID", how="left")
    var["Most_severe_consequence"] = var["Consequence"].map(lambda c: top_consequence(c) if pd.notna(c) else np.nan)
    var.to_csv(f"{prefix}_variant_annotations.tsv", sep="\t", index=False)

    genic = vep[vep["rank"] <= GENIC_MAX_RANK].dropna(subset=["SYMBOL"])
    near = vep[vep["rank"] > GENIC_MAX_RANK].dropna(subset=["SYMBOL", "DISTANCE"]).sort_values("DISTANCE").drop_duplicates("VEP_ID")
    rows = []
    for sid, g in var.groupby("Sentinel_SNP"):
        ids = set(g["VEP_ID"])
        worst = g.sort_values("rank").iloc[0]
        sent = g[g["is_sentinel"]]
        coding = vep[vep["VEP_ID"].isin(ids) & (vep["rank"] <= CODING_MAX_RANK)].dropna(subset=["SYMBOL"])
        nr = near[near["VEP_ID"].isin(ids)]
        row = {
            "Sentinel_SNP": sid, "n_variants": len(g),
            "most_severe_consequence": worst["Most_severe_consequence"],
            "most_severe_variant": worst["VEP_ID"], "most_severe_gene": worst["SYMBOL"],
            "n_coding_or_splice_variants": int((g["rank"] <= CODING_MAX_RANK).sum()),
            "coding_or_splice_genes": ",".join(sorted(coding["SYMBOL"].unique())),
            "genes_overlapping_set": ",".join(sorted(genic[genic["VEP_ID"].isin(ids)]["SYMBOL"].unique())),
            "nearest_gene_in_window": nr.iloc[0]["SYMBOL"] if len(nr) else np.nan,
            "nearest_gene_distance_bp": nr.iloc[0]["DISTANCE"] if len(nr) else np.nan,
            "sentinel_consequence": sent["Most_severe_consequence"].iloc[0] if len(sent) else np.nan,
            "sentinel_gene": sent["SYMBOL"].iloc[0] if len(sent) else np.nan
        }
        for pop in pops:
            hits = g[g[f"hit_{pop}"] == True]
            row[f"n_hit_variants_{pop}"] = len(hits)
            row[f"hit_variants_most_severe_{pop}"] = hits.sort_values("rank")["Most_severe_consequence"].iloc[0] if len(hits) else np.nan
        rows.append(row)
    loc_v = pd.DataFrame(rows)
    loc_v.to_csv(f"{prefix}_locus_summary.tsv", sep="\t", index=False)
    return var, loc_v

if __name__ == "__main__":
    print("=== Stage 2C: Ensembl VEP Functional Enrichment ===")
    tier_a = pd.read_csv(OUTPUT_DIR / "tierA_EURGWS_plus_credset_with_ldscores_hg38.tsv", sep="\t")
    Ls = {pop: pd.read_csv(OUTPUT_DIR / f"locus_transferability_{pop}.tsv", sep="\t") for pop in NON_EUR}

    out_dir = OUTPUT_DIR / "vep"
    out_dir.mkdir(exist_ok=True)
    flags_t, loci_t = select_loci(Ls, NON_EUR, VEP_MODE, "transferable")
    _, loci_nt = select_loci(Ls, NON_EUR, "any", "powered_nontransferable")
    loci_nt = [l for l in loci_nt if l not in set(loci_t)]
    flags_t.to_csv(out_dir / "transferable_selected_loci_flags.tsv", sep="\t")

    sets = {"transferable": loci_t}
    if VEP_RUN_COMPARISON:
        sets["powered_nontransferable"] = loci_nt

    results = {}
    for name, loci in sets.items():
        if not loci:
            continue
        prefix = str(out_dir / name)
        vcf, vep_out = Path(prefix + "_input.vcf"), Path(prefix + "_vep_output.tsv")
        meta = write_vep_input(tier_a, loci, NON_EUR, vcf)
        if run_vep(vcf, vep_out):
            results[name] = summarise_vep(read_vep_tab(vep_out), meta, NON_EUR, prefix)

    if results:
        comp = []
        for name, (var, lv) in results.items():
            comp.append({
                "Set": name, "Loci": len(lv), "Variants": len(var),
                "Loci with coding/splice variant": int((lv["n_coding_or_splice_variants"] > 0).sum()),
                "Loci with overlapping gene": int((lv["genes_overlapping_set"].fillna("") != "").sum())
            })
        comp_df = pd.DataFrame(comp)
        comp_df["Fraction with coding/splice variant"] = comp_df["Loci with coding/splice variant"] / comp_df["Loci"]
        if {"transferable", "powered_nontransferable"} <= set(results):
            a, b = comp_df.set_index("Set").loc["transferable"], comp_df.set_index("Set").loc["powered_nontransferable"]
            _, p = fisher_exact([[a["Loci with coding/splice variant"], a["Loci"] - a["Loci with coding/splice variant"]],
                                 [b["Loci with coding/splice variant"], b["Loci"] - b["Loci with coding/splice variant"]]])
            comp_df["Fisher_p_coding_splice"] = p
        comp_df.to_csv(out_dir / "vep_set_comparison.tsv", sep="\t", index=False)
        print(comp_df.round(3).to_string(index=False))
    print("=== Stage 2C Complete ===")
