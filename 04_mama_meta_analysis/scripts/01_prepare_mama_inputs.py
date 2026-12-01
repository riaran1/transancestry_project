from pathlib import Path
import numpy as np
import pandas as pd

WORK_DIR = Path("/rds/user/rr759/hpc-work/kessler_data/mesusie_github_workflow_500kb")
CANONICAL_QC_DIR = WORK_DIR / "canonical_qc"
MAMA_OUT_DIR = WORK_DIR / "mama_meta_analysis"
MAMA_INPUT_DIR = MAMA_OUT_DIR / "formatted_sumstats"
MAMA_INPUT_DIR.mkdir(parents=True, exist_ok=True)

POPS = ["EUR", "AFR", "EAS", "SAS", "AMR"]

# Exact total N (N_cases + N_controls) fallback if missing in attrition table
TOTAL_N_FALLBACK = {
    "EUR": 25657 + 342869,   # 368,526
    "AFR": 375 + 8177,       # 8,552
    "EAS": 101 + 2044,       # 2,145
    "SAS": 494 + 9054,       # 9,548
    "AMR": 4249 + 132152,    # 136,401
}

def format_pop_for_mama(pop, total_n):
    in_path = CANONICAL_QC_DIR / f"{pop}.canonical_qc.tsv.gz"
    out_path = MAMA_INPUT_DIR / f"{pop}_mama_ready.tsv.gz"

    df = pd.read_csv(in_path, sep="\t")
    # Retain variants with valid rsIDs matching 1000G_GRCh38_chr*_ldscores.txt
    df = df[df["SNP"].astype(str).str.startswith("rs")].copy()
    df = df.drop_duplicates("SNP")

    out = pd.DataFrame({
        "rsID": df["SNP"],
        "EA":   df["ALT"],
        "OA":   df["REF"],
        "EAF":  df["EAF"].map(lambda x: f"{x:.6g}"),
        "N":    f"{float(total_n):.1f}",
        "Z":    df["Z"].map(repr),
        "P":    df["P"].map(lambda x: f"{x:.6g}"),
        "BETA": df["BETA"].map(lambda x: f"{x:.7g}"),
        "SE":   df["SE"].map(lambda x: f"{x:.7g}"),
        "Chr":  df["CHR"].astype(int),
        "BP":   df["POS"].astype(int),
    })

    out.to_csv(out_path, sep="\t", index=False, compression="gzip")
    print(f"  {pop}: wrote {len(out):,} MAMA-ready rsIDs (total N={total_n:,}) -> {out_path}")

if __name__ == "__main__":
    print("=== Stage 4A: Formatting Canonical QC Sumstats for MAMA ===")
    attr = pd.read_csv(CANONICAL_QC_DIR / "qc_attrition_summary.tsv", sep="\t").set_index("Population")
    for pop in POPS:
        nc, nk = attr.loc[pop, "N_cases"], attr.loc[pop, "N_controls"]
        total_n = int(nc + nk) if pd.notna(nc) and pd.notna(nk) else TOTAL_N_FALLBACK[pop]
        format_pop_for_mama(pop, total_n)
    print("=== Stage 4A Complete ===")
