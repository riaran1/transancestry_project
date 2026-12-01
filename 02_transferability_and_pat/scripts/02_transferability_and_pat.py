import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
from scipy.stats import chi2, mannwhitneyu, ncx2, norm

from config import CANONICAL_QC_DIR, OUTPUT_DIR, POPS, NON_EUR, POP_COLORS, NOMINAL_P, LD_NEAR_MAX_BP, CASE_CONTROL_MANUAL

CLASS_ORDER = ["not tested", "transferable", "nominal, discordant direction", "underpowered",
               "powered, but P<1e-3 within 50 kb", "powered non-transferable"]
CLASS_COLORS = {"transferable": "#2ca02c", "powered non-transferable": "#d62728", "underpowered": "#bdbdbd",
                "powered, but P<1e-3 within 50 kb": "#ff7f0e", "nominal, discordant direction": "#e377c2",
                "not tested": "#ffffff"}

def power_binary(f, n, phi, b, alpha=NOMINAL_P):
    f, b = np.asarray(f, float), np.asarray(b, float)
    ncp = 2 * f * (1 - f) * n * phi * (1 - phi) * b ** 2
    return ncx2.sf(chi2.isf(alpha, 1), 1, np.clip(ncp, 1e-12, None))

def transferability(eur_sig, leads, h, near_s, cc, pop):
    zc = norm.isf(NOMINAL_P / 2)
    mem = eur_sig.loc[eur_sig["in_credible_set"], ["eur_idx", "Sentinel_SNP", "is_sentinel", "OR"]]
    m = mem.merge(h[["eur_idx", "P_pop", "SE_pop", "F_used", "Concordant"]], on="eur_idx", how="inner")
    m["hit"] = (m["P_pop"] < NOMINAL_P) & (m["Concordant"] == True)
    b = np.abs(np.log(m["OR"].to_numpy(float)))
    ncp_obs = b / m["SE_pop"].to_numpy(float)
    m["power_obsSE"] = norm.sf(zc - ncp_obs) + norm.cdf(-zc - ncp_obs)
    if cc is not None:
        nc, nk = cc
        m["power"] = power_binary(m["F_used"].to_numpy(float), nc + nk, nc / (nc + nk), b)
    else:
        m["power"] = m["power_obsSE"]

    rows = []
    for sid, g in m.groupby("Sentinel_SNP"):
        lr = g[g["is_sentinel"]]
        rows.append({
            "Sentinel_SNP": sid,
            "n_members_tested": len(g),
            "transferable": bool(g["hit"].any()),
            "lead_tested": len(lr) > 0,
            "lead_power": lr["power"].iloc[0] if len(lr) else g["power"].max(),
            "lead_power_is_fallback": len(lr) == 0,
            "max_member_power": g["power"].max(),
            "lead_power_obsSE": lr["power_obsSE"].iloc[0] if len(lr) else g["power_obsSE"].max(),
            "max_member_power_obsSE": g["power_obsSE"].max(),
            "min_P_pop": g["P_pop"].min()
        })
    cols = ["Sentinel_SNP", "n_members_tested", "transferable", "lead_tested", "lead_power",
            "lead_power_is_fallback", "max_member_power", "lead_power_obsSE", "max_member_power_obsSE", "min_P_pop"]
    L = leads[["Sentinel_SNP"]].merge(pd.DataFrame(rows, columns=cols), on="Sentinel_SNP", how="left")
    L["n_members_tested"] = L["n_members_tested"].fillna(0).astype(int)
    for c in ("transferable", "lead_tested", "lead_power_is_fallback"):
        L[c] = L[c].fillna(False).astype(bool)
    L = L.merge(near_s.rename("any_P_lt_1e-3_within_50kb"), left_on="Sentinel_SNP", right_index=True, how="left")
    L["powered_nontransferable"] = (
        (L["min_P_pop"] >= NOMINAL_P) & (L["n_members_tested"] > 0) &
        (L["max_member_power"] > 0.8) & (~L["any_P_lt_1e-3_within_50kb"].fillna(False))
    )
    return L

def classify_loci(L, power_thr=0.8, power_col="max_member_power"):
    near = L["any_P_lt_1e-3_within_50kb"].fillna(False).astype(bool)
    conds = [L["n_members_tested"] == 0, L["transferable"], L["min_P_pop"] < NOMINAL_P, ~(L[power_col] > power_thr), near]
    return pd.Series(np.select(conds, CLASS_ORDER[:-1], default=CLASS_ORDER[-1]), index=L.index, name="locus_class")

def pat_summary(L, pop, power_col="lead_power", method="paper formula", power_thr=0.8, n_boot=2000, seed=1):
    out = {"Population": pop, "Power method": method, "Loci total": len(L), "Loci tested": int((L["n_members_tested"] > 0).sum())}
    for label, sub in (("all tested", L[(L["n_members_tested"] > 0) & L[power_col].notna()]),
                       ("lead tested", L[L["lead_tested"] & L[power_col].notna()])):
        if len(sub) == 0 or sub[power_col].sum() == 0:
            out.update({f"Observed ({label})": 0, f"Expected ({label})": np.nan, f"PAT ({label})": np.nan,
                        f"PAT CI low ({label})": np.nan, f"PAT CI high ({label})": np.nan})
            continue
        obs, exp = int(sub["transferable"].sum()), sub[power_col].sum()
        rng = np.random.default_rng(seed)
        idx = rng.integers(0, len(sub), (n_boot, len(sub)))
        t, p = sub["transferable"].to_numpy(), sub[power_col].to_numpy()
        pat = t[idx].sum(1) / p[idx].sum(1)
        out.update({f"Observed ({label})": obs, f"Expected ({label})": exp, f"PAT ({label})": obs / exp,
                    f"PAT CI low ({label})": np.percentile(pat, 2.5), f"PAT CI high ({label})": np.percentile(pat, 97.5)})
    member_col = "max_member_power_obsSE" if power_col == "lead_power_obsSE" else "max_member_power"
    cls = classify_loci(L, power_thr, member_col)
    out["Powered non-transferable"] = int((cls == "powered non-transferable").sum())
    out["Non-transferable, tested"] = int((L["n_members_tested"] > 0).sum() - L["transferable"].sum())
    return out

if __name__ == "__main__":
    print("=== Stage 2B: Locus Transferability & Power-Adjusted Transferability (PAT) ===")
    attrition = pd.read_csv(CANONICAL_QC_DIR / "qc_attrition_summary.tsv", sep="\t").set_index("Population")
    cc_map = {}
    for pop in NON_EUR:
        nc, nk = attrition.loc[pop, "N_cases"], attrition.loc[pop, "N_controls"]
        cc_map[pop] = (int(nc), int(nk)) if pd.notna(nc) and pd.notna(nk) else CASE_CONTROL_MANUAL.get(pop)

    leads = pd.read_csv(OUTPUT_DIR / "leads_used.tsv", sep="\t")
    cs = pd.read_csv(OUTPUT_DIR / "eur_credible_sets.tsv", sep="\t")
    eur_sig = pd.read_csv(OUTPUT_DIR / "eur_entry_set.tsv", sep="\t")
    near_df = pd.read_csv(OUTPUT_DIR / "near_sig_50kb_flags.tsv", sep="\t", index_col=0)
    tier_a = pd.read_csv(OUTPUT_DIR / "tierA_EURGWS_plus_credset_with_ldscores_hg38.tsv", sep="\t")

    Ls, pat_rows = {}, []
    for pop in NON_EUR:
        h = pd.read_parquet(OUTPUT_DIR / f"harmonized_{pop}.parquet")
        Ls[pop] = transferability(eur_sig, leads, h, near_df[pop], cc_map[pop], pop)
        Ls[pop].to_csv(OUTPUT_DIR / f"locus_transferability_{pop}.tsv", sep="\t", index=False)
        pat_rows.append(pat_summary(Ls[pop], pop))
        pat_rows.append(pat_summary(Ls[pop], pop, "lead_power_obsSE", "observed SE (comparison)"))

    pat_df = pd.DataFrame(pat_rows)
    pat_df.to_csv(OUTPUT_DIR / "pat_summary.tsv", sep="\t", index=False)
    print(pat_df.round(3).to_string(index=False))

    loc = leads[["Sentinel_SNP", "CHR", "POS", "P_EUR", "Paper_locus", "Paper_nearestGene"]].merge(
        cs.groupby("Sentinel_SNP").size().rename("n_members_EUR"), left_on="Sentinel_SNP", right_index=True, how="left")
    for pop in NON_EUR:
        loc = loc.merge(Ls[pop].add_suffix(f"_{pop}").rename(columns={f"Sentinel_SNP_{pop}": "Sentinel_SNP"}),
                        on="Sentinel_SNP", how="left")
    loc.to_csv(OUTPUT_DIR / "locus_summary_all_ancestries.tsv", sep="\t", index=False)
    print("=== Stage 2B Complete ===")
