import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

from config import WORK_DIR, OUTPUT_DIR, NON_EUR, NOMINAL_P

CLASS_ORDER = [
    "transferable",
    "powered, but P<1e-3 within 50 kb",
    "nominal, discordant direction",
    "powered non-transferable",
    "underpowered",
    "not tested",
]

CLASS_SHORT = {
    "transferable": "Transferable (P<0.05, concordant)",
    "powered, but P<1e-3 within 50 kb": "Powered, P<1e-3 within 50 kb",
    "nominal, discordant direction": "Nominal (P<0.05), discordant",
    "powered non-transferable": "Powered non-transferable (Pwr>0.8)",
    "underpowered": "Underpowered (Pwr<=0.8)",
    "not tested": "Not tested",
}

CLASS_COLORS = {
    "transferable": "#2ca02c",
    "powered, but P<1e-3 within 50 kb": "#ff7f0e",
    "nominal, discordant direction": "#e377c2",
    "powered non-transferable": "#d62728",
    "underpowered": "#d9d9d9",
    "not tested": "#ffffff",
}

CLASS_TEXT_COLOR = {
    "transferable": "white",
    "powered, but P<1e-3 within 50 kb": "black",
    "nominal, discordant direction": "black",
    "powered non-transferable": "white",
    "underpowered": "#222222",
    "not tested": "#666666",
}


def classify_pop_series(df, pop, power_thr=0.8):
    n_test = df[f"n_members_tested_{pop}"].fillna(0)
    trans = df[f"transferable_{pop}"].fillna(False).astype(bool)
    min_p = df[f"min_P_pop_{pop}"]
    pwr = df[f"max_member_power_{pop}"].fillna(0.0)
    near = df[f"any_P_lt_1e-3_within_50kb_{pop}"].fillna(False).astype(bool)

    conds = [
        n_test == 0,
        trans,
        min_p < NOMINAL_P,
        ~(pwr > power_thr),
        near,
    ]
    choices = [
        "not tested",
        "transferable",
        "nominal, discordant direction",
        "underpowered",
        "powered, but P<1e-3 within 50 kb",
    ]
    return pd.Series(
        np.select(conds, choices, default="powered non-transferable"),
        index=df.index,
    )


def format_p(p):
    if pd.isna(p):
        return "NA"
    if p < 1e-3:
        return f"{p:.1e}"
    return f"{p:.3f}"


def build_clean_matrix(loc_df):
    rows = []
    for _, r in loc_df.iterrows():
        gene = str(r["Paper_nearestGene"]) if pd.notna(r["Paper_nearestGene"]) else "Unknown"
        locus_id = str(r["Paper_locus"]) if pd.notna(r["Paper_locus"]) else ""
        label = f"{gene} ({r['Sentinel_SNP']})" if not locus_id else f"{gene} [{locus_id}] ({r['Sentinel_SNP']})"
        row = {
            "Locus_Label": label,
            "Paper_locus": locus_id,
            "Gene": gene,
            "Sentinel_SNP": r["Sentinel_SNP"],
            "CHR": int(r["CHR"]),
            "POS": int(r["POS"]),
            "P_EUR": r["P_EUR"],
            "neglog10P_EUR": -np.log10(max(float(r["P_EUR"]), 1e-300)),
            "n_members_EUR": int(r["n_members_EUR"]) if pd.notna(r["n_members_EUR"]) else 0,
        }
        n_trans, n_pow_nt, n_under = 0, 0, 0
        for pop in NON_EUR:
            cls = r[f"class_{pop}"]
            min_p = r[f"min_P_pop_{pop}"]
            pwr = r[f"max_member_power_{pop}"]
            nt = int(r[f"n_members_tested_{pop}"]) if pd.notna(r[f"n_members_tested_{pop}"]) else 0
            row[f"Class_{pop}"] = cls
            row[f"min_P_{pop}"] = min_p
            row[f"Power_{pop}"] = pwr
            row[f"Tested_{pop}"] = nt
            if cls == "transferable":
                n_trans += 1
            elif cls == "powered non-transferable":
                n_pow_nt += 1
            elif cls == "underpowered":
                n_under += 1
        row["N_Transferable"] = n_trans
        row["N_Powered_NonTrans"] = n_pow_nt
        row["N_Underpowered"] = n_under
        rows.append(row)

    mat = pd.DataFrame(rows)
    mat = mat.sort_values(["CHR", "POS"]).reset_index(drop=True)
    return mat


def plot_transferability_matrix(mat, out_png):
    n_loci = len(mat)
    n_pops = len(NON_EUR)

    fig = plt.figure(figsize=(13.5, max(7.5, 0.48 * n_loci + 2.8)), dpi=300)
    gs = fig.add_gridspec(1, 3, width_ratios=[1.35, 3.6, 1.15], wspace=0.08)

    ax_eur = fig.add_subplot(gs[0, 0])
    ax_mat = fig.add_subplot(gs[0, 1])
    ax_sum = fig.add_subplot(gs[0, 2])

    y_pos = np.arange(n_loci)

    # Panel 1: EUR Discovery -log10(P) horizontal bars
    vals_eur = np.clip(mat["neglog10P_EUR"].to_numpy(), 0, 150)
    ax_eur.barh(y_pos, vals_eur, color="#2b5c8f", height=0.72, edgecolor="none")
    ax_eur.axvline(-np.log10(5e-8), color="#d62728", linestyle="--", linewidth=0.9)
    for idx, r in mat.iterrows():
        txt = f"{r['neglog10P_EUR']:.1f} (n={r['n_members_EUR']})"
        ax_eur.text(vals_eur[idx] + 2.0, idx, txt, va="center", ha="left", fontsize=7.5, color="#1a1a1a")
    ax_eur.set_xlim(0, max(vals_eur) * 1.32)
    ax_eur.set_ylim(-0.5, n_loci - 0.5)
    ax_eur.invert_yaxis()
    ax_eur.set_yticks(y_pos)
    ax_eur.set_yticklabels(mat["Locus_Label"], fontsize=8.5, fontweight="bold")
    ax_eur.set_xlabel(r"EUR $-\log_{10}(P)$ (n CS)", fontsize=9, fontweight="bold")
    ax_eur.set_title("EUR Discovery", fontsize=10, fontweight="bold", pad=10)
    ax_eur.spines["top"].set_visible(False)
    ax_eur.spines["right"].set_visible(False)
    ax_eur.grid(axis="x", linestyle=":", alpha=0.5)

    # Panel 2: Locus x Ancestry Transferability Matrix
    for i, r in mat.iterrows():
        for j, pop in enumerate(NON_EUR):
            cls = r[f"Class_{pop}"]
            color = CLASS_COLORS.get(cls, "#ffffff")
            tcol = CLASS_TEXT_COLOR.get(cls, "black")
            rect = plt.Rectangle((j - 0.5, i - 0.5), 1.0, 1.0, facecolor=color, edgecolor="#444444", linewidth=0.8)
            ax_mat.add_patch(rect)

            if cls == "not tested":
                cell_txt = "Not tested"
            else:
                p_str = format_p(r[f"min_P_{pop}"])
                pwr_val = r[f"Power_{pop}"]
                pwr_str = f"{100 * pwr_val:.0f}%" if pd.notna(pwr_val) else "NA"
                cell_txt = f"P={p_str}\n(Pwr {pwr_str})"
            ax_mat.text(j, i, cell_txt, ha="center", va="center", fontsize=7.5, fontweight="bold", color=tcol)

    ax_mat.set_xlim(-0.5, n_pops - 0.5)
    ax_mat.set_ylim(-0.5, n_loci - 0.5)
    ax_mat.invert_yaxis()
    ax_mat.set_xticks(np.arange(n_pops))
    ax_mat.set_xticklabels(NON_EUR, fontsize=10, fontweight="bold")
    ax_mat.xaxis.tick_top()
    ax_mat.set_yticks(y_pos)
    ax_mat.set_yticklabels([])
    ax_mat.set_title("Cross-Ancestry Credible Set Transferability Matrix", fontsize=10.5, fontweight="bold", pad=22)

    # Panel 3: Horizontal stacked summary per locus
    t_cnt = mat["N_Transferable"].to_numpy()
    p_cnt = mat["N_Powered_NonTrans"].to_numpy()
    u_cnt = mat["N_Underpowered"].to_numpy()
    o_cnt = n_pops - (t_cnt + p_cnt + u_cnt)

    ax_sum.barh(y_pos, t_cnt, color=CLASS_COLORS["transferable"], height=0.72, edgecolor="#444444", linewidth=0.5)
    ax_sum.barh(y_pos, p_cnt, left=t_cnt, color=CLASS_COLORS["powered non-transferable"], height=0.72, edgecolor="#444444", linewidth=0.5)
    ax_sum.barh(y_pos, u_cnt, left=t_cnt + p_cnt, color=CLASS_COLORS["underpowered"], height=0.72, edgecolor="#444444", linewidth=0.5)
    ax_sum.barh(y_pos, o_cnt, left=t_cnt + p_cnt + u_cnt, color="#ff7f0e", height=0.72, edgecolor="#444444", linewidth=0.5)

    for idx in range(n_loci):
        ax_sum.text(n_pops + 0.15, idx, f"{t_cnt[idx]}/{n_pops}", va="center", ha="left", fontsize=8, fontweight="bold")

    ax_sum.set_xlim(0, n_pops + 0.9)
    ax_sum.set_xticks([0, 1, 2, 3, 4])
    ax_sum.set_ylim(-0.5, n_loci - 0.5)
    ax_sum.invert_yaxis()
    ax_sum.set_yticks(y_pos)
    ax_sum.set_yticklabels([])
    ax_sum.set_xlabel("Ancestries (out of 4)", fontsize=9, fontweight="bold")
    ax_sum.set_title("Summary", fontsize=10, fontweight="bold", pad=10)
    ax_sum.spines["top"].set_visible(False)
    ax_sum.spines["right"].set_visible(False)

    legend_handles = [
        Patch(facecolor=CLASS_COLORS[c], edgecolor="#444444", label=CLASS_SHORT[c])
        for c in CLASS_ORDER
    ]
    fig.legend(
        handles=legend_handles,
        loc="lower center",
        ncol=3,
        frameon=True,
        fontsize=8.5,
        bbox_to_anchor=(0.5, 0.01),
    )

    plt.subplots_adjust(left=0.23, right=0.97, top=0.90, bottom=0.12)
    fig.savefig(out_png, dpi=300)
    plt.close(fig)
    print(f"Saved transferability matrix figure: {out_png}")


def plot_pat_summary(pat_df, out_png):
    sub = pat_df[pat_df["Power method"] == "paper formula"].copy()
    sub["Population"] = pd.Categorical(sub["Population"], categories=NON_EUR, ordered=True)
    sub = sub.sort_values("Population").reset_index(drop=True)

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.8), dpi=300)
    x = np.arange(len(sub))
    w = 0.36

    # Panel A: Observed vs Expected Transferable Loci (All Tested)
    ax0 = axes[0]
    obs = sub["Observed (all tested)"].to_numpy(float)
    exp = sub["Expected (all tested)"].to_numpy(float)
    b1 = ax0.bar(x - w / 2, obs, width=w, color="#2ca02c", edgecolor="#222222", label="Observed Transferable")
    b2 = ax0.bar(x + w / 2, exp, width=w, color="#4a7bb7", edgecolor="#222222", label="Expected Given Power")

    for rect in b1:
        h = rect.get_height()
        ax0.text(rect.get_x() + rect.get_width() / 2, h + 0.25, f"{h:.0f}", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    for rect in b2:
        h = rect.get_height()
        if np.isfinite(h):
            ax0.text(rect.get_x() + rect.get_width() / 2, h + 0.25, f"{h:.2f}", ha="center", va="bottom", fontsize=8.5)

    ax0.set_xticks(x)
    ax0.set_xticklabels(sub["Population"], fontsize=10, fontweight="bold")
    ax0.set_ylabel("Number of EUR Credible-Set Loci", fontsize=9.5, fontweight="bold")
    ax0.set_title("A. Observed vs. Expected Transferable Loci", fontsize=10.5, fontweight="bold")
    ax0.set_ylim(0, max(np.nanmax(obs), np.nanmax(exp)) * 1.22 + 1)
    ax0.legend(frameon=True, fontsize=8.5, loc="upper right")
    ax0.spines["top"].set_visible(False)
    ax0.spines["right"].set_visible(False)
    ax0.grid(axis="y", linestyle=":", alpha=0.5)

    # Panel B: PAT Ratio + 95% Bootstrap CI
    ax1 = axes[1]
    pat = sub["PAT (all tested)"].to_numpy(float)
    lo = sub["PAT CI low (all tested)"].to_numpy(float)
    hi = sub["PAT CI high (all tested)"].to_numpy(float)
    yerr = np.vstack([np.maximum(0, pat - lo), np.maximum(0, hi - pat)])

    ax1.axhline(1.0, color="#d62728", linestyle="--", linewidth=1.1, label="Full transferability expected (PAT = 1.0)")
    ax1.errorbar(
        x, pat, yerr=yerr, fmt="o", markersize=8, color="#1f4e78",
        ecolor="#1f4e78", elinewidth=1.8, capsize=5, capthick=1.5, label="PAT (95% bootstrap CI)"
    )

    for i in range(len(sub)):
        if np.isfinite(pat[i]):
            ax1.text(
                x[i], hi[i] + 0.08,
                f"PAT = {pat[i]:.2f}\n[{lo[i]:.2f}, {hi[i]:.2f}]",
                ha="center", va="bottom", fontsize=8, fontweight="bold", color="#1a1a1a"
            )

    ax1.set_xticks(x)
    ax1.set_xticklabels(sub["Population"], fontsize=10, fontweight="bold")
    ax1.set_ylabel("Power-Adjusted Transferability (PAT)", fontsize=9.5, fontweight="bold")
    ax1.set_title("B. Power-Adjusted Transferability (PAT) Ratio", fontsize=10.5, fontweight="bold")
    ymax = np.nanmax(hi) if np.any(np.isfinite(hi)) else 1.5
    ax1.set_ylim(0, max(1.4, ymax * 1.25))
    ax1.legend(frameon=True, fontsize=8.5, loc="upper right")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.grid(axis="y", linestyle=":", alpha=0.5)

    plt.tight_layout()
    fig.savefig(out_png, dpi=300)
    plt.close(fig)
    print(f"Saved PAT summary figure: {out_png}")


if __name__ == "__main__":
    loc_path = OUTPUT_DIR / "locus_summary_all_ancestries.tsv"
    pat_path = OUTPUT_DIR / "pat_summary.tsv"

    if not loc_path.exists() or not pat_path.exists():
        raise FileNotFoundError(
            f"Missing Stage 2B outputs ({loc_path} or {pat_path}). Wait for run_02_transferability.sh to finish first."
        )

    loc_df = pd.read_csv(loc_path, sep="\t")
    pat_df = pd.read_csv(pat_path, sep="\t")

    for pop in NON_EUR:
        loc_df[f"class_{pop}"] = classify_pop_series(loc_df, pop)

    mat = build_clean_matrix(loc_df)

    plot_dir = OUTPUT_DIR / "plots"
    sum_plot_dir = WORK_DIR / "summary_plots" / "transferability_plots"
    plot_dir.mkdir(parents=True, exist_ok=True)
    sum_plot_dir.mkdir(parents=True, exist_ok=True)

    out_mat_tsv = OUTPUT_DIR / "locus_transferability_clean_matrix.tsv"
    mat.to_csv(out_mat_tsv, sep="\t", index=False)
    print(f"Saved clean locus x ancestry matrix TSV: {out_mat_tsv}")

    for d in (plot_dir, sum_plot_dir):
        plot_transferability_matrix(mat, d / "01_locus_transferability_matrix_heatmap.png")
        plot_pat_summary(pat_df, d / "02_pat_score_summary.png")
