import gc
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import binomtest

from config import (
    CANONICAL_QC_DIR, OUTPUT_DIR, CS_DIR, POPS, NON_EUR, CORE_NON_EUR,
    GWS_P, NOMINAL_P, NEAR_P, REF_BASE, PLINK_BIN, CRED_WIN, R2_THRESH, CRED_PMULT,
    LEAD_WINDOW_BP, N_WORKERS, USE_CACHE, PANEL_POSITION_FALLBACK,
    LD_DIR, LD_PROXY_WINDOW_BP, LOCI_CSV, TRAIT_FILTER, MODEL_FILTER, COLLAPSE_BY_LOCUS
)

ANN = ["Variant_group", "in_credible_set", "Sentinel_SNP", "R2_to_sentinel_EUR", "is_sentinel",
       "n_credible_sets", "Region_lead", "Dist_to_lead_bp"]

def akey(a1, a2):
    a1, a2 = a1.astype(str).str.upper(), a2.astype(str).str.upper()
    return np.where(a1 < a2, a1 + "_" + a2, a2 + "_" + a1)

def load_canonical_qc(pop):
    p = CANONICAL_QC_DIR / f"{pop}.canonical_qc.tsv.gz"
    df = pd.read_csv(p, sep="\t")
    df = df.rename(columns={"ALT": "EA", "REF": "NEA"})
    df["CHR"] = df["CHR"].astype("int64")
    df["POS"] = df["POS"].astype("int64")
    df["EA"] = df["EA"].astype(str)
    df["NEA"] = df["NEA"].astype(str)
    return df

def load_paper_leads(df):
    t = pd.read_csv(LOCI_CSV)
    for col, want in (("Trait", TRAIT_FILTER), ("Model", MODEL_FILTER)):
        if want and col in t.columns:
            sub = t[t[col] == want]
            if len(sub):
                t = sub
    t = t.copy()
    t["CHR"] = t["Chr"].astype(str).str.replace("chr", "", case=False).str.upper().replace({"X": "23"}).astype(int)
    t["POS"] = t["Pos"].astype("int64")
    t["AKEY"] = akey(t["Ref"], t["Alt"])

    want_keys = t["CHR"].to_numpy(np.int64) * 10**9 + t["POS"].to_numpy(np.int64)
    kx = df["CHR"].to_numpy(np.int64) * 10**9 + df["POS"].to_numpy(np.int64)
    sub = df.loc[np.isin(kx, want_keys), ["CHR", "POS", "EA", "NEA", "P"]].copy()
    sub["AKEY"] = akey(sub["EA"], sub["NEA"])
    best = (sub.sort_values("P").drop_duplicates(["CHR", "POS", "AKEY"])
               .rename(columns={"EA": "EA_q", "NEA": "NEA_q", "P": "P_EUR"}))
    m = t.merge(best, on=["CHR", "POS", "AKEY"], how="left")
    m["pos_only_match"] = False
    miss = m["P_EUR"].isna()
    if miss.any():
        cnt = sub.groupby(["CHR", "POS"])["P"].transform("size")
        uq = sub[cnt == 1][["CHR", "POS", "EA", "NEA", "P"]].rename(columns={"EA": "EA_q", "NEA": "NEA_q", "P": "P_fb"})
        fb = m.loc[miss, ["CHR", "POS"]].merge(uq, on=["CHR", "POS"], how="left")
        for c in ("EA_q", "NEA_q"):
            m.loc[miss, c] = fb[c].to_numpy()
        m.loc[miss, "P_EUR"] = fb["P_fb"].to_numpy()
        m.loc[miss, "pos_only_match"] = fb["P_fb"].notna().to_numpy()

    found = m["P_EUR"].notna()
    kept = m[found].sort_values("P_EUR")
    if COLLAPSE_BY_LOCUS and "locus" in kept.columns:
        kept = kept.drop_duplicates("locus")
    kept = kept.drop_duplicates(["CHR", "POS"])
    m["kept_as_lead"] = m.index.isin(kept.index)
    m.drop(columns=["AKEY"]).to_csv(OUTPUT_DIR / "paper_loci_report.tsv", sep="\t", index=False)

    leads = pd.DataFrame({
        "CHR": kept["CHR"], "POS": kept["POS"], "EA": kept["EA_q"], "NEA": kept["NEA_q"],
        "P_EUR": kept["P_EUR"],
        "Paper_locus": kept["locus"] if "locus" in kept.columns else np.nan,
        "Paper_nearestGene": kept["nearestGene"] if "nearestGene" in kept.columns else np.nan
    }).sort_values(["CHR", "POS"]).reset_index(drop=True)
    leads["Sentinel_SNP"] = leads["CHR"].astype(str) + ":" + leads["POS"].astype(str)
    print(f"  {len(leads):,} leads; {int((leads['P_EUR'] < GWS_P).sum()):,} reach P < {GWS_P:g} in canonical EUR QC")
    return leads

PANEL_STYLE, LEAD_POS, _BIM, _PLINK19 = {}, {}, {}, {}
BIM_PAD = CRED_WIN + 2000
PLINK_MEM_MB = {"chr": 4000, "genome": 12000}

def set_lead_windows(leads):
    LEAD_POS.clear()
    for c, g in leads.groupby("CHR"):
        LEAD_POS[int(c)] = np.sort(g["POS"].to_numpy(np.int64))
    _BIM.clear()

def in_lead_windows(bp, pos_sorted, pad):
    if len(pos_sorted) == 0:
        return np.zeros(len(bp), bool)
    i = np.searchsorted(pos_sorted, bp)
    left = pos_sorted[np.clip(i - 1, 0, len(pos_sorted) - 1)]
    right = pos_sorted[np.clip(i, 0, len(pos_sorted) - 1)]
    return (np.abs(bp - left) <= pad) | (np.abs(bp - right) <= pad)

def panel_prefix(pop, chrom):
    if PANEL_STYLE.get(pop) == "genome":
        return REF_BASE / f"1000G.{pop}.hg38"
    for pat in (f"1000G.{pop}.QC.{int(chrom)}", f"1000G.{pop}.GRCh38"):
        if (REF_BASE / f"{pat}.bim").exists():
            return REF_BASE / pat
    return REF_BASE / f"1000G.{pop}.QC.{int(chrom)}"

def panel_exists(pop, style=None):
    style = style or PANEL_STYLE.get(pop, "chr")
    if style == "genome":
        return (REF_BASE / f"1000G.{pop}.hg38.bim").exists() or (REF_BASE / f"1000G.{pop}.GRCh38.bim").exists()
    return (REF_BASE / f"1000G.{pop}.QC.1.bim").exists()

def _read_bim_windows(path, only_chrom=None):
    names = ["CHR", "SNP", "CM", "BP", "A1", "A2"]
    chroms = [only_chrom] if only_chrom is not None else sorted(LEAD_POS)
    parts = []
    for ch in pd.read_csv(path, sep=r"\s+", header=None, names=names, chunksize=2_000_000,
                          dtype={"CHR": str, "SNP": str, "A1": str, "A2": str}):
        cn = pd.to_numeric(ch["CHR"].str.replace("chr", "", case=False).str.upper().replace({"X": "23"}), errors="coerce").to_numpy()
        bp = pd.to_numeric(ch["BP"], errors="coerce").fillna(-1).to_numpy(np.int64)
        keep = np.zeros(len(ch), bool)
        for c in chroms:
            sel = cn == c
            if c in LEAD_POS and sel.any():
                keep[sel] = in_lead_windows(bp[sel], LEAD_POS[c], BIM_PAD)
        if keep.any():
            k = ch[keep].copy()
            k["CHR"], k["BP"] = cn[keep], bp[keep]
            parts.append(k)
    b = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame({c: [] for c in names})
    if len(b):
        b["A1"], b["A2"] = b["A1"].str.upper(), b["A2"].str.upper()
    return b

def get_bim(chrom, pop="EUR"):
    chrom = int(chrom)
    style = PANEL_STYLE.get(pop, "chr")
    key = (pop, style, chrom)
    if key in _BIM:
        return _BIM[key]
    if style == "genome":
        if (pop, "genome", "loaded") not in _BIM:
            p = REF_BASE / f"1000G.{pop}.GRCh38.bim"
            if not p.exists():
                p = REF_BASE / f"1000G.{pop}.hg38.bim"
            w = _read_bim_windows(p) if p.exists() else None
            for c in LEAD_POS:
                _BIM[(pop, "genome", c)] = (None if w is None else w[w["CHR"] == c].sort_values("BP").reset_index(drop=True))
            _BIM[(pop, "genome", "loaded")] = True
        return _BIM.get(key)
    p = REF_BASE / f"1000G.{pop}.QC.{chrom}.bim"
    _BIM[key] = (_read_bim_windows(p, chrom).sort_values("BP").reset_index(drop=True)
                 if p.exists() and chrom in LEAD_POS else None)
    return _BIM[key]

def plink_resources(pop):
    if "v19" not in _PLINK19:
        try:
            out = subprocess.run([PLINK_BIN, "--version"], capture_output=True, text=True).stdout
            _PLINK19["v19"] = ("v1.9" in out) or ("1.90" in out)
        except Exception:
            _PLINK19["v19"] = False
    if not _PLINK19["v19"]:
        return []
    return ["--threads", "1", "--memory", str(PLINK_MEM_MB[PANEL_STYLE.get(pop, "chr")])]

def n_workers_for(pop):
    return N_WORKERS if PANEL_STYLE.get(pop, "chr") == "chr" else max(1, min(2, N_WORKERS))

def bim_slice(bim, lo_bp, hi_bp):
    bp = bim["BP"].values
    return bim.iloc[np.searchsorted(bp, lo_bp, "left"):np.searchsorted(bp, hi_bp, "right")]

def lead_in_panel(bim, pos, ea, nea, with_kind=False):
    snp, kind = None, "none"
    if bim is not None:
        here = bim_slice(bim, pos, pos)
        want = {ea.upper(), nea.upper()}
        for r in here.itertuples():
            if {r.A1, r.A2} == want:
                snp, kind = r.SNP, "alleles"
                break
        if snp is None and PANEL_POSITION_FALLBACK and len(here) == 1:
            snp, kind = here.iloc[0]["SNP"], "position only"
    return (snp, kind) if with_kind else snp

def select_panel_styles(leads, pops):
    set_lead_windows(leads)
    plink_resources("EUR")
    for pop in pops:
        results = {}
        for style in ("chr", "genome"):
            if not panel_exists(pop, style):
                continue
            if style == "genome" and results.get("chr", 0) >= 0.5 * len(leads):
                continue
            PANEL_STYLE[pop] = style
            results[style] = sum(lead_in_panel(get_bim(r.CHR, pop), r.POS, r.EA, r.NEA) is not None for r in leads.itertuples())
        if not results:
            PANEL_STYLE[pop] = "chr"
            continue
        best = max(results, key=lambda k: (results[k], k == "chr"))
        PANEL_STYLE[pop] = best
        print(f"  Panel {pop}: leads located {results} -> using '{best}'")

def run_lead(job):
    i, chrom, pos, ea, nea, sid, p_lead = job
    bim = get_bim(chrom)
    snp, kind = lead_in_panel(bim, pos, ea, nea, with_kind=True)
    rows = [pd.DataFrame([{"CHR": chrom, "POS": pos, "SNP": snp or sid, "R2": 1.0,
                           "A1": ea.upper(), "A2": nea.upper(), "is_sentinel": True}])]
    n_prox, ok = 0, False
    if snp:
        out = CS_DIR / "tmp" / f"lead_{i}"
        cmd = [PLINK_BIN, "--bfile", str(panel_prefix("EUR", chrom)), *plink_resources("EUR"), "--chr", str(chrom),
               "--from-bp", str(max(1, pos - CRED_WIN)), "--to-bp", str(pos + CRED_WIN),
               "--ld-snp", snp, "--r2", "--ld-window-kb", str(CRED_WIN // 1000),
               "--ld-window", "99999", "--ld-window-r2", str(R2_THRESH), "--out", str(out)]
        ok = subprocess.run(cmd, capture_output=True, text=True).returncode == 0
        f = Path(str(out) + ".ld")
        if ok and f.exists():
            ld = pd.read_csv(f, sep=r"\s+")
            win = bim_slice(bim, pos - CRED_WIN, pos + CRED_WIN)[["SNP", "A1", "A2"]].drop_duplicates("SNP")
            pr = (ld.rename(columns={"CHR_B": "CHR", "BP_B": "POS", "SNP_B": "SNP"})[["CHR", "POS", "SNP", "R2"]]
                    .merge(win, on="SNP", how="left"))
            pr["is_sentinel"] = False
            n_prox = len(pr)
            rows.append(pr)
        for tmp in (CS_DIR / "tmp").glob(f"lead_{i}.*"):
            tmp.unlink(missing_ok=True)
    cs = pd.concat(rows, ignore_index=True)
    cs["Sentinel_SNP"], cs["Sentinel_POS"], cs["P_sent"] = sid, pos, p_lead
    return cs, {"Sentinel_SNP": sid, "found_in_bim": snp is not None, "lead_match": kind, "plink_ok": ok, "n_proxies_raw": n_prox}

def build_raw_sets(df):
    leads = load_paper_leads(df)
    select_panel_styles(leads, POPS)
    cache, rep_path = CS_DIR / "raw_sets_cache.tsv", CS_DIR / "lead_report.tsv"
    if USE_CACHE and cache.exists() and rep_path.exists():
        rep = pd.read_csv(rep_path, sep="\t")
        if set(rep["Sentinel_SNP"]) == set(leads["Sentinel_SNP"]) and rep["found_in_bim"].mean() >= 0.5:
            return leads, pd.read_csv(cache, sep="\t", dtype={"A1": str, "A2": str}), rep
    for c in sorted(leads["CHR"].unique()):
        get_bim(int(c))
    jobs = [(i, r.CHR, r.POS, r.EA, r.NEA, r.Sentinel_SNP, r.P_EUR) for i, r in enumerate(leads.itertuples())]
    with ThreadPoolExecutor(n_workers_for("EUR")) as ex:
        res = list(ex.map(run_lead, jobs))
    raw = pd.concat([r[0] for r in res], ignore_index=True)
    rep = pd.DataFrame([r[1] for r in res])
    raw.to_csv(cache, sep="\t", index=False)
    rep.to_csv(rep_path, sep="\t", index=False)
    return leads, raw, rep

def reduce_eur(df, raw):
    r = raw.dropna(subset=["CHR", "POS"])
    keys = np.unique(r["CHR"].to_numpy(np.int64) * 10**9 + r["POS"].to_numpy(np.int64))
    kx = df["CHR"].to_numpy(np.int64) * 10**9 + df["POS"].to_numpy(np.int64)
    eur = df.loc[(df["P"].to_numpy() < GWS_P) | np.isin(kx, keys)].reset_index(drop=True)
    eur["AKEY"] = akey(eur["EA"], eur["NEA"])
    return eur

def resolve_and_filter(raw, eur):
    cs = raw.copy()
    cs["CHR"], cs["POS"] = cs["CHR"].astype("int64"), cs["POS"].astype("int64")
    cs["AKEY"] = akey(cs["A1"].fillna("NA"), cs["A2"].fillna("NA"))
    best = eur.sort_values("P").drop_duplicates(["CHR", "POS", "AKEY"])
    best = best.assign(eur_row=best.index)[["CHR", "POS", "AKEY", "P", "eur_row"]].rename(columns={"P": "P_member"})
    cs = cs.merge(best, on=["CHR", "POS", "AKEY"], how="left")

    miss = cs["eur_row"].isna()
    cs["pos_only_match"] = False
    if miss.any():
        cnt = eur.groupby(["CHR", "POS"])["P"].transform("size")
        uniq = eur[cnt == 1].assign(eur_row=lambda x: x.index)[["CHR", "POS", "P", "eur_row"]]
        fb = cs.loc[miss, ["CHR", "POS"]].merge(uniq, on=["CHR", "POS"], how="left")
        cs.loc[miss, "eur_row"] = fb["eur_row"].to_numpy()
        cs.loc[miss, "P_member"] = fb["P"].to_numpy()
        cs.loc[miss, "pos_only_match"] = fb["eur_row"].notna().to_numpy()

    cs = cs[cs["eur_row"].notna()
            & (cs["P_member"] < CRED_PMULT * cs["P_sent"])
            & ((cs["POS"] - cs["Sentinel_POS"]).abs() <= CRED_WIN)].copy()
    cs["eur_row"] = cs["eur_row"].astype("int64")
    cs = cs.sort_values(["is_sentinel", "R2"], ascending=False).drop_duplicates(["Sentinel_SNP", "eur_row"])
    return cs[["Sentinel_SNP", "Sentinel_POS", "CHR", "POS", "SNP", "A1", "A2", "R2", "P_sent", "P_member",
               "eur_row", "is_sentinel", "pos_only_match"]].reset_index(drop=True)

def make_annotation(cs):
    a = (cs.sort_values(["R2", "is_sentinel"], ascending=False)
           .groupby("eur_row", as_index=False)
           .agg(Sentinel_SNP=("Sentinel_SNP", "first"), R2_to_sentinel_EUR=("R2", "first"),
                is_sentinel=("is_sentinel", "max"), n_credible_sets=("Sentinel_SNP", "nunique")))
    return a.set_index("eur_row")

def build_entry_set(eur, ann, leads):
    gws_rows = eur.index[eur["P"] < GWS_P].to_numpy()
    cred_only = np.setdiff1d(ann.index.to_numpy(), gws_rows)
    rows = np.concatenate([gws_rows, cred_only])
    out = eur.loc[rows, ["CHR", "POS", "EA", "NEA", "EAF", "OR", "SE", "P"]].copy()
    out["Variant_group"] = np.where(np.isin(rows, gws_rows), "GWS_EUR", "CredSet_only")
    out = out.join(ann)
    out["is_sentinel"] = out["is_sentinel"].fillna(False).astype(bool)
    out["n_credible_sets"] = out["n_credible_sets"].fillna(0).astype(int)
    out["in_credible_set"] = out["Sentinel_SNP"].notna()
    out = out.reset_index(drop=True)
    out["eur_idx"] = np.arange(len(out))

    L = leads[["CHR", "POS", "Sentinel_SNP"]].rename(columns={"POS": "Lead_POS", "Sentinel_SNP": "Region_lead"})
    L = L.assign(POS=L["Lead_POS"]).sort_values("POS")
    tmp = out[["CHR", "POS"]].assign(_i=out.index).sort_values("POS")
    r = pd.merge_asof(tmp, L, on="POS", by="CHR", direction="nearest", tolerance=LEAD_WINDOW_BP).set_index("_i").reindex(out.index)
    out["Region_lead"] = r["Region_lead"]
    out["Dist_to_lead_bp"] = (out["POS"] - r["Lead_POS"]).abs()
    return out

def harmonise_to_eur(eur_sig, pop_df):
    e = eur_sig[["eur_idx", "CHR", "POS", "EA", "NEA", "OR"]]
    kx = pop_df["CHR"].to_numpy(np.int64) * 10**9 + pop_df["POS"].to_numpy(np.int64)
    ke = e["CHR"].to_numpy(np.int64) * 10**9 + e["POS"].to_numpy(np.int64)
    p = pop_df.loc[np.isin(kx, ke)].rename(columns={
        "EA": "EA_pop", "NEA": "NEA_pop", "EAF": "EAF_pop",
        "OR": "OR_pop", "SE": "SE_pop", "P": "P_pop", "F_CTRL": "F_ctrl"
    })
    m = e.merge(p, on=["CHR", "POS"], how="inner")
    direct = (m["EA"] == m["EA_pop"]) & (m["NEA"] == m["NEA_pop"])
    flipped = (m["EA"] == m["NEA_pop"]) & (m["NEA"] == m["EA_pop"]) & ~direct
    keep = direct | flipped
    fl = flipped[keep].to_numpy()
    m = m[keep].copy()
    m["Allele_Flipped"] = fl
    m.loc[fl, "OR_pop"] = 1.0 / m.loc[fl, "OR_pop"]
    m.loc[fl, "EAF_pop"] = 1.0 - m.loc[fl, "EAF_pop"]
    m["F_used"] = m["F_ctrl"].fillna(m["EAF_pop"])
    m = m.sort_values("P_pop").drop_duplicates("eur_idx")
    with np.errstate(divide="ignore", invalid="ignore"):
        m["Concordant"] = (np.log(m["OR"]) * np.log(m["OR_pop"])) > 0
    return m[["eur_idx", "CHR", "POS", "EA", "NEA", "EAF_pop", "OR_pop", "SE_pop", "F_ctrl", "F_used", "P_pop",
              "Allele_Flipped", "Concordant"]].reset_index(drop=True)

def near_sig_flags(df, leads):
    s = df.loc[df["P"] < NEAR_P, ["CHR", "POS"]]
    arr = {c: np.sort(g["POS"].to_numpy()) for c, g in s.groupby("CHR")}
    out = {}
    for r in leads.itertuples():
        a = arr.get(r.CHR)
        out[r.Sentinel_SNP] = bool(a is not None and
                                   np.searchsorted(a, r.POS + CRED_WIN, "right") -
                                   np.searchsorted(a, r.POS - CRED_WIN, "left") > 0)
    return pd.Series(out, name="any_P_lt_1e-3_within_50kb")

def run_binomial_analysis(df, pop_name, analysis_type):
    n_total = len(df)
    if n_total == 0:
        return None
    n_conc = int(df["Concordant"].sum())
    p_val = binomtest(n_conc, n_total, p=0.5, alternative="greater").pvalue
    return {"Population": pop_name, "Analysis Type": analysis_type,
            "Overlap Count": n_total, "Concordant Count": n_conc,
            "Concordancy Rate (%)": 100 * n_conc / n_total, "Binomial P-value": p_val}

def build_tables(eur_sig, harm):
    wide = eur_sig.rename(columns={"EAF": "EAF_EUR", "OR": "OR_EUR", "SE": "SE_EUR", "P": "P_EUR"})[
        ["eur_idx", "CHR", "POS", "EA", "NEA", "EAF_EUR", "OR_EUR", "SE_EUR", "P_EUR"] + ANN].copy()
    nominal_cols, conc_cols = [], []
    for pop in NON_EUR:
        h = harm[pop][["eur_idx", "EAF_pop", "OR_pop", "SE_pop", "P_pop", "Allele_Flipped", "Concordant"]].rename(
            columns={"EAF_pop": f"EAF_{pop}", "OR_pop": f"OR_{pop}", "SE_pop": f"SE_{pop}", "P_pop": f"P_{pop}",
                     "Allele_Flipped": f"Flipped_{pop}", "Concordant": f"Concordant_{pop}"})
        wide = wide.merge(h, on="eur_idx", how="left")
        wide[f"Present_{pop}"] = wide[f"P_{pop}"].notna()
        wide[f"Nominal_{pop}"] = wide[f"P_{pop}"] < NOMINAL_P
        wide[f"TierB_Concordant_{pop}"] = wide[f"Nominal_{pop}"] & (wide[f"Concordant_{pop}"] == True)
        nominal_cols.append(f"Nominal_{pop}")
        conc_cols.append(f"TierB_Concordant_{pop}")
    wide["Sig_in_all_ancestries"] = wide[nominal_cols].all(axis=1)
    wide["Sig_and_concordant_in_all_ancestries"] = wide[conc_cols].all(axis=1)
    core = [p for p in CORE_NON_EUR if p in NON_EUR]
    wide["Sig_in_core_ancestries"] = wide[[f"Nominal_{p}" for p in core]].all(axis=1)
    wide["Sig_and_concordant_in_core_ancestries"] = wide[[f"TierB_Concordant_{p}" for p in core]].all(axis=1)
    return wide.drop(columns="eur_idx")

def add_ld_scores(tier_a):
    out = tier_a.copy()
    for pop in POPS:
        pop_dir = LD_DIR / pop
        if not pop_dir.is_dir():
            continue
        frames = []
        for f in sorted(pop_dir.glob("chr_*.l2.ldscore.gz")):
            d = pd.read_csv(f, sep=r"\s+")
            l2_col = [c for c in d.columns if c.upper().endswith("L2")][0]
            d = d.rename(columns={"BP": "POS", l2_col: f"LD_{pop}"})[["CHR", "POS", f"LD_{pop}"]]
            frames.append(d)
        if not frames:
            continue
        ld = pd.concat(frames, ignore_index=True)
        ld["CHR"] = pd.to_numeric(ld["CHR"], errors="coerce").fillna(-1).astype("int64")
        ld["POS"] = pd.to_numeric(ld["POS"], errors="coerce").fillna(-1).astype("int64")
        ld = ld.dropna(subset=[f"LD_{pop}"]).sort_values("POS").drop_duplicates(["CHR", "POS"])

        tmp = out[["CHR", "POS"]].assign(_i=out.index).sort_values("POS")
        m = pd.merge_asof(tmp, ld, on="POS", by="CHR", direction="nearest", tolerance=LD_PROXY_WINDOW_BP).set_index("_i").reindex(out.index)
        out[f"LD_{pop}"] = m[f"LD_{pop}"]
        out[f"LD_{pop}_dist_bp"] = np.where(m[f"LD_{pop}"].notna(), np.nan, np.nan)
    return out

if __name__ == "__main__":
    print("=== Stage 2A: Credible Sets & Cross-Ancestry Concordance (from Canonical QC) ===")
    df_eur = load_canonical_qc("EUR")
    leads, raw, lead_rep = build_raw_sets(df_eur)
    eur = reduce_eur(df_eur, raw)
    del df_eur; gc.collect()

    cs = resolve_and_filter(raw, eur)
    ann = make_annotation(cs)
    eur_sig = build_entry_set(eur, ann, leads)
    del eur, raw; gc.collect()

    leads.to_csv(OUTPUT_DIR / "leads_used.tsv", sep="\t", index=False)
    cs.to_csv(OUTPUT_DIR / "eur_credible_sets.tsv", sep="\t", index=False)
    eur_sig.to_csv(OUTPUT_DIR / "eur_entry_set.tsv", sep="\t", index=False)

    harm, near_dict = {}, {}
    for pop in NON_EUR:
        print(f"Harmonizing {pop} to EUR...")
        df_pop = load_canonical_qc(pop)
        h = harmonise_to_eur(eur_sig, df_pop)
        h.to_parquet(OUTPUT_DIR / f"harmonized_{pop}.parquet", index=False)
        harm[pop] = h
        near_dict[pop] = near_sig_flags(df_pop, leads)
        del df_pop; gc.collect()

    pd.DataFrame(near_dict).to_csv(OUTPUT_DIR / "near_sig_50kb_flags.tsv", sep="\t")

    grp = eur_sig.set_index("eur_idx")["Variant_group"]
    binomial_results = []
    for pop in NON_EUR:
        h = harm[pop].assign(Variant_group=harm[pop]["eur_idx"].map(grp))
        for gname, hs in {"GWS_EUR": h[h["Variant_group"] == "GWS_EUR"],
                          "CredSet_only": h[h["Variant_group"] == "CredSet_only"],
                          "All (GWS + credible set)": h}.items():
            for res in (run_binomial_analysis(hs, pop, f"Tier A [{gname}]"),
                        run_binomial_analysis(hs[hs["P_pop"] < NOMINAL_P], pop, f"Tier B (P<0.05) [{gname}]")):
                if res:
                    res["Variant_group"] = gname
                    binomial_results.append(res)
    pd.DataFrame(binomial_results).to_csv(OUTPUT_DIR / "cross_ancestry_concordance_summary.tsv", sep="\t", index=False)

    tier_a = add_ld_scores(build_tables(eur_sig, harm))
    tier_a.to_csv(OUTPUT_DIR / "tierA_EURGWS_plus_credset_with_ldscores_hg38.tsv", sep="\t", index=False)
    tier_a[tier_a["Sig_in_all_ancestries"]].to_csv(OUTPUT_DIR / "tierB_sig_in_all_ancestries_credset_with_ldscores_hg38.tsv", sep="\t", index=False)
    print("=== Stage 2A Complete ===")
